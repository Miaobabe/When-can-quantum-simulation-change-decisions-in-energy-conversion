"""Statevector VQE and determinant-space CASCI for a real extended hopping model.

All energies are eV. Spin orbitals are ordered alpha(0..m-1), beta(0..m-1).
A separate occupation bitstring is used for each spin. A gate mixes exactly the
two occupation patterns connected by a signed fermionic excitation. The code
therefore implements the logical number-preserving circuit without allocating
the other particle-number sectors or performing hardware sampling.

Example: python solver.py --self-check
JSON entry: python solver.py case.json --layers 2 --maxiter 100
Required JSON keys: onsite, onsite_u, hoppings. Optional: offset, reference.
"""
import argparse
from itertools import combinations
import json
from numbers import Integral
from time import perf_counter
from typing import NamedTuple

import numpy as np
from scipy import sparse
from scipy.optimize import minimize
from scipy.sparse.linalg import eigsh
from threadpoolctl import threadpool_limits


class Gate(NamedTuple):
    parameter: int
    source: np.ndarray
    target: np.ndarray
    sign: np.ndarray


def _basis(m, n):
    occupations = np.array(list(combinations(range(m), n)), dtype=np.int32)
    bits = [sum(1 << int(j) for j in occ) for occ in occupations]
    return occupations, bits


def _transitions(bits, i, j):
    """Signed matrix elements of c^dagger_j c_i in one spin sector."""
    reverse = {mask: index for index, mask in enumerate(bits)}
    between = ((1 << max(i, j)) - 1) ^ ((1 << (min(i, j) + 1)) - 1)
    sources, targets, signs = [], [], []
    for k, mask in enumerate(bits):
        if (mask >> i) & 1 and not ((mask >> j) & 1):
            sources.append(k)
            targets.append(reverse[mask ^ (1 << i) ^ (1 << j)])
            signs.append(1.0 if (mask & between).bit_count() % 2 == 0 else -1.0)
    return (np.asarray(sources, dtype=np.int32),
            np.asarray(targets, dtype=np.int32), np.asarray(signs))


def _model(onsite, onsite_u, hoppings, offset):
    eps = np.asarray(onsite, dtype=float)
    u = np.asarray(onsite_u, dtype=float)
    if eps.ndim != 1 or not len(eps) or eps.shape != u.shape:
        raise ValueError("onsite and onsite_u must be real vectors of equal nonzero length")
    if not (np.isfinite(eps).all() and np.isfinite(u).all() and np.isfinite(offset)):
        raise ValueError("Model energies must be finite.")
    h = np.diag(eps)
    edges = []
    seen = set()
    for i, j, t in hoppings:
        if not all(isinstance(k, Integral) and 0 <= k < len(eps) for k in (i, j)):
            raise ValueError("Orbital indices must be zero-based integers in range.")
        i, j = sorted((int(i), int(j)))
        if i == j or (i, j) in seen or not np.isfinite(t):
            raise ValueError("Each hopping must connect a unique pair of distinct orbitals.")
        seen.add((i, j))
        if t != 0:
            h[i, j] = h[j, i] = t
            edges.append((i, j))
    return h, u, sorted(edges)


def _build_sector(h, u, edges, n, offset):
    m = len(u)
    occupations, bits = _basis(m, n)
    ndet = len(bits)
    occ = np.zeros((ndet, m))
    occ[np.arange(ndet)[:, None], occupations] = 1.0
    transitions = {edge: _transitions(bits, *edge) for edge in edges}
    rows, cols, vals = [], [], []
    for (i, j), (a, b, sgn) in transitions.items():
        rows.extend((a, b))
        cols.extend((b, a))
        vals.extend((h[i, j] * sgn, h[i, j] * sgn))
    kinetic = sparse.csr_matrix((ndet, ndet))
    if rows:
        kinetic = sparse.coo_matrix((np.concatenate(vals), (np.concatenate(rows),
                                    np.concatenate(cols))), shape=(ndet, ndet)).tocsr()
    site_energy = occ @ np.diag(h)
    interaction = (occ * u) @ occ.T
    diagonal = offset + site_energy[:, None] + site_energy[None, :] + interaction
    identity = sparse.eye(ndet, format="csr")
    matrix = (sparse.kron(kinetic, identity, format="csr")
              + sparse.kron(identity, kinetic, format="csr")
              + sparse.diags(diagonal.ravel(), format="csr"))
    return matrix, occupations, bits, transitions, occ


def _reference(h, u, occupied, occupations, bits, n, offset):
    """Restricted Hartree–Fock Slater determinant, or a localized determinant."""
    ndet = len(bits)
    if occupied is not None:
        if (len(occupied) != n or len(set(occupied)) != n or
                any(not isinstance(i, Integral) or not 0 <= i < len(h) for i in occupied)):
            raise ValueError("reference must contain n distinct valid zero-based indices.")
        det = np.zeros(ndet)
        mask = sum(1 << int(i) for i in occupied)
        det[bits.index(mask)] = 1.0
        return np.outer(det, det).ravel(), "occupation determinant", None
    # Closed-shell Fock matrix h + diag(U*n_{opposite spin}).
    # Keep the best idempotent candidate if damped SCF oscillates.
    occupied_coeff = np.linalg.eigh(h)[1][:, :n]
    density = np.sum(occupied_coeff**2, axis=1)
    best_energy = np.inf
    best_coeff = occupied_coeff
    for _ in range(240):
        occupied_coeff = np.linalg.eigh(h + np.diag(u * density))[1][:, :n]
        new_density = np.sum(occupied_coeff**2, axis=1)
        energy = (2 * np.sum(occupied_coeff * (h @ occupied_coeff))
                  + np.dot(u, new_density**2) + offset)
        if energy < best_energy:
            best_energy, best_coeff = energy, occupied_coeff.copy()
        if np.max(np.abs(new_density - density)) < 1e-10:
            break
        density = 0.75 * density + 0.25 * new_density
    det = np.linalg.det(best_coeff[occupations, :])
    det /= np.linalg.norm(det)
    return np.outer(det, det).ravel(), "restricted Slater determinant", best_coeff


def _gates(transitions, ndet, layers):
    labels, gates = [], []
    other = np.arange(ndet, dtype=np.int32)
    primitives = {}
    for edge, (a, b, sign) in transitions.items():
        # Alpha indices vary along the first determinant axis, beta along the second.
        alpha = ((a[:, None]*ndet + other).ravel(), (b[:, None]*ndet + other).ravel(),
                 np.repeat(sign, ndet))
        beta = ((other[:, None]*ndet + a).ravel(), (other[:, None]*ndet + b).ravel(),
                np.tile(sign, ndet))
        pair = ((a[:, None]*ndet + a).ravel(), (b[:, None]*ndet + b).ravel(),
                (sign[:, None] * sign).ravel())
        primitives[edge] = (alpha, beta, pair)
    for layer in range(layers):
        edges = list(transitions)
        if layer % 2:
            edges.reverse()
        # Spin-up and spin-down singles commute and share one angle.
        for i, j in edges:
            param = len(labels)
            labels.append(f"L{layer + 1}:single[{i},{j}]")
            for part in primitives[i, j][:2]:
                gates.append(Gate(param, *part))
        for i, j in edges:
            param = len(labels)
            labels.append(f"L{layer + 1}:pair[{i},{j}]")
            gates.append(Gate(param, *primitives[i, j][2]))
    return gates, labels


def _spin_squared(state, bits, m, n):
    """For M_S=0, <S^2> = ||S_+ psi||^2; S_+ flips a beta orbital to alpha."""
    alpha_bits = {mask:i for i,mask in enumerate(_basis(m,n+1)[1])}
    beta_bits = {mask:i for i,mask in enumerate(_basis(m,n-1)[1])}
    flipped = np.zeros((len(alpha_bits),len(beta_bits)))
    coeff = state.reshape(len(bits),len(bits))
    for j in range(m):
        bit = 1 << j
        lower = bit - 1
        ia = [i for i,mask in enumerate(bits) if not mask & bit]
        ib = [i for i,mask in enumerate(bits) if mask & bit]
        ta = [alpha_bits[bits[i] | bit] for i in ia]
        tb = [beta_bits[bits[i] ^ bit] for i in ib]
        # Block ordering alpha, beta gives beta-annihilation parity n.
        sa = np.array([(-1)**((bits[i] & lower).bit_count()) for i in ia])
        sb = np.array([(-1)**(n+(bits[i] & lower).bit_count()) for i in ib])
        flipped[np.ix_(ta,tb)] += sa[:,None]*sb*coeff[np.ix_(ia,ib)]
    return float(np.sum(flipped**2))


def _evolve(parameters, state0, gates, remember=False):
    state = state0.copy()
    history = []
    cos = np.cos(parameters)
    sin = np.sin(parameters)
    for k, i, j, sign in gates:
        xi, xj = state[i], state[j]
        yi = cos[k]*xi - sin[k]*sign*xj
        yj = sin[k]*sign*xi + cos[k]*xj
        state[i], state[j] = yi, yj
        if remember:
            history.append((yi, yj))
    return state, history


def _objective(parameters, state0, gates, matrix):
    state, history = _evolve(parameters, state0, gates, True)
    adjoint = matrix @ state
    energy = float(np.dot(state, adjoint))
    # Subtract a scalar from H only in the gradient. Norm preservation makes
    # this exact and reduces cancellation when the energy offset is large.
    adjoint -= energy * state
    gradient = np.zeros_like(parameters)
    cos, sin = np.cos(parameters), np.sin(parameters)
    for (k, i, j, sign), (yi, yj) in zip(reversed(gates), reversed(history)):
        ai, aj = adjoint[i], adjoint[j]
        gradient[k] += 2 * np.sum(sign * (aj*yi - ai*yj))
        adjoint[i] = cos[k]*ai + sin[k]*sign*aj
        adjoint[j] = -sin[k]*sign*ai + cos[k]*aj
    return energy, gradient


def solve_case(onsite, onsite_u, hoppings, offset=0.0, nalpha=8, nbeta=8,
               layers=2, maxiter=100, seed=19, reference=None, init=None):
    """Return a JSON-serializable noiseless VQE/CASCI result in eV.

    H = sum_{i,s} eps_i n_{is} + sum_{ij,s} t_ij(c^dagger_is c_js + h.c.)
        + sum_i U_i n_{i,alpha} n_{i,beta} + offset.
    Each layer has spin-tied single excitations and double (pair) transfers
    on every nonzero hopping bond. The fixed-Sz CASCI reference is fully
    diagonalized in that sector via a sparse iterative eigensolver.
    init allows repeatable, same-circuit warm starts; reference can instead
    specify a doubly occupied list in the localized basis. Default uses a
    closed-shell Slater reference. trace_eV records accepted L-BFGS iterations.
    """
    with threadpool_limits(limits=1):
        return _solve(onsite, onsite_u, hoppings, offset, nalpha, nbeta,
                      layers, maxiter, seed, reference, init)


def _solve(onsite, onsite_u, hoppings, offset, nalpha, nbeta, layers, maxiter,
           seed, reference, init):
    h, u, edges = _model(onsite, onsite_u, hoppings, offset)
    if nalpha != nbeta or not 0 < nalpha < len(u):
        raise ValueError("This spin-singlet ansatz requires 0 < nalpha = nbeta < n_orbitals.")
    if layers < 1 or maxiter < 1 or not edges:
        raise ValueError("At least one nonzero hopping, layer, and optimizer iteration required.")
    start = perf_counter()
    mat, occ, bits, transitions, occupations = _build_sector(h, u, edges, nalpha, offset)
    state0, reference_kind, _ = _reference(h, u, reference, occ, bits, nalpha, offset)
    gates, labels = _gates(transitions, len(bits), layers)
    init_point = (np.random.default_rng(seed).normal(0, 0.008, size=len(labels))
                  if init is None else np.asarray(init, dtype=float))
    if init_point.shape != (len(labels),) or not np.all(np.isfinite(init_point)):
        raise ValueError("init must have one finite angle per variational parameter.")
    setup_seconds = perf_counter()-start

    # The random Lanczos starting vector includes other spatial/spin irreps
    # in the designated fixed-(Nalpha,Nbeta) sector. No VQE information is used.
    exact_start = perf_counter()
    v0 = np.random.default_rng(seed + 100).normal(size=mat.shape[0])
    exact_energies, exact_vecs = eigsh(mat, k=1, which="SA", v0=v0,
                                      tol=1e-12, maxiter=8000)
    exact_energy = float(exact_energies[0])
    exact_state = exact_vecs[:, 0]
    exact_residual = float(np.linalg.norm(mat @ exact_state - exact_energy * exact_state))
    exact_seconds = perf_counter()-exact_start

    # The object only caches the current call for scipy's accepted-point callback.
    vqe_start = perf_counter()
    last_theta, last_e = None, None
    trace = []

    def fun(theta):
        nonlocal last_theta, last_e
        e, gradient = _objective(theta, state0, gates, mat)
        if not trace:
            trace.append(e)
        last_theta, last_e = theta.copy(), e
        return e, gradient

    def accepted(theta):
        if np.array_equal(theta, last_theta):
            trace.append(last_e)
        else:
            trace.append(fun(theta)[0])

    result = minimize(fun, init_point, method="L-BFGS-B", jac=True, callback=accepted,
                      options={"maxiter":maxiter, "ftol":1e-13,
                               "gtol":1e-7, "maxls":35, "maxcor":12})
    state, _ = _evolve(result.x, state0, gates)
    hv = mat @ state
    vqe_energy = float(np.dot(state, hv))
    ref_energy = float(np.dot(state0, mat @ state0))
    vqe_seconds = perf_counter()-vqe_start
    return {
        "casci_eV":exact_energy, "vqe_eV":vqe_energy,
        "error_eV":vqe_energy-exact_energy, "trace_eV":trace,
        "reference_eV":ref_energy, "reference_type":reference_kind,
        "sector_dimension":int(mat.shape[0]), "n_spatial":len(u), "nalpha":nalpha,
        "nbeta":nbeta, "n_qubits_jw":2*len(u), "layers":layers,
        "n_parameters":len(labels), "n_logical_spin_orbital_rotations":len(gates),
        "n_iterations":int(result.nit), "nfev":int(result.nfev),
        "optimizer_success":bool(result.success), "optimizer_message":str(result.message),
        "gradient_inf_norm":float(np.max(np.abs(result.jac))),
        "ground_state_fidelity":float(np.dot(exact_state,state)**2),
        "casci_S2":_spin_squared(exact_state,bits,len(u),nalpha),
        "vqe_S2":_spin_squared(state,bits,len(u),nalpha),
        "casci_residual_eV":exact_residual, "vqe_residual_eV":float(np.linalg.norm(hv-vqe_energy*state)),
        "normalization":float(np.dot(state,state)), "angles":result.x.tolist(),
        "parameter_labels":labels, "setup_s":setup_seconds, "casci_s":exact_seconds,
        "vqe_s":vqe_seconds,
        "vqe_spatial_occupations":((np.square(state.reshape(len(bits),len(bits))).sum(axis=0) +
                                   np.square(state.reshape(len(bits),len(bits))).sum(axis=1))
                                  @ occupations).tolist()
    }


def self_check():
    """Analytic Hubbard dimer and independent full-Fock JW check (3 spatial orbitals)."""
    dimer = solve_case([0.,0.],[4.,4.],[[0,1,-1.]], nalpha=1,nbeta=1,
                       layers=2,maxiter=75)
    analytic = (4-np.sqrt(4**2+16))/2
    assert abs(dimer["casci_eV"] - analytic) < 1e-10
    assert abs(dimer["vqe_eV"] - analytic) < 1e-8
    assert dimer["vqe_S2"] < 1e-16 and dimer["casci_S2"] < 1e-16
    triplet = np.array([0.,1.,-1.,0.])/np.sqrt(2)
    assert abs(_spin_squared(triplet, [1,2], 2, 1)-2) < 1e-14
    # Build full-Fock creation/annihilation matrices directly with JW parity.
    m, n = 3, 2
    h,u,edges = _model([-.7,.1,.6],[1.2,.8,.5],[[0,1,-.2],[1,2,.33],[0,2,.45]],.35)
    sector, occ, bits, tr, _ = _build_sector(h,u,edges,n,.35)
    fdim = 2**(2*m)
    ann = np.zeros((2*m,fdim,fdim))
    for spinorbital in range(2*m):
        for mask in range(fdim):
            if mask & (1 << spinorbital):
                rem = mask ^ (1 << spinorbital)
                parity = (mask & ((1 << spinorbital)-1)).bit_count() % 2
                ann[spinorbital,rem,mask] = (-1)**parity
    full = .35*np.eye(fdim)
    for s in range(2):
        for i in range(m):
            for j in range(m):
                full += h[i,j]*ann[s*m+i].T @ ann[s*m+j]
    for i in range(m):
        na = ann[i].T @ ann[i]
        nb = ann[m+i].T @ ann[m+i]
        full += u[i] * (na @ nb)
    keys = [a | (b << m) for a in bits for b in bits]
    assert np.allclose(sector.toarray(),full[np.ix_(keys,keys)],atol=1e-13,rtol=0)
    gates, labels = _gates(tr,len(bits),1)
    # Compare a single and a pair gate with exponentials of full-Fock generators.
    from scipy.linalg import expm
    a,b = edges[0]
    alpha = ann[b].T @ ann[a]
    beta = ann[m+b].T @ ann[m+a]
    pair = alpha @ beta
    rng = np.random.default_rng(4)
    state = rng.normal(size=len(keys))
    state /= np.linalg.norm(state)
    for k, generator in [(0,alpha+beta),(len(edges),pair)]:
        theta = np.zeros(len(labels))
        theta[k] = .37
        reported, _ = _evolve(theta,state,gates)
        anti = (generator-generator.T)[np.ix_(keys,keys)]
        assert np.linalg.norm(reported-expm(.37*anti)@state)<1e-12
    theta = rng.normal(0,.1,len(labels))
    _, analytical = _objective(theta,state,gates,sector)
    for k in range(len(labels)):
        step = np.zeros_like(theta)
        step[k]=1e-6
        plus,_ = _evolve(theta+step,state,gates)
        minus,_ = _evolve(theta-step,state,gates)
        numerical = (plus @ (sector@plus)-minus @ (sector@minus))/2e-6
        assert abs(numerical-analytical[k]) < 2e-8
    return {"analytic_dimer_eV":float(analytic),"casci_dimer_eV":dimer["casci_eV"],
            "vqe_dimer_eV":dimer["vqe_eV"],"full_fock_JW_hamiltonian_and_gate_checks":"passed",
            "analytic_gradient_check":"passed"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case_json", nargs="?")
    parser.add_argument("--self-check", action="store_true")
    parser.add_argument("--layers",type=int,default=2)
    parser.add_argument("--maxiter",type=int,default=100)
    args = parser.parse_args()
    if args.self_check:
        print(json.dumps(self_check(),indent=2))
    elif args.case_json:
        with open(args.case_json,encoding="utf8") as f:
            case = json.load(f)
        print(json.dumps(solve_case(**case,layers=args.layers,maxiter=args.maxiter),indent=2))
    else:
        parser.error("Provide case_json or --self-check.")
