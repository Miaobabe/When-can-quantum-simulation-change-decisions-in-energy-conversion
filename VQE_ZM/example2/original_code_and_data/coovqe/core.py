import numpy as np
from .io import DATA,read_json,save_csv
MODEL=read_json(DATA/"model.json")
N = 4

BITS = (np.arange(16)[:, None] >> np.arange(3, -1, -1)) & 1

ZVAL = 1 - 2 * BITS

SECTOR = np.where((BITS[:, :2].sum(1) == 1) & (BITS[:, 2:].sum(1) == 1))[0]

BASES = ('Z', 'X', 'Y')

I = np.eye(2)

X = np.array([[0, 1], [1, 0]])

Y = np.array([[0, -1j], [1j, 0]])

Z = np.diag([1, -1])

PI = np.pi

PROJECTION_SIGNS = np.array([-1., 1., 1., -1.])

def render(theta, omega, basis, physical=(0, 1, 2, 3), control=None):
    """Occupations [Co-alpha,O-alpha,O-beta,Co-beta] along a four-site path."""
    lines = []

    def g(name, q, *args):
        lines.append(' '.join([name, f'Q{physical[q]}', *[str(a) for a in args]]))

    def h(q):
        g('RZ', q, f'{PI:.15g}')
        g('Y2P', q)

    def ry(q, angle):
        g('X2P', q)
        g('RZ', q, f'{(angle + PI) % (2 * PI) - PI:.15g}')
        g('X2M', q)

    def cx(c, target):
        h(target)
        g('CZ', c, f'Q{physical[target]}')
        h(target)

    def x(q):
        g('X2P', q)
        g('X2P', q)

    if control is not None:
        for q, b in enumerate(control):
            if b == '1':
                x(q)
    else:
        ry(1, theta)
        cx(1, 2)
        ry(1, omega)
        ry(2, omega)
        cx(1, 0)
        cx(2, 3)
        x(0)
        x(3)
    for q in range(N):
        if basis == 'Y':
            g('RZ', q, f'{-PI / 2:.15g}')
        if basis in ('X', 'Y'):
            h(q)
    for q in range(N):
        g('M', q)
    return '\n'.join(lines)

def rot(pauli, angle):
    return np.cos(angle / 2) * I - 1j * np.sin(angle / 2) * pauli

def probabilities(qcis, physical=(0, 1, 2, 3)):
    psi = np.zeros(16, complex)
    psi[0] = 1
    axes = {f'Q{v}': i for i, v in enumerate(physical)}
    for line in qcis.splitlines():
        gate, label, *rest = line.split()
        q = axes[label]
        if gate == 'M':
            continue
        if gate == 'CZ':
            psi[(BITS[:, q] & BITS[:, axes[rest[0]]]).astype(bool)] *= -1
            continue
        matrices = {'X2P': rot(X, PI/2), 'X2M': rot(X, -PI/2), 'Y2P': rot(Y, PI/2)}
        matrix = rot(Z, float(rest[0])) if gate == 'RZ' else matrices[gate]
        arr = np.moveaxis(psi.reshape([2]*4), q, 0)
        arr = (matrix @ arr.reshape(2, -1)).reshape(arr.shape)
        psi = np.moveaxis(arr, 0, q).reshape(-1)
    p = np.abs(psi) ** 2
    return p / p.sum()

def weights(t):
    m = MODEL
    z = (m['frozen'] + m['eps_d']*(BITS[:, 0]+BITS[:, 3]) +
         m['eps_p']*(BITS[:, 1]+BITS[:, 2]) + m['U_d']*BITS[:, 0]*BITS[:, 3] +
         m['U_p']*BITS[:, 1]*BITS[:, 2])
    hop = (t / 2) * (ZVAL[:, 0]*ZVAL[:, 1] + ZVAL[:, 2]*ZVAL[:, 3])
    return [z, hop, hop]

def casci(t):
    # A separate occupation-basis Hamiltonian, evaluated in the fixed-spin sector.
    diag = weights(t)[0]
    h = np.diag(diag.copy())
    for i, bits in enumerate(BITS):
        for a, b in ((0, 1), (2, 3)):
            if bits[a] != bits[b]:
                j = i ^ (1 << (3-a)) ^ (1 << (3-b))
                h[i, j] = t
    return float(np.linalg.eigvalsh(h[np.ix_(SECTOR, SECTOR)])[0])

def ideal_energy(params, t):
    return sum(probabilities(render(*params, b)) @ w for b, w in zip(BASES, weights(t)))

def periodic_min(angles, measured, degree):
    # The exact objective has harmonics up to the number of uses of this angle.
    k = np.arange(-degree, degree+1)
    coeff = np.exp(-1j*k[:, None]*angles[None, :]) @ measured / len(angles)
    grid = np.linspace(-PI, PI, 4096, endpoint=False)
    predicted = (coeff @ np.exp(1j*k[:, None]*grid[None, :])).real
    return float(grid[np.argmin(predicted)])

NAMES=tuple(MODEL["t"])
SHOTS=1000
