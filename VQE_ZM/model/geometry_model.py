"""Geometry-informed 11-orbital CoO6 charge-transfer model (eV and angstroms).
All electronic parameters are illustrative. Both surfaces use exactly the same
parameters. Differences arise only from the two published local geometries.
"""
import numpy as np

BASE_PARAMETERS = {
    "co_onsite_eV": [1.20, 1.45, -0.65, -0.35, 0.05],  # z2, x2-y2, xy, xz, yz
    "o_onsite_eV": [-2.2, -2.2, -2.2, -2.2, -2.35, -1.9],  # +x,-x,+y,-y,-z,+z
    "U_co_eV": 2.5, "U_o_eV": 1.1,
    "t_pd_eV": 1.30, "t_pp_eV": 0.18, "r0_A": 1.93,
    "radial_power_pd": 3.5, "radial_power_pp": 2.0,
    "displacement_A": 0.36, "nalpha": 8, "nbeta": 8,
}


def make_case(ligands, displacement_A, params):
    """Return coefficients for solver.solve_case at the specified outward displacement."""
    xyz = np.array([item["vector_A"] for item in ligands], dtype=float)
    if [item["direction"] for item in ligands] != ["+x","-x","+y","-y","-z","+z"]:
        raise ValueError("Unexpected ligand ordering in the input structure")
    xyz[-1, 2] += displacement_A  # +z in crystallographic Cartesian coordinates
    lengths = np.linalg.norm(xyz, axis=1)
    directions = xyz / lengths[:, None]
    hoppings = []
    for k, (x, y, z) in enumerate(directions):
        # Angular overlap of the ligand's inward-facing sigma lobe with real d orbitals.
        d_sigma = [(3*z*z-1)/2, np.sqrt(3)*(x*x-y*y)/2,
                   np.sqrt(3)*x*y, np.sqrt(3)*x*z, np.sqrt(3)*y*z]
        t_radial = params["t_pd_eV"]*(params["r0_A"]/lengths[k])**params["radial_power_pd"]
        for j, overlap in enumerate(d_sigma):
            value = float(t_radial * overlap)
            if value != 0.:
                hoppings.append([j, 5+k, value])
    # One effective p-p matrix element per adjacent ligand pair (omits opposite bonds).
    for k in range(6):
        for j in range(k+1, 6):
            if (k, j) in ((0,1),(2,3),(4,5)):
                continue
            r = np.linalg.norm(xyz[k]-xyz[j])
            t = params["t_pp_eV"]*(np.sqrt(2)*params["r0_A"]/r)**params["radial_power_pp"]
            hoppings.append([5+k, 5+j, float(t)])
    return {"onsite": list(params["co_onsite_eV"]) + list(params["o_onsite_eV"]),
            "onsite_u": [params["U_co_eV"]]*5 + [params["U_o_eV"]]*6,
            "hoppings": hoppings, "offset": 0.,
            "nalpha": params["nalpha"], "nbeta": params["nbeta"]}
