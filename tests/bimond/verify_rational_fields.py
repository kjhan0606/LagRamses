"""Native rational BIMOND field audit at the pre-drift particle epoch."""
import numpy as np
from rational_reference import solve
from verify_bimond_two_sector import A0_CODE, deposit
from analyze_qumond_spherical_reference import (
    A0_CGS, UNITS_LENGTH_CM, UNITS_DENSITY_CGS, UNITS_TIME_S, periodic_poisson,
)


def check(header, gravity, index, n, position, mass, types):
    for key, value in (("bimond_enabled", 1), ("bimond_nr_schema", 2),
                       ("bimond_twin_matter", 1)):
        if key not in header or np.asarray(header[key]).item() != value:
            raise ValueError(key)
    np.testing.assert_allclose(np.ravel(header["bimond_nr_values"]),
                               [A0_CGS, 1, 1, UNITS_LENGTH_CM, UNITS_DENSITY_CGS,
                                UNITS_TIME_S, 1, 0, 0, 0], rtol=1e-14, atol=0)
    if "bimond_rho_phantom" in gravity or set(types) != {1, 30}:
        raise ValueError("Unexpected phantom source or missing sector")
    cells = tuple(index.reshape(-1, 3).T)
    if index.size != 3*n**3 or np.unique(np.ravel_multi_index(cells, (n,)*3)).size != n**3:
        raise ValueError("Incomplete or repeated mesh")
    result = {}

    def compare(name, reference, tol=1.e-7, scale=None):
        data = np.empty((n,)*3)
        data[cells] = gravity[name][:].reshape(n**3)
        if scale is None:
            scale = np.linalg.norm(reference)
        error = np.linalg.norm(data-reference) / max(scale, 1.e-18)
        if not np.isfinite(error) or error > tol:
            raise ValueError(f"{name} relative error {error}")
        result[name] = float(error)

    sources = []
    for tag, name in ((1, "ordinary"), (30, "twin")):
        mask = types == tag
        density = deposit(position[mask], mass[mask], n)
        compare("bimond_rho_"+name, density, 1.e-12)
        sources.append(density)
    reference = solve(*sources, 1/n, A0_CODE, tol=1.e-11)
    compare("bimond_phi_difference", reference.difference_potential, 1.e-7)
    total = periodic_poisson(sources[0]+sources[1], 1/n)
    compare("phi", .5*(total+reference.difference_potential))
    compare("bimond_phi_twin", .5*(total-reference.difference_potential))
    for prefix, field in (("f_", reference.ordinary), ("bimond_f_twin_", reference.twin)):
        for axis, component in enumerate(field, 1):
            compare(prefix+str(axis), component, scale=np.linalg.norm(field))
    return result
