"""Physical clock estimates and signed gas response after check_case validates the kicks."""
import numpy as np
from scipy.integrate import quad

H0 = float(np.float32(67.36))
BOX = float(np.float32(25/.6736))
HUBBLE_MYR = 3.085677581491367e19 / H0 / (365.25*86400*1.e6)


def elapsed_myr(start, end, matter, vacuum):
    """FRW estimate from scale factors, independent of RAMSES time interpolation."""
    if not 0 < start < end <= 1:
        raise ValueError("Invalid scale-factor interval")
    def integrand(a):
        return 1/(a*np.sqrt(matter/a**3+(1-matter-vacuum)/a**2+vacuum))
    return HUBBLE_MYR*quad(integrand, start, end)[0]


def clocks(result):
    intervals = {}
    for branch in ("lcdm", "newtonian", "qumond"):
        a = [row["a"] for row in result[branch]["records"][:2]]
        if branch != "lcdm":
            np.testing.assert_allclose(a, result[branch]["gas_step"]["a"], rtol=1.e-12, atol=0)
        matter = .315 if branch == "lcdm" else .0493017
        intervals[branch] = elapsed_myr(*a, *map(float, np.float32([matter, 1-matter])))
    np.testing.assert_allclose(intervals["newtonian"], intervals["qumond"], rtol=1.e-9, atol=0)
    return dict(frw_estimate_myr=intervals, lcdm_to_qumond_duration=intervals["lcdm"]/intervals["qumond"])


def components(rows, endpoint):
    """Transport includes any gravity predictor. Both impulses act on the transported mass."""
    first, second = [rows[rows[:, 0] == phase] for phase in (0, 1)]
    first, second = [k[k[:, 1].argsort()] for k in (first, second)]
    np.testing.assert_array_equal(first[:, 1:3], second[:, 1:3])
    np.testing.assert_array_equal(first[:, 4], second[:, 4])
    rho = first[:, 4, None]
    terms = np.stack([first[:, 9:12]/rho] +
                     [k[:, 3, None]/rho*k[:, 5, None]*k[:, 6:9] for k in (first, second)])
    np.testing.assert_allclose(terms.sum(axis=0), endpoint, rtol=1.e-12, atol=2.e-15)
    return terms


def signed_budget(delta, volume):
    """Gram entries include signs. Count off-diagonal terms twice in the squared total."""
    weights = volume/volume.sum()
    gram = np.einsum("inc,jnc,n->ij", delta, delta, weights)
    total = float(np.sqrt(weights @ np.sum(delta.sum(axis=0)**2, axis=1)))
    return dict(rms_kms=total, term_rms_kms=np.sqrt(gram.diagonal()).tolist(),
                gram_kms2=gram.tolist())


def response(root, result, init, ends):
    report = clocks(result)
    unit = BOX*H0/result["qumond"]["gas_step"]["a"][-1]
    terms = {}
    for branch in ("newtonian", "qumond"):
        rows = np.loadtxt(root/branch/"run/gravity_kicks_00000.tsv")
        terms[branch] = components(rows, ends[branch]["peculiar_velocity"])
    delta = (terms["qumond"]-terms["newtonian"])*unit
    volume = init[:, 5]**3
    budgets = {"all": signed_budget(delta, volume)}
    for level in (4, 5):
        select = init[:, 1] == level
        budgets[str(level)] = signed_budget(delta[:, select], volume[select])
    np.testing.assert_allclose(budgets["all"]["rms_kms"],
                               result["gas_only_rms_gap_code_units"]["peculiar_velocity"]*unit,
                               atol=5.e-15*unit, rtol=1.e-11)
    report.update(endpoint_unit_kms=unit, terms=["before_kicks", "first_kick", "second_kick"],
                  qumond_minus_newtonian_by_level=budgets)
    return report
