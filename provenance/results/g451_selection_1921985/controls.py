"""Check centre stability on discrete synthetic catalogues including threshold ties.

Run with the matching provenance/tools directory on PYTHONPATH.
"""
from itertools import product
import json
import math

from g451_rar_epoch import choose
from g451_selection import centre_limits, selection_limits
from test_g451_selection import candidate, catalogue


def synthetic():
    tags = [0., .49, .5, .55, 1.]
    tests = profiles = 0
    for masses in product([1., 2.], repeat=3):
        for fractions in product(tags, repeat=3):
            rows = [candidate(i, m, f) for i, m, f in zip([3, 1, 2], masses, fractions, strict=True)]
            original = choose(rows)
            lo, hi = centre_limits(catalogue(rows, original), 50.)["threshold_interval"]
            profiles += 1
            for c in tags:
                for cut in [math.nextafter(c, -1.), c, math.nextafter(c, 2.)]:
                    if not 0 <= cut < 1:
                        continue
                    eligible = [r for r in rows if r["g451_gas_aperture"]["mass_fraction"] > cut]
                    current = min(eligible, key=lambda r: (-r["stellar_mass_msun"], r["first_star_id"]),
                                  default=None)
                    assert (current == original) == (lo <= cut < hi)
                    tests += 1
    assert profiles == 1000 and tests == 12000
    models = {m: {k: dict(box_kpc=100.) for k in ("l12", "l13")} for m in "lq"}
    sample = {}
    for level in ("l12", "l13"):
        sample[level] = dict(models={})
        for m in "lq":
            selected_tag = .55 if (level, m) == ("l12", "q") else .8
            rival_tag = .49 if (level, m) == ("l13", "l") else .3
            rows = [candidate(1, 200., rival_tag, .01), candidate(2, 120., selected_tag, .99),
                    candidate(3, 90., .95, .04)]
            sample[level]["models"][m] = catalogue(rows, choose(rows))
    result = selection_limits(sample, models)
    assert result["common_threshold_interval"] == [.49, .55]
    assert result["lower_changes_below"] == [["l13", "l"]]
    assert result["upper_changes_at"] == [["l12", "q"]]
    assert math.isclose(result["minimum_untagged_fraction_to_tie"], 1 / 51)
    assert math.isclose(result["frames"]["l13"]["l"]["just_below_lower"]["displacement_proper_kpc"], 2.)
    assert math.isclose(result["frames"]["l12"]["q"]["at_upper"]["displacement_proper_kpc"], 5.)
    return dict(synthetic=True, catalogues=profiles, threshold_checks=tests, example=result)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    print(json.dumps(synthetic(), indent=2, allow_nan=False))
