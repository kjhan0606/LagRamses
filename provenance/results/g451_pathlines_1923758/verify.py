"""Cross-check a compact G451 path reconstruction against the fixed-volume analysis."""
import json
import math
from pathlib import Path
import sys


def verify(report, reference):
    h = reference["history"]
    groups = report["zones"]
    whole = groups["all"]
    assert report["complete_parents"] == reference["common_parents"]
    n, k = report["common_centres"], report["common_paths"]
    a,b = (report["usable_paths"][m] for m in "lq")
    assert 0 < k <= min(a,b) <= max(a,b) <= n <= 4096*report["complete_parents"]
    assert k >= a+b-n
    for m in "lq":
        assert all(Path(p).parents[1].name==h[m+str(i)]["run"]
                   for i,p in enumerate(report["snapshots"][m]))
        interval = math.log(h[m+"1"]["aexp"]/h[m+"0"]["aexp"])
        assert math.isclose(interval,report["interval_ln_a"][m],rel_tol=1.e-11)
        assert whole[m]["count"]==k
        for field,val in whole[m].items():
            if type(val) is int:
                assert val==sum(groups[z][m][field] for z in ("inner","outer")),field
            elif field.startswith("rms_") or field.startswith("mean_"):
                power = 2 if field.startswith("rms_") else 1
                rhs = math.fsum(groups[z][m][field]**power*groups[z][m]["count"]
                                for z in ("inner","outer"))/k
                assert math.isclose(val**power,rhs,rel_tol=1.e-10,abs_tol=1.e-18),field
        for zone,group in groups.items():
            item = group[m]
            total = item["count"]
            fixed = reference["scales"]["12"]["full" if zone=="all" else zone][m]
            # The path analysis is a strict spatial subsample of the same level-12 volumes.
            assert 0 < total <= fixed["sites"]
            assert 0 <= fixed["mass_gain"]-item["fixed_mass_gain"] <= fixed["sites"]-total
            assert 0 <= item["proper_gain_both_steps_and_continuity"] <= min(
                item["material_proper_density_gain"], item["continuity_proper_density_gain"])
            assert (item["max_material_proper_ratio"]>1)==(item["material_proper_density_gain"]>0)
            flips = item["fixed_gain_material_loss"]+item["fixed_loss_material_gain"]
            assert 0 <= item["opposite_sign_below_one_cell"] <= item["opposite_sign_supported_by_continuity"] <= flips <= total
            assert item["opposite_sign_supported_by_continuity"] <= item["direction_agreement_both_steps"]
            assert 0 <= item["proper_gain_mass_fraction"] <= 1
            print(zone,m,total,"sign changes",flips,"supported",item["opposite_sign_supported_by_continuity"],
                  "peak physical ratio",item["max_material_proper_ratio"],
                  "closure rms",item["rms_log_continuity_residual"])
    for key in ("material_overdensity_gain_both","material_overdensity_opposite"):
        assert whole[key]==groups["inner"][key]+groups["outer"][key]
    for group in groups.values():
        assert group["l"]["count"]==group["q"]["count"]
        both = group["material_overdensity_gain_both"]
        flips = group["material_overdensity_opposite"]
        assert both+flips <= group["l"]["count"]
        assert both <= min(group[m]["material_overdensity_gain"] for m in "lq")


if __name__ == "__main__":
    assert __debug__
    verify(*(json.loads(Path(p).read_text()) for p in sys.argv[1:]))
