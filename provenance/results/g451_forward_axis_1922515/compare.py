"""Compare two controller decisions using the same synthetic, checksummed reports."""
from contextlib import chdir
from pathlib import Path
import json
from tempfile import TemporaryDirectory
from unittest.mock import patch
import g451_forward as current
import previous_forward as previous
import test_g451_forward as fixture

review = current.review_rotation
records = {}


def compare(revision,z,pair,rar,resolution):
    new = review(revision,z,pair,rar,resolution)
    if (new["lcdm_resolution"] or {}).get("meets_target"):
        with patch.object(previous, "ANALYSIS", current.ANALYSIS):
            old = previous.review_rotation(revision,z,pair,rar,resolution)
        assert old["decision"] == "compare_stellar_frame_curves"
        assert all(old[key] == new[key] for key in old if key != "decision")
        report = current.load(current.ANALYSIS/f"g451_rar_epoch_{rar}"/"pair.json")
        entry = dict(before=old["decision"], after=new["decision"],
                     dependent_models=new["single_star_dependent_models"],
                     support_kpc=new["candidate_intervals_proper_kpc"],
                     fine_count_bound=new["lcdm_resolution"]["count_bounds"][0],
                     stars={m:r["group"]["stars"] for m,r in report["models"].items()})
        records.setdefault(str(z),[]).append(entry)
    return new

with patch.object(current, 'review_rotation', compare):
    for z in current.ROTATION_REVIEW_EPOCHS:
        with TemporaryDirectory() as tmp, chdir(tmp):
            fixture.check_rotation_review(Path(tmp), z)
        assert [c["dependent_models"] for c in records[str(z)]] == [[], ["q"], ["l"]]
        assert [c["after"] for c in records[str(z)]] == [
            "compare_stellar_frame_curves", "continue_hydro", "continue_hydro"]
print(json.dumps(records, indent=2))
