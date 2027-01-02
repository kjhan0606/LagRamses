"""Reproduce the table with the live observer's version in pinned_watch.py."""
import json
from pinned_watch import verdict as pinned
from g451_stellar_watch import verdict
from test_g451_watch_contrasts import sample


def run():
    rows = []
    for name, options in [
        ("shared acceleration only", {"same_radius": False}),
        ("shared radius only", {"same_radius": True, "overlap": False}),
        ("both", {"same_radius": True}),
        ("neither", {"overlap": False}),
        ("different inclinations", {"projection": "different_inclination"}),
        ("failed projection", {"projection": "failed"}),
    ]:
        args = sample(**options)
        old = pinned(*args)
        new = verdict(*args)
        assert old["coverage"] == new["coverage"]
        assert old["candidate_intervals_proper_kpc"] == new["candidate_intervals_proper_kpc"]
        record = {k: new[k] for k in ("fixed_radius_status", "native_rar_status", "projected_rar_status",
                                     "rar_inclinations_deg")}
        rows.append(dict(case=name, original_summary=old["status"], **record))
    return rows


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
