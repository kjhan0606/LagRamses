"""Run the temporal membership comparison on archived star-forming boxes."""
import json
from pathlib import Path

from g451_stellar_history import catalogue, require, track


def pair(parent, child, model, counts):
    first = catalogue(parent/"output_00001/data_00001.h5", model, None)
    last = catalogue(child/"output_00002/data_00002.h5", model, None)
    require((len(first.stars), len(last.stars)) == counts, "wrong small-box census")
    return track(first, last)


def main():
    root = Path("/gpfs/kjhan/RAR_QUMOND/runs")
    lcdm = root/"peak_l_p3r_AddKbgNh"
    q = root/"g451_q_transition_Zlm22Usm"
    # Both LCDM branches use the same initial file. Use the original info file too.
    result = {"lcdm": {key: pair(lcdm/"continuous", lcdm/name, "l", (75, 126))
                       for key, name in (("through", "continuous"), ("restart", "resume"))}}
    for build in ("l12", "l13"):
        base = q/build/"b"
        result["qumond_"+build] = dict(
            through=pair(base/"through", base/"through", "q", (33, 65)),
            restart=pair(base/"cut", base/"resume", "q", (33, 65)))
    result["qumond_l13"]["fallback"] = pair(q/"l13/b/cut", q/"fallback/b/resume", "q", (33, 65))
    for arm in result.values():
        for name, history in arm.items():
            if name != "through":
                for side in ("first", "last"):
                    require(history[side]["aexp"] == arm["through"][side]["aexp"], "different epochs")
        arm["same_membership"] = all(
            history[side]["membership_sha256"] == arm["through"][side]["membership_sha256"]
            for history in arm.values() for side in ("first", "last"))
    result["scope"] = ("Independent star-forming control boxes. The most massive association with a defined "
                       "spin supplies each test frame when available. The G451 gas tag is not applied here.")
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
