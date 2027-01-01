"""Run the temporal membership comparison on archived star-forming boxes."""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from g451_stellar_history import catalogue, require, track


def pair(parent, child, model, counts):
    first = catalogue(parent/"output_00001/data_00001.h5", model, None)
    last = catalogue(child/"output_00002/data_00002.h5", model, None)
    require((len(first.stars), len(last.stars)) == counts, "wrong small-box census")
    return track(first, last)


def trajectory(restart):
    root = Path("/gpfs/kjhan/RAR_QUMOND/runs")
    lcdm = root/"peak_l_p3r_AddKbgNh"
    q = root/"g451_q_transition_Zlm22Usm"
    # Both LCDM branches use the same initial file. Use the original info file too.
    result = {"lcdm": pair(lcdm/"continuous", lcdm/("resume" if restart else "continuous"), "l", (75, 126))}
    for build in ("l12", "l13"):
        base = q/build/"b"
        result["qumond_"+build] = (pair(base/"cut", base/"resume", "q", (33, 65)) if restart else
                                   pair(base/"through", base/"through", "q", (33, 65)))
    if restart:
        result["fallback"] = pair(q/"l13/b/cut", q/"fallback/b/resume", "q", (33, 65))
    return result


def main():
    with ProcessPoolExecutor(2) as workers:
        through, restart = workers.map(trajectory, [False, True])
    result = {key: dict(through=value, restart=restart[key]) for key, value in through.items()}
    result["qumond_l13"]["fallback"] = restart["fallback"]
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
