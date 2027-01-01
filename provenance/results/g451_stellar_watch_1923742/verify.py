"""Compare the two independent G451 particle counts and the recorded ring diagnostics."""
from pathlib import Path
import hashlib
import json
import math


def read(name):
    return json.loads(Path(name).read_text())


def verify(name, manifest, member):
    rows = dict(line.split(maxsplit=1)[::-1] for line in Path(manifest).read_text().splitlines())
    assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == rows[member]


def close(left, right):
    return math.isclose(left, right, rel_tol=1.e-11, abs_tol=1.e-13)


verify("ages_and_mass.json", "mass_artifacts.sha256", "result.json")
ages = read("ages_and_mass.json")["outputs"]["z39"]
audit, summary, rot = map(read, ("audit.json", "summary.json", "rotation.json"))
assert audit["stage"] == rot["stage"] == summary["stage"] == "z39"
assert audit["pair"] == "1923299" and audit["writers"] == {"l": "1913267", "q": "1910324"}
assert not audit["triggered"] and summary["status"] == "no_stars" and summary["stellar_rotation"] is None
assert not rot["common_tagged_streaming_samples_proper_kpc"]
jobs = read("jobs.json")
assert audit["next"] == dict(stage="z29", **jobs)
assert jobs["q"] == "1913546"
for name in ("audit.json", "summary.json", "next.txt"):
    verify(name, "watch_artifacts.sha256", name)
verify("rotation.json", "rotation_artifacts.sha256", "rotation.json")
for name in ("jobs.json", "plan.json", "children.jsonl"):
    verify(name, "forward_artifacts.sha256", name)
epoch, pair, next_id = Path("next.txt").read_text().split()
assert epoch == "z29" and pair == jobs["pair"] and next_id.isdecimal()
for m in "lq":
    for name in ("checkpoint.sha256", "summary.json", "revision.txt"):
        verify(m+"/"+name, m+"/artifacts.sha256", name)
    verify(m+"/birth_coverage.json", m+"/birth_artifacts.sha256", "birth_coverage.json")
    state, bc = read(m+"/summary.json"), read(m+"/birth_coverage.json")
    raw, gas, elapsed = audit["census"][m], rot["models"][m], ages["models"][m]
    assert state["model"] == bc["model"] == m and bc["writer_job"] == audit["writers"][m]
    assert state["step"] == bc["step"] == elapsed["step"]
    assert close(state["aexp"], 1/40) and close(elapsed["aexp"], state["aexp"])
    assert close(state["peak_tagged_hydrogen_cm3"], elapsed["peak_tagged_hydrogen_cm3"])
    assert close(gas["elapsed_myr"], elapsed["elapsed_myr"])
    assert state["leaves"] == bc["leaves"] == sum(v["leaves"] for v in bc["zones"].values())
    assert bc["cuts"]["dense"] == bc["cuts"]["eligible"] == 0
    assert state["particles"] == raw["particles"]
    for field, birth, motion in (("active_stars", "stars", "active_star_records"),
                                 ("cumulative_births", "births", "cumulative_stellar_births"),
                                 ("sinks", "sinks", "sinks")):
        assert state[field] == raw[field] == bc[birth] == gas[motion] == 0
    top = bc["zones"][bc["densest_zone"]]["peak"]
    tagged = bc["zones"]["inside_tagged"]["peak"]
    assert close(top["nh_cm3"]/bc["nism_cm3"], top["ratio_to_threshold"])
    assert top["nh_cm3"] == max(v["peak"]["nh_cm3"] for v in bc["zones"].values() if v["peak"])
    print(m, "Myr since z99", elapsed["elapsed_myr"], "peak nH in tagged parent region", tagged["nh_cm3"],
          "box maximum", top["nh_cm3"], "fraction of density threshold", top["ratio_to_threshold"])
    peak = gas["profiles"][gas["frames"]["tag"]]
    assert all(peak[k] == v for k, v in audit["gas_peak_motion"][m].items())
    assert not peak["intervals"] and peak["outermost_interval_sample_proper_kpc"] is None
    assert [s["radius_proper_kpc"] for s in peak["samples"]] == [.25, .5, 1., 2., 4., 8.]
    common = peak["samples"][2:]
    assert all("radial_resolution" not in s["flags"] for s in common)
    if m == "q":
        assert all("radial_resolution" in s["flags"] for s in peak["samples"][:2])
    print("max |mean vphi| / radial rms", max(abs(s["vphi_kms"])/s["vr_rms_kms"] for s in common))
    print("R_kpc   v_phi   vr_proper_mean   vr_proper_rms   sigma_phi   vr_mean_over_HR   flags")
    for s in peak["samples"]:
        assert close(s["vr_mean_proper_kms"], s["vr_mean_peculiar_kms"]+s["hubble_speed_kms"])
        assert close(s["hubble_speed_kms"], gas["hubble_kms_per_kpc"]*s["radius_proper_kpc"])
        assert abs(s["vphi_kms"]) < s["vr_rms_kms"]
        print(*(format(s[k], ".7g") for k in ("radius_proper_kpc", "vphi_kms", "vr_mean_proper_kms",
                                              "vr_rms_kms", "sigma_phi_kms")), format(s["vr_mean_proper_kms"]/s["hubble_speed_kms"], ".7g"), ",".join(s["flags"]))
print("z29", jobs, "stellar analysis", next_id)
