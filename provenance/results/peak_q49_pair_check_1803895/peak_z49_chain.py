"""Bind the l_PP comparison to the four audited restarts after step 320."""
import json
import math
from pathlib import Path
import subprocess
import sys

from peak_q320_route import RUNS, EXE, sha, verify
from peak_z49_leg import STEPS, boundary, check_clock, deck, schedule

PLAN = RUNS.parent / "analysis/peak_z49_plan_1797878"
LCDM = RUNS / "peak_calibrated_lsegment_1798653"
LEGS = (1799206, 1799207, 1799208, 1799209)
REV = "fd1f22a118fd2f894eecfac143cca9e6a059064e"
LREV = "a8e27df467028754c76d550bb52cbcb91731ff2e"
TARGET = 0.02000715729523397


def check(root, *names):
    assert root.resolve(strict=True) == root
    subprocess.run(["sha256sum", "--strict", "--status", "-c", *names], cwd=root, check=True)


def verify_route(preflight):
    assert __debug__ and len(LEGS) == len(STEPS) - 1
    assert sha(PLAN / "artifacts.sha256") == "2fc15687c716573a2a38def817a53a352f0888892c1e4474d1f8a62ab6fa8be0"
    check(PLAN, "artifacts.sha256")
    clock = json.loads((PLAN / "clock.json").read_text())
    assert math.isclose(clock["scale_factors"]["621"], TARGET, rel_tol=1e-12)
    check(LCDM, "approved.sha256")
    assert (LCDM / "AUDITED").read_text().split() == ["1798653", LREV, "1796621"]
    template = (PLAN / "template.nml").read_text()
    if preflight:
        route = verify(1789254, 160)
        earlier = RUNS / "peak_calibrated_lsegment_1782492"
        assert math.isclose(route["aexp"], float((earlier / "epoch.txt").read_text()), rel_tol=1e-11)
        boundary(Path(route["root"]), "l_PP", 2, 160, clock)
    else:
        route = verify(1796621, 320)
        assert route == json.loads((LCDM / "q_route.json").read_text())
        assert (LCDM / "revision.txt").read_text().strip() == LREV
        assert math.isclose(route["aexp"], float((LCDM / "epoch.txt").read_text()), rel_tol=1e-11)
        prior = Path(route["root"])
        boundary(prior, "l_PP", 4, 320, clock)
    return verify_legs("l_PP", 1796621, LEGS, EXE, template, clock, route, None if preflight else prior, preflight)


def verify_legs(site, origin, jobs, executable, template, clock, route, prior, preflight):
    parent = origin
    for job, stop in zip(jobs, STEPS[1:], strict=True):
        start, _, num = schedule(site, origin, stop)
        root = RUNS / f"peak_z49_leg_{job}"
        check(root, "approved.sha256")
        assert (root / "AUDITED").read_text().strip() == str(job)
        assert (root / "revision.txt").read_text().strip() == REV
        assert (root / "site.txt").read_text().strip() == site
        assert (root / "route.txt").read_text().strip() == f"{site} {origin} {stop} {parent} 1797878"
        assert (root / "effective.nml").read_text() == deck(template, site, origin, stop)
        parent = job
        if preflight:
            continue
        assert (root / "COMPLETE").read_text().strip() == f"Z49_LEG_VERIFIED {site} {origin} {stop}"
        assert sha(root / "job.sbatch") == sha(PLAN / "runner.sbatch")
        assert sha(root / "ramses_final3d") == executable
        assert sha(root / "parent.json") == sha(prior / "summary.json")
        assert sha(root / "parent.log") == sha(prior / "rank_0.log")
        source = f"output_{num-1:05d}"
        assert (root / source).samefile(prior / source)
        assert not (root / f"output_{num:05d}").is_symlink()
        check(root, "inputs.sha256", "artifacts.sha256", "full.sha256")
        info = boundary(root, site, num, stop, clock)
        check_clock(start, stop, info["epochs"], clock)
        route["trail"].append(dict(job=job, step=stop, number=num, aexp=info["aexp"],
                                   manifest=sha(root / "artifacts.sha256")))
        prior = root
    return dict(preflight=preflight, verified=route["trail"], planned=list(jobs), target=TARGET)


def verify_q_route(preflight):
    site = "q_PP"
    origin = 1797577
    jobs = (1803886, 1803887, 1803888, 1803889)
    executable = "3ca75dc6d5ce5e2081f82a9b12ec4dfbac16447bd3d6a1366fd566f32d012e1f"
    lcdm = RUNS / "peak_qpp_lsegment_1797593"
    assert (lcdm / "AUDITED").read_text().strip() == "1797593"
    assert (lcdm / "revision.txt").read_text().strip() == "6ad8607cdaf801feead7ecafaf5b948c39bfce75"
    assert sha(PLAN / "artifacts.sha256") == "2fc15687c716573a2a38def817a53a352f0888892c1e4474d1f8a62ab6fa8be0"
    check(PLAN, "artifacts.sha256")
    clock = json.loads((PLAN / "clock.json").read_text())
    assert math.isclose(clock["scale_factors"]["621"], TARGET, rel_tol=1e-12)
    first = 1790641 if preflight else origin
    step, num = (160, 2) if preflight else (320, 3)
    prior = RUNS / f"peak_qpp_segment_{first}"
    assert sha(prior / "ramses_final3d") == executable
    check(prior, "artifacts.sha256", "full.sha256")
    info = boundary(prior, site, num, step, clock)
    reference = RUNS / "peak_qpp_lsegment_1790654" if preflight else lcdm
    assert math.isclose(info["aexp"], float((reference / "epoch.txt").read_text()), rel_tol=1e-11)
    if not preflight:
        assert (prior / "COMPLETE").read_text().strip() == "QPP_320_VERIFIED"
        sources = (lcdm / "inputs.sha256").read_text().splitlines()
        assert f"{sha(prior / 'artifacts.sha256')}  {prior}/artifacts.sha256" in sources
    route = {"trail": [dict(job=first, step=step, number=num, aexp=info["aexp"])]}
    return verify_legs(site, origin, jobs, executable, (PLAN / "template.nml").read_text(), clock,
                       route, prior, preflight)


if __name__ == "__main__":
    mode, *sites = sys.argv[1:]
    if not __debug__ or mode not in ("preflight", "complete") or sites not in ([], ["l_PP"], ["q_PP"]):
        raise ValueError("Require preflight or complete and a registered site")
    validate = verify_q_route if sites == ["q_PP"] else verify_route
    print(json.dumps(validate(mode == "preflight"), indent=2, allow_nan=False))
