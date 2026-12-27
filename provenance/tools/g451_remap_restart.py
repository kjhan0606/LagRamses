"""Optional initial guesses for the Group 451 QUMOND restart from z=39."""
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import sys


# The two linked executables and common environment from job 1860437.
# Only the composite runtime was replaced in build 1804913.
REFERENCE = "4030fb87f765a407427eafd4f93bf0a20ac456b14537d16c08f1a7508f2f22a9"
TRIAL = "9b8a848ee6bf3a703c7708e1f80da595a83e1f3a6ea3d01f2b5266a5c574c998"
RUNTIME = "141de52797318a506881ed8ff755f5c1b97d3d15814b6ca6a18c95ea968ca334"
Z39_INPUT = "e7dce78f954588345aa05ca27e2ee66880f829d5bbf6a4e76c95ba21bdb5c890"
SWITCHES = ("RAR_QUMOND_REGRID_GUESS", "RAR_QUMOND_REGRID_SECANT",
            "RAR_QUMOND_REGRID_GAS_HISTORY")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def stage(parent, build):
    """Verify the tested physics and output schedule before choosing the executable."""
    if not re.fullmatch("g451_z39_q_[0-9]+", parent.name):
        raise ValueError("Expected the Group 451 QUMOND restart at redshift 39")
    info = json.loads((parent/"summary.json").read_text())
    if (info["model"] != "q" or not math.isclose(info["aexp"], 1/40, rel_tol=1.e-11)
            or info["step"] <= 621 or digest(parent/"effective.nml") != Z39_INPUT
            or digest(parent/"ramses_final3d") != REFERENCE
            or digest(Path("zoom_hydro_runtime.sh")) != RUNTIME):
        raise ValueError("Unexpected parent, executable or environment")
    # Check the actual z=29 deck, including the solitary scheduled output.
    expected = (parent/"effective.nml").read_text().replace("nrestart=4\n", "nrestart=5\n")
    expected = expected.replace("nstepmax=1133\n", f"nstepmax={info['step']+512}\n")
    expected = expected.replace(f"aout={1/40:.17g}\n", f"aout={1/30:.17g}\n")
    if Path("effective.nml").read_text() != expected:
        raise ValueError("Unexpected change to the restart namelist")
    counts = {key: info[key] for key in ("particles", "active_stars", "cumulative_births", "sinks")}
    if any(not isinstance(n, int) or n < 0 for n in counts.values()):
        raise ValueError("Invalid source inventory")
    # The timing benefit was measured before stellar and sink formation only.
    use = not any(counts.values())
    identity = TRIAL if use else REFERENCE
    source = (build if use else parent)/"ramses_final3d"
    target = Path("ramses_final3d")
    if digest(source) != identity:
        raise ValueError("Unverified solver binary")
    with source.open("rb") as src, target.open("xb") as dst:
        shutil.copyfileobj(src, dst)
    target.chmod(0o700)
    if digest(target) != identity:
        raise ValueError("Incomplete solver binary")
    return dict(benchmark=1860437, parent=str(parent), counts=counts, source=str(source),
                sha256=identity, switches=list(SWITCHES) if use else [])


def audit(log, selection):
    """Report the actual solves and check every publication, including the final stop."""
    import numpy as np
    from check_qumond_cosmo_step import records
    fields = records(log, "RAR_QUMOND_PUBLICATION_V1", 10)
    mesh = records(log, "RAR_QUMOND_MPI_REGRID_V1", 4)
    guesses = records(log, "RAR_QUMOND_REGRID_GUESS_V1", 2)
    saved = records(log, "RAR_QUMOND_REGRID_GAS_HISTORY_V1", 2)
    reused = records(log, "RAR_QUMOND_REGRID_SECANT_V1", 4)
    if (not len(fields) or not np.isfinite(fields).all() or np.max(abs(fields[:,5:7])) > 1.e-9
            or np.max(abs(fields[:,7])) > 1.e-12):
        raise ValueError("Unexpected QUMOND residual or phantom imbalance")
    if selection["switches"]:
        assert selection["switches"] == list(SWITCHES) and selection["sha256"] == TRIAL
        assert len(guesses) == len(mesh)
        if len(mesh):
            np.testing.assert_allclose(guesses, mesh[:,:2], rtol=0, atol=1.e-11)
        for step, time, last, ratio in reused:
            if not (0 < ratio <= 2 and time > last and len(saved) and
                    np.any((saved[:,0] == step-1) & (abs(saved[:,1]-last) < 1.e-11))):
                raise ValueError("Unmatched QUMOND potential increment")
    elif selection["sha256"] != REFERENCE or len(guesses)+len(saved)+len(reused):
        raise ValueError("Unexpected remap in a reference run")
    return dict(publications=len(fields), iterations=int(fields[:,3:5].sum()),
                mesh_changes=len(mesh), remaps=len(guesses), histories_saved=len(saved),
                histories_used=len(reused), peak_relative_residual=float(np.max(abs(fields[:,5:7]))),
                peak_fractional_phantom_imbalance=float(np.max(abs(fields[:,7]))))


if __name__ == "__main__":
    if sys.argv[1] == "stage":
        result = stage(Path(sys.argv[2]), Path(sys.argv[3]))
    elif sys.argv[1] == "audit":
        result = audit(Path("rank_0.log").read_text(), json.loads(Path("guess.json").read_text()))
    else:
        raise ValueError("Unknown mode")
    print(json.dumps(result, indent=2, allow_nan=False))
