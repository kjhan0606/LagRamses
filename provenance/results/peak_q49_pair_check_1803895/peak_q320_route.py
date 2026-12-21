"""Check the measured l_PP QUMOND epoch and its exact checkpoint ancestry."""
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

import h5py

RUNS = Path("/gpfs/kjhan/RAR_QUMOND/runs")
# Producer -> (directory, checkpoint step, dump number, predecessor, source revision).
SEGMENTS = {
    1789254: ("peak_calibrated_segment_1789254",160,2,None,"e895106cfd51417e5358e7f97525fdcfbda03646"),
    1789313: ("peak_q320_1789313",320,3,1789254,"91845fdcd8972e10a80d76be1a19c969cf8f7b46"),
    1796032: ("peak_q320_1796032",320,3,1789254,"91845fdcd8972e10a80d76be1a19c969cf8f7b46"),
    1796620: ("peak_split_1796620",240,3,1789254,"df8c15ba28daede964e91ac6768699cd369d3635"),
    1796621: ("peak_split_1796621",320,4,1796620,"df8c15ba28daede964e91ac6768699cd369d3635"),
}
EXE = "587739a928dfcadb3cb3a1a77084962770e6c91ac08b66bfa7c9b662d962d74d"
BASE = "b709cda2090f3bdfc90e044d3c3cfa84c9ff1db5e4711777b655ea2f3d66b9b4"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def chain(producer, step):
    if producer not in SEGMENTS or SEGMENTS[producer][1]!=step or step not in (160,320):
        raise ValueError("Wrong l_PP producer for the requested comparison")
    jobs = []
    while producer is not None:
        jobs.append(producer)
        producer = SEGMENTS[producer][3]
    return jobs[::-1]


def inspect_dump(path, step, number, report):
    suffix = f"{number:05d}"
    d = path/"output_{}".format(suffix)
    h5 = d/f"data_{suffix}.h5"
    assert not d.is_symlink() and not h5.is_symlink()
    assert (d/"COMPLETE").read_text().strip()==suffix
    assert report["checkpoint_step"]==step and report["max_residual"]<=1.e-9
    assert h5.stat().st_size==report["checkpoint"]["bytes"]
    with h5py.File(h5,"r") as f:
        attrs = f["header"].attrs
        val = lambda k: attrs[k].item()
        assert val("nstep_coarse")==val("qumond_source_generation")==step
        assert val("qumond_source_mode")==63 and val("qumond_birth_level")==14
        assert val("ncpu")==16 and val("nlevelmax")==14
        if "qumond_force_enabled" in attrs:
            assert val("qumond_force_enabled")==1
        if "qumond_previous_step" in attrs:
            assert val("qumond_previous_step")==step-1
        for k in ("aexp","time"):
            assert math.isclose(val(k),report[k],rel_tol=0,abs_tol=1.e-11)
        measured = float(val("aexp"))
    assert .01007596192292711<measured<.02
    return measured


def verify(producer, step):
    trail = []
    for job in chain(producer,step):
        directory, expected, number, parent, rev = SEGMENTS[job]
        root = RUNS/directory
        assert root.is_dir() and root.resolve()==root
        marker = "REFERENCE_DUAL_L14_SEGMENT_VERIFIED" if parent is None else f"Q{expected}_VERIFIED"
        assert (root/"COMPLETE").read_text().strip()==marker
        assert (root/"revision.txt").read_text().strip()==rev
        if job==1796032:
            assert (root/"recovery/COMPLETE").read_text().strip()=="PEAK_Q320_TIMEOUT_REPLAY_VERIFIED"
            subprocess.run(["sha256sum","--strict","--status","-c","launch.sha256"],
                           cwd=root/"recovery",check=True)
        if job in (1796620,1796621):
            source = 1789313 if job==1796620 else 1796620
            assert (root/"transition.txt").read_text().split()==[str(expected),str(source),"1796602"]
        if parent is not None:
            prior = RUNS/SEGMENTS[parent][0]
            assert (root/f"output_{number-1:05d}").samefile(prior/f"output_{number-1:05d}")
            assert sha(root/"parent.json")==sha(prior/"summary.json")
            assert sha(root/"parent.log")==sha(prior/"rank_0.log")
        else:
            assert sha(root/"artifacts.sha256")==BASE
        assert sha(root/"ramses_final3d")==EXE
        assert f"output_{number:05d}/data_{number:05d}.h5" in [
            line.split(maxsplit=1)[1] for line in (root/"full.sha256").read_text().splitlines()]
        subprocess.run(["sha256sum","--strict","--status","-c","inputs.sha256",
                        "artifacts.sha256","full.sha256"],cwd=root,check=True)
        report = json.loads((root/"summary.json").read_text())
        epoch = inspect_dump(root,expected,number,report)
        if trail:
            assert epoch>trail[-1]["aexp"]
        trail.append(dict(job=job,step=expected,number=number,aexp=epoch,
                          manifest=sha(root/"artifacts.sha256")))
    return dict(root=str(root),number=f"{number:05d}",aexp=epoch,first=trail[0]["aexp"],trail=trail)


def routed_number(root):
    """Read only the endpoint certified by the staged l_PP chain."""
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    result = json.loads(Path("q_route.json").read_text())
    assert Path(root).resolve()==Path(result["root"])
    endpoint = result["trail"][-1]
    order = chain(endpoint["job"],320)
    assert [t["job"] for t in result["trail"]]==order
    for item in result["trail"]:
        assert (item["step"],item["number"])==SEGMENTS[item["job"]][1:3]
    assert Path(result["root"])==RUNS/SEGMENTS[order[-1]][0]
    assert sha(Path(root)/"artifacts.sha256")==endpoint["manifest"]
    assert endpoint["number"]==int(result["number"])
    return endpoint["number"]


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    result = verify(int(sys.argv[1]),int(sys.argv[2]))
    Path("q_route.json").write_text(json.dumps(result,indent=2)+"\n")
    print(result["root"],result["number"],repr(result["aexp"]),repr(result["first"]))
