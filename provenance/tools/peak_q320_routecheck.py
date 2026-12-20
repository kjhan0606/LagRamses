"""Regression and rejection cases for a split l_PP trajectory."""
import json
from pathlib import Path
import sys
import tempfile
import h5py

sys.path.insert(0,".")
from peak_q320_route import chain, SEGMENTS, inspect_dump

record = json.loads(Path("q_route.json").read_text())
root = Path(record["root"])
assert record["trail"][0]["job"]==1789254
assert record["number"]=="00002" and record["aexp"]==record["first"]
report = json.loads((root/"summary.json").read_text())
errors = []


def reject(label,func,*args):
    try:
        func(*args)
    except (AssertionError,ValueError,FileNotFoundError):
        errors.append(label)
    else:
        raise AssertionError(label)


assert chain(1789313,320)==[1789254,1789313]
assert chain(1796032,320)==[1789254,1796032]
assert chain(1796621,320)==[1789254,1796620,1796621]
reject("intermediate as final",chain,1796620,320)
reject("other site",chain,1790730,320)
reject("incomplete route",chain,1796620,240)
reject("old state as 320",inspect_dump,root,320,2,dict(report,checkpoint_step=320))
reject("wrong index",inspect_dump,root,160,3,report)
with tempfile.TemporaryDirectory(dir=".") as tmp:
    work = Path(tmp)
    # The synthetic headers test identity only. No fields or simulation data.
    for step,number in ((240,3),(320,4)):
        folder = work/f"output_{number:05d}"
        folder.mkdir()
        (folder/"COMPLETE").write_text(f"{number:05d}\n")
        file = folder/f"data_{number:05d}.h5"
        with h5py.File(file,"w") as h:
            h.create_group("header").attrs.update(dict(nstep_coarse=step,
                    qumond_source_generation=step,qumond_previous_step=step-1,
                    qumond_source_mode=63,qumond_force_enabled=1,qumond_birth_level=14,
                    ncpu=16,nlevelmax=14,aexp=.012 if step==240 else .013,time=-61.))
    fake = dict(checkpoint_step=320,max_residual=1.e-10,checkpoint=dict(bytes=file.stat().st_size),
                aexp=.013,time=-61.)
    assert inspect_dump(work,320,4,fake)==.013
    reject("dump 3 instead of 4",inspect_dump,work,320,3,fake)
    for k,v in dict(qumond_source_generation=240,qumond_source_mode=127,
                    nstep_coarse=240,qumond_force_enabled=0,qumond_previous_step=239,
                    aexp=.012,time=-62.).items():
        with h5py.File(file,"r+") as h:
            a = h["header"].attrs
            old = a[k]
            a.modify(k,v)
        assert file.stat().st_size==fake["checkpoint"]["bytes"]
        reject(k,inspect_dump,work,320,4,fake)
        with h5py.File(file,"r+") as h:
            h["header"].attrs.modify(k,old)
        assert inspect_dump(work,320,4,fake)==.013
assert len(errors)==13
Path("tests.json").write_text(json.dumps(dict(real_step=160,fixture_steps=[240,320],
                        rejected=errors,split=chain(1796621,320)),indent=2)+"\n")
print("ROUTE_CHECKED")
