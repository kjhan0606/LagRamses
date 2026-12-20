"""Specialize the archived segment validator and test the two restart schedules."""
from pathlib import Path
import hashlib
import json
import sys

sys.path.insert(0,".")
from boundary import verify


def exactly(source,a,b):
    assert source.count(a)==1
    return source.replace(a,b)


raw = Path("effective.nml").read_bytes()
assert hashlib.sha256(raw).hexdigest()=="7fb66d9478e6a29ddb374ab032caf52ef184a7ce95bd48ec7e2e8a82fb93c7ea"
base = raw.decode()
orig = Path("original.py").read_text()
for start,stop,src in ((160,240,2),(240,320,3)):
    deck = exactly(base," nrestart=2\n",f" nrestart={src}\n")
    deck = exactly(deck," nstepmax=321\n",f" nstepmax={stop+1}\n")
    deck = exactly(deck," foutput=320\n",f" foutput={stop}\n")
    for item in (" noutput=1"," aout=1.1"," tout=1.0d100"," fbackup=1000000000",
                 " use_mond=.true."," abort_on_mg_nonconvergence=.true."," use_fftw=.true.",
                 " sink_AGN=.true."," metal=.true."," cooling=.true."," hydro=.true.",
                 " rt=.false."," dust_mass_enabled=.false."," levelmax=14"):
        name = item.strip().split("=")[0]
        found = [line.strip() for line in deck.splitlines() if line.strip().split("=")[0]==name]
        assert found==[item.strip()],(item,found)
    assert [n for n in range(start,stop+1) if n%stop==0]==[stop]
    Path(f"step{stop}.nml").write_text(deck)
    code = exactly(orig,"assert start == 160",f"assert start == {start}")
    code = exactly(code,"stop, number = 320, 3",f"stop, number = {stop}, {src+1}")
    code = exactly(code,"output_00002/data_00002.h5",f"output_{src:05d}/data_{src:05d}.h5")
    compile(code,"audit","exec")
    Path(f"audit{stop}.py").write_text(code)
parent = json.loads(Path("parent.json").read_text())
verify("00002",160,"parent.json")
for wrong in (dict(checkpoint_step=240),dict(max_residual=1.1e-9),dict(aexp=1.),dict(time=0.)):
    Path("invalid.json").write_text(json.dumps(dict(parent,**wrong)))
    try:
        verify("00002",160,"invalid.json")
    except AssertionError:
        pass
    else:
        raise AssertionError(wrong)
print("SPLIT_PREFLIGHT_VERIFIED")
