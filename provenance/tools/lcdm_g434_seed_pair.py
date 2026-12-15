"""Single seeded BH stress test using the 1752410 primordial source box."""
from pathlib import Path
import hashlib


def deck(text,on):
    if hashlib.sha256(text.encode()).hexdigest()!="1d60bf037946d5efa941d57f19b5fe98a8468ee4faab8429742c4ee7198f03f6":
        raise ValueError("Unexpected stellar parent")
    for old,new in (("sink=.false.","sink=.true.\n gpu_sink=.false."),("levelmax=5","levelmax=10"),
                    ("nsubcycle=3*1","nsubcycle=10*1"),("nexpand=5*0","nexpand=10*0"),
                    ("m_refine=5*4.","m_refine=10*4.\n sink_refine=.false.")):
        if text.count(old)!=1:
            raise ValueError(old)
        text=text.replace(old,new)
    return add_bondi(text,on)


def add_bondi(text,on):
    flag=".true." if on else ".false."
    text=text.replace("&PHYSICS_PARAMS",f"""&PHYSICS_PARAMS
 sink_AGN={flag}
 agn=.true.
 smbh=.true.
 bondi=.true.
 spin_bh=.false.
 mad_jet=.false.
 drag=.false.
 agn_coarse_dump=.true.
 eAGN_T=0.15
 eAGN_K=1.0
 X_floor=1.d-12
 TAGN=0.
 rAGN=0.""")
    return text+"""
&SINK_PARAMS
 create_sinks=.false.
 nsinkmax=8
 accretion_scheme='bondi'
 eddington_limit=.true.
/
"""


if __name__=="__main__":
    ref=Path("parent.nml").read_text()
    for mode in ("off","on"):
        folder=Path(mode)
        folder.mkdir()
        path=folder/"effective.nml"
        path.write_text(deck(ref,mode=="on"))
        if path.read_text()!=deck(ref,mode=="on"):
            raise ValueError("Staging mismatch")
        # Centre of an L4 mask cell, cloud radius 4/(1024*a) < 0.20 box.
        (folder/"ic_sink").write_text("1e-8 0.03125 0.03125 0.03125 0 0 0 0 0 0.1 0 0\n")
        print(path.resolve())
