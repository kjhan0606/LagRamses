"""Make and re-check both effective L11 initial-step namelists from the registered pilot."""
import hashlib
from pathlib import Path
import re
import sys


def build(b):
    src = Path("donor.nml").read_bytes()
    assert hashlib.sha256(src).hexdigest()=={
        "q":"7e01ba1b586885d536ebda13a3a3584ff2d3944b0e2a6767f87d7f2fe0de975a",
        "l":"cedf39dcd0193754577904993a17d631d4f422aab326124b366225d2e0bfbbd5"}[b]
    text = src.decode()
    text,n = re.subn(r'(?m)^ +initfile\([567]\)=.*\n','',text)
    assert n==3 and text.count("initfile(")==4
    edits = {"rar_birth_level=14":"rar_birth_level=11"}
    if b=="q":
        edits.update({"levelmax=14":"levelmax=11","nsubcycle=7*1":"nsubcycle=4*1",
                      "nexpand=7*0":"nexpand=4*0",
                      "m_refine=2097152.,262144.,32768.,4096.,512.,64.":"m_refine=4096.,512.,64."})
    else:
        dm = (1-.04930169880390167/.3149999976158142)/8**11
        edits.update({"levelmax=15":"levelmax=12","nsubcycle=12*1":"nsubcycle=5*1",
            "! Compact pilot, z=99 L8-14 ICs, L15 allowed.":"! Wide L8-11 ICs, one step with L12 allowed.",
            "mass_cut_refine=3.83573328362753845d-13":"mass_cut_refine="+format(2*dm,".17e").replace("e","d")})
    for old,new in edits.items():
        assert text.count(old+"\n")==1
        text = text.replace(old+"\n",new+"\n")
    return text


mode,b = sys.argv[1:]
p = Path("effective.nml")
expected = build(b)
if mode=="stage":
    with p.open("x") as f:
        f.write(expected)
else:
    assert mode=="verify"
assert p.read_text()==expected
for line in ("nrestart=0","nstepmax=1","noutput=1","aout=1.1","tout=1.0d100",
             "foutput=1000000000","fbackup=1000000000","agn_coarse_dump=.false.",
             "levelmin=8","rar_birth_level=11","cooling=.true.","sink_AGN=.true.",
             "hydro=.true.","use_fftw=.true.","rt=.false.","dust_mass_enabled=.false."):
    assert [v.strip() for v in expected.splitlines()].count(line)==1
print(str(p.resolve()),hashlib.sha256(p.read_bytes()).hexdigest())
