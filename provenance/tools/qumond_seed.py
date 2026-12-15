"""Late synthetic fixed hierarchy, no CDM. Keep the original density contrast."""
import struct
import sys
from pathlib import Path
from shutil import copytree
from lcdm_g434_seed_pair import add_bondi

parent=Path(sys.argv[1])
copytree(parent/"ssp","ssp")
for level in (3,4,5):
    folder=f"ic{level}"
    Path(folder).mkdir()
    for f in (parent/folder).glob("ic_*"):
        data=bytearray(f.read_bytes())
        # GRAFIC record length, 3 dimensions, spacing and 3 offsets precede a.
        if struct.unpack_from("<4i",data)!=(48,)+(2**level,)*3 or data[32:36]!=struct.pack("<f",.02):
            raise ValueError(f)
        struct.pack_into("<f",data,32,.8)
        (Path(folder)/f.name).write_bytes(data)

text=(parent/"qumond_zero/effective.nml").read_text()
for old,new in (("nstepmax=7","nstepmax=2"),("sink=.false.","sink=.true.\n gpu_sink=.false."),
                ("ivar_refine=0","ivar_refine=0\n sink_refine=.false.")):
    if text.count(old)!=1:
        raise ValueError(old)
    text=text.replace(old,new)
for mode in ("off","on"):
    path=Path(mode).resolve()/"effective.nml"
    path.parent.mkdir()
    path.write_text(add_bondi(text,mode=="on"))
    (path.parent/"ic_sink").write_text("1e-8 0.03125 0.03125 0.03125 0 0 0 0 0 0.1 0 0\n")
    lines=[line.strip() for line in path.read_text().splitlines()]
    for key in """nstepmax=2 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000
        use_mond=.true. cosmo=.true. pic=.true. hydro=.true. poisson=.true. use_fftw=.true.
        levelmin=3 levelmax=5 ic_refmap_fixed=.true. nsubcycle=3*1 abort_on_mg_nonconvergence=.true.
        cooling=.true. metal=.true. eps_star=0.3 rt=.false. dust_mass_enabled=.false.
        sink=.true. create_sinks=.false. bondi=.true. g_ext_mond=0.,0.,0.""".split():
        if lines.count(key)!=1:
            raise ValueError(key)
    print(path)
