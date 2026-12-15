"""Late synthetic fixed hierarchy, no CDM. Keep the original density contrast."""
import struct
import sys
from pathlib import Path
from shutil import copytree
from lcdm_g434_seed_pair import add_bondi

if sys.argv[2:] not in ([],["--dense"],["--regrid"]):
    raise ValueError("Unknown seed fixture")
dense = bool(sys.argv[2:])
regrid = sys.argv[2:]==["--regrid"]
steps = 8 if dense else 2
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
        struct.pack_into("<f",data,32,.4 if dense else .8)
        if dense and f.name=="ic_deltab":
            # Compensated single-cell peak. Each coarse density is exactly
            # the volume average of its children, including the peak.
            n = 2**level
            size = 4*n*n
            if len(data)!=56+n*(size+8):
                raise ValueError("Unexpected GRAFIC plane length")
            for k in range(n):
                off=56+k*(size+8)
                if any(struct.unpack_from("<i",data,j)[0]!=size for j in (off,off+4+size)):
                    raise ValueError("Invalid plane marker")
                struct.pack_into(f"<{n*n}f",data,off+4,*([-.125]*(n*n)))
                if k==n//2:
                    struct.pack_into("<f",data,off+4+4*k*(n+1),.125*(n**3-1))
        (Path(folder)/f.name).write_bytes(data)

text=(parent/"qumond_zero/effective.nml").read_text()
for old,new in (("nstepmax=7",f"nstepmax={steps}"),("sink=.false.","sink=.true.\n gpu_sink=.false."),
                ("ivar_refine=0","ivar_refine=0\n sink_refine=.false.")):
    if text.count(old)!=1:
        raise ValueError(old)
    text=text.replace(old,new)
if regrid:
    for old,new in (("ic_refmap_fixed=.true.","ic_refmap_fixed=.false."),
                    ("m_refine=5*-1.","m_refine=60.,7.02,3*-1.\n interpol_var=0\n interpol_type=0"),
                    ("ngridtot=15000","ngridtot=15000\n ngridmax_auto=.false.")):
        if text.count(old)!=1:
            raise ValueError(old)
        text=text.replace(old,new)
fixed=".false." if regrid else ".true."
for mode in ("off","on"):
    path=Path(mode).resolve()/"effective.nml"
    path.parent.mkdir()
    path.write_text(add_bondi(text,mode=="on"))
    (path.parent/"ic_sink").write_text("1e-8 0.03125 0.03125 0.03125 0 0 0 0 0 0.1 0 0\n")
    lines=[line.strip() for line in path.read_text().splitlines()]
    for key in f"""nstepmax={steps} noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000
        use_mond=.true. cosmo=.true. pic=.true. hydro=.true. poisson=.true. use_fftw=.true.
        levelmin=3 levelmax=5 ic_refmap_fixed={fixed} nsubcycle=3*1 abort_on_mg_nonconvergence=.true.
        cooling=.true. metal=.true. eps_star=0.3 n_star=0.01 m_star=0.1 gamma=1.6666666666666667 rt=.false. dust_mass_enabled=.false.
        sink=.true. create_sinks=.false. bondi=.true. g_ext_mond=0.,0.,0.""".split():
        if lines.count(key)!=1:
            raise ValueError(key)
    print(path)
