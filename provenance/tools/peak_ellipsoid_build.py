"""Relink frozen objects first. Change only the L14 sampling call and its routine."""
from pathlib import Path
import shlex
import subprocess
import sys

branch, path = sys.argv[1:]
base = Path(path)
q = branch == "q"
bins = base/"source/bin" if q else base
inc = (base/"source/patch/lagRamses") if q else base
source = "amr_step.jaehyun.f90"
lines = (base/("make.log" if q else "build.log")).read_text().splitlines()
link = shlex.split([s for s in lines if " -o ramses_final3d " in s][-1])
compile_line, = [s for s in lines if " -o amr_step.jaehyun.o" in s]
opts = shlex.split(compile_line)
opts = opts[:opts.index("-c")]
assert opts[0] == link[0] == "mpiifx" and "-DNDIM=3" in opts
assert f"-DNVAR={19 if q else 18}" in opts
assert "-DUSE_FFTW" in opts
for i,s in enumerate(link):
    if s.endswith(".o"):
        link[i] = str(bins/s)
idx, = [i for i,s in enumerate(link) if Path(s).name=="amr_step.jaehyun.o"]
def run(cmd):
    print(shlex.join(cmd),flush=True)
    subprocess.run(cmd,check=True)
with open("objects.sha256","x") as stream:
    subprocess.run(["sha256sum",*[s for s in link if s.endswith(".o")]],stdout=stream,check=True)
if q:
    # The fixed-epoch builds regenerated write_gitinfo.o with a later date.
    # Restore the original build stamp from the archived compiler invocation.
    imports = next(i for i,s in enumerate(lines) if " -o write_gitinfo.o" in s)
    stamp = shlex.split(lines[imports-1].rstrip("\\")+lines[imports])
    assert stamp[0]=="mpiifx" and stamp[-3:]==["../amr/write_gitinfo.f90","-o","write_gitinfo.o"]
    assert any("12/19/26-09:53:39" in s for s in stamp)
    stamp[-3] = str(base/"source/amr/write_gitinfo.f90")
    run(stamp[:1]+["-I"+str(bins)]+stamp[1:])
    w, = [i for i,s in enumerate(link) if Path(s).name=="write_gitinfo.o"]
    link[w]="write_gitinfo.o"
run(link)
if not q:
    run(["cmp","ramses_final3d",str(bins/"ramses_final3d")])
else:
    import re
    import hashlib
    def normalized(file):
        # Exclude only the build ID payload and random ifx filenames in the
        # non-loadable symbol string table. Compare the entire remaining ELF.
        data = bytearray(file.read_bytes())
        header = subprocess.check_output(["readelf","-SW",str(file)],text=True)
        for sec in [".note.gnu.build-id", ".strtab"]:
            row, = [s.split("]",1)[1].split() for s in header.splitlines() if f"] {sec} " in s]
            start, size = int(row[3],16), int(row[4],16)
            if sec==".note.gnu.build-id":
                assert size==36 and data[start+12:start+16]==b"GNU\0"
                data[start+16:start+36]=bytes(20)
            else:
                assert row[6]=="0"
                buf=data[start:start+size]
                data[start:start+size]=re.sub(rb"ifx[A-Za-z0-9]{6}\.i90\x00",b"ifx000000.i90"+bytes(1),buf)
        print(file,hashlib.sha256(data).hexdigest(),flush=True)
        return data
    assert normalized(Path("ramses_final3d")) == normalized(bins/"ramses_final3d")
Path("ramses_final3d").rename("original")
text = (inc/source).read_text()
marker = "     end if ! legacy gravity versus fixed-source composite publication"
assert text.count(marker)==1
call = "     if(ilevel==14.and.nstep_coarse==0)call rar_initial_force_sample()"
Path(source).write_text(text.replace(marker,marker+"\n"+call)+"\n"+Path("../probe.f90").read_text())
opts = [arg for arg in opts if arg not in ("-I../patch/lagRamses","-Ipatch/lagRamses")]
includes = ["-I"+str(bins),"-I"+str(inc)]
if not q:
    includes.append("-I"+str(base/"patch/lagRamses"))
run(opts+includes+["-c",source,"-o","amr_step.jaehyun.o"])
link[idx] = "amr_step.jaehyun.o"
run(link)
