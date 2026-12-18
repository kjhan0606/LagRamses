# Sourced only from the isolated gas diagnostic on Grammar.
original=$base/builds/paired_fft_1760792/source
git -C "$repo" show 8e0319abfdea32c20414e68d004b35db7141b0ae:patch/cuRamses/godunov_fine.kjhan.f90 > godunov_fine.kjhan.f90
cmp godunov_fine.kjhan.f90 "$original/patch/cuRamses/godunov_fine.kjhan.f90"
git -C "$repo" show "$rev:provenance/tools/g434_net_flux.patch" > test.patch
patch --batch --forward --fuzz=0 -p1 < test.patch
/home/kjhan/miniconda3/bin/python -B - "$prior" <<'PY' > build.log 2>&1
from pathlib import Path
import shlex
import subprocess
import sys
prior=Path(sys.argv[1])
compile_line,link_line=[shlex.split(x) for x in (prior/'build.log').read_text().splitlines() if x.startswith('mpiifx ')]
obj='godunov_fine.kjhan.o'
compile_line[compile_line.index('-c')+1]='godunov_fine.kjhan.f90'
compile_line[-1]=obj
link=[obj if Path(a).name==obj else str(prior/a) if a.endswith('.o') else a for a in link_line]
assert link.count(obj)==1 and str(prior/'qumond_composite_runtime.o') in link
for args in (compile_line,link):
    print(shlex.join(args),flush=True)
    subprocess.run(args,check=True)
PY
