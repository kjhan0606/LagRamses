#!/bin/bash
#SBATCH --job-name=rar-q-accuracy
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_q_accuracy_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_q_accuracy_build_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_q_accuracy_build.sbatch")
ref=$base/builds/peak_ledger_1780782
(cd "$ref";grep -Fxq Q_LEDGER_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
out=$base/builds/peak_q_accuracy_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp -r "$ref"/{patch,*.o} .
runtime=$base/runs/rar_hilbert_restore_1763964
src=dc1f2173e99278085301d8cc63d55900778cd057
git -C "$repo" show "$src:patch/lagRamses/qumond_composite_runtime.f90" > orig.f90
cmp orig.f90 "$runtime/patch/lagRamses/qumond_composite_runtime.f90"
git -C "$repo" show "$rev:provenance/tools/peak_q_accuracy.inc" > probe.inc
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$ref/compiler.txt"
/home/kjhan/miniconda3/bin/python -IsB - "$ref" "$runtime" "$base" > build.log 2>&1 <<'PY'
from pathlib import Path
import shlex,subprocess,sys
ref,runtime,base=map(Path,sys.argv[1:])
s=Path("orig.f90").read_text()
end='  end subroutine qumond_fixed_epoch_fields'
a=s.index('  subroutine qumond_fixed_epoch_fields')
b=s.index(end)+len(end)
clone=s[a:b].replace('qumond_fixed_epoch_fields','accuracy_fields')
assert clone.count('1d-9,1200,40')==2
clone=clone.replace('1d-9,1200,40','1d-10,1200,40').replace('RAR_QUMOND_FFT_PRECOND_V1','Q_ACCURACY_PRECOND')
s=s[:b]+'\n'+clone+'\n'+s[b:]
point="    if(ierr/=0)call fail('force reconstruction')"
assert s.count(point)==1
s=s.replace(point,point+'\n'+Path("probe.inc").read_text())
Path('runtime.f90').write_text(s)
donor=base/'builds/paired_fft_1760792'
verified=base/'runs/qumond_mpi_stellar_1763434'
cmd=shlex.split(next(line for path in (donor/'make.log',verified/'build.log')
    for line in path.read_text().splitlines() if line.endswith(' -o qumond_composite_runtime.o')))
cmd[1:1]=[f'-I{runtime}',f'-I{verified}',f'-I{donor}/source/bin']
cmd[cmd.index('-I../patch/lagRamses')]='-Ipatch/lagRamses'
cmd[cmd.index('-c')+1]='runtime.f90'
link=shlex.split((ref/'build.log').read_text().splitlines()[-1])
idx=link.index(str(runtime/'qumond_composite_runtime.o'))
link[idx]='qumond_composite_runtime.o'
for c in [cmd,link]:
    print(shlex.join(c),flush=True)
    subprocess.run(c,check=True)
PY
grep -aFq Q_ACCURACY_FORCE ramses_final3d
sha256sum job.sbatch revision.txt compiler.txt build.log *.f90 probe.inc *.o ramses_final3d "$ref/artifacts.sha256" > artifacts.sha256
echo Q_ACCURACY_BUILT > COMPLETE
