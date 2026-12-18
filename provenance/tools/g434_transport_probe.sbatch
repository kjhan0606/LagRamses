#!/bin/bash
#SBATCH --job-name=rar-g434-probe
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_transport_probe_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_transport_probe_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_transport_probe.sbatch")
out=$base/runs/g434_transport_probe_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" > revision.txt
prior=$base/runs/qumond_g434_sources_1764616
grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED "$prior/COMPLETE"
grep -Fxq f0bb483b961f4244e21678eda101d351d14133b2 "$prior/revision.txt"
git -C "$repo" archive "$rev" -- tests/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py,qumond_cosmo_step.nml.in} provenance/tools/g434_transport_probe.py | tar -xf -
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
reference=$base/builds/qumond_g434_fft_1764118
original=$base/builds/paired_fft_1760792/source
restart=$base/runs/rar_hilbert_restore_1763964
verified=$base/runs/qumond_mpi_stellar_1763434
(cd "$reference";grep -Fxq G434_ADAPTIVE_MPI_FFT_RELINK_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 reference_objects.sha256)
cmp "$reference/ramses_final3d" "$prior/ramses_final3d"
git -C "$repo" show "$rev:patch/lagRamses/qumond_composite_runtime.f90" > current.f90
git -C "$repo" show dc1f2173e99278085301d8cc63d55900778cd057:patch/lagRamses/qumond_composite_runtime.f90 > donor.f90
cmp donor.f90 "$restart/patch/lagRamses/qumond_composite_runtime.f90"
/home/kjhan/miniconda3/bin/python -B - "$reference" "$original" "$restart" "$verified" <<'PYBUILD' > build.log 2>&1
from pathlib import Path
import shlex, subprocess, sys
reference,original,restart,verified = map(Path,sys.argv[1:])
donor = Path('donor.f90').read_text()
current = Path('current.f90').read_text()
start = '    allocate(rhs(mesh%n))'
end = '    call composite_solve(mesh,rhs,pn'
assert current.count(start)==donor.count(start)==1
Path('qumond_composite_runtime.f90').write_text(donor[:donor.index(start)]+
    current[current.index(start):current.index(end)]+donor[donor.index(end):])
obj='qumond_composite_runtime.o'
cmd=shlex.split(next(l for l in (original.parent/'make.log').read_text().splitlines()
                     if l.startswith('mpiifx ') and l.endswith(' -o '+obj)))
cmd[cmd.index('-I../patch/lagRamses')]=f'-I{restart}/patch/lagRamses'
cmd[1:1]=[f'-I{restart}',f'-I{verified}',f'-I{original}/bin']
cmd[cmd.index('-c')+1]='qumond_composite_runtime.f90'
link=shlex.split(next(l for l in (reference/'build.log').read_text().splitlines()
                      if l.startswith('mpiifx ') and ' -o ramses_final3d ' in l))
link=[obj if Path(a).name==obj else str(reference/a) if a.endswith('.o') else a for a in link]
assert link.count(obj)==1
for args in (cmd,link):
    print(shlex.join(args),flush=True)
    subprocess.run(args,check=True)
PYBUILD
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_EVOLVE_DT=0.02
python=(env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE PYTHONPATH="$out/tests" /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_transport_probe.py)
"${python[@]}" prepare
echo "Newtonian and QUMOND gas diagnostic, L3-L5, 1 step, no stars, sinks, cooling, metals, dust or RT.
noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9, zero dumps, zero backups, 0 bytes. free_bytes=$free" > output_policy.txt
sha256sum *.f90 build.log job.sbatch revision.txt ramses_final3d tests/* provenance/tools/*.py */effective.nml */ic?/ic_* > inputs.sha256
for name in constant sine boost reverse linear flat qconstant weak qweak;do
    (cd "$name"
     echo "$PWD/effective.nml" >> "$out/output_policy.txt"
     mond=.false.
     if [[ $name == q* ]];then mond=.true.;fi
     for field in noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 nstepmax=1 "use_mond=$mond" cosmo=.true. hydro=.true. poisson=.true. pic=.false. cooling=.false. rt=.false. sink=.false. use_fftw=.true. abort_on_mg_nonconvergence=.true.;do
         grep -Fxq " $field" effective.nml
     done
     srun --mpi=pmi2 --cpu-bind=cores "$out/ramses_final3d" effective.nml > run.log 2>&1
     grep -Fq 'Run completed' run.log
     if grep -Eiq 'failed to converge|FATAL:|ERROR:|MPI_ABORT|NaN/Inf detected' run.log;then exit 1;fi
     test -z "$(find . -maxdepth 1 -type d \( -name 'output_*' -o -name 'backup_*' \) -print -quit)")
done
"${python[@]}" check > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum summary.json output_policy.txt job.sbatch revision.txt inputs.sha256 > artifacts.sha256
echo G434_TRANSPORT_PROBE_VERIFIED > COMPLETE
