#!/bin/bash
#SBATCH --job-name=rar-cloud-move
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_cloud_move_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_cloud_move_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_cloud_move.sbatch")
case ${2:-fast} in
  fast) root=$base/runs/peak_cloud_move_v3;deck=peak_cloud_move;export TEST_BOOST=4 ;;
  limited) root=$base/runs/peak_cloud_limited_v1;deck=peak_cloud_limited;export TEST_BOOST=0.4 ;;
  *) exit 2 ;;
esac
build=$base/builds/peak_cloud_build_1777028
prior=$base/runs/peak_dual_restart_1776522
cd "$root"
mkdir claimed
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$SLURM_JOB_ID" > jobid.txt
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 2147483648
(cd "$build";grep -Fxq CLOUD_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
git -C "$repo" diff --quiet "$(cat "$build/revision.txt")" "$rev" -- patch amr bin pm hydro poisson
(cd "$prior";grep -Fxq DUAL_BIRTH_RESTART_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cmp run/effective.nml <(git -C "$repo" show "$rev:provenance/tools/$deck.nml")
echo "$root/run/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero dumps or backups. Budget 2 GiB free=$free." > policy.txt
ln -s "$prior"/{ssp,ic3,ic4,ic5} .
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_EVOLVE_DT=0.05
export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1 RAR_QUMOND_FFT_PRECOND=1
export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.0625 RAR_NATIVE_SINK_CLOUD_WIDTH=0.0625
(cd "$build";sha256sum --strict --status -c objects.sha256)
mpiifx --version > compiler.txt
cmp compiler.txt "$build/compiler.txt"
mkdir bin
cp "$build"/source/bin/*.{mod,o} bin/
git -C "$repo" archive "$rev" patch/lagRamses/{amr_index.h,qumond_composite_particles.f90,qumond_composite_runtime.f90,flag_utils.kjhan.f90} | tar xf -
py=/home/kjhan/miniconda3/bin/python
cd bin
"$py" -IsB - "$build" <<'PY' > ../compile.log 2>&1
from pathlib import Path
import os, sys, subprocess, shlex
log=Path(sys.argv[1],"make.log").read_text().splitlines()
def command(suffix):
    cmd,=[shlex.split(line) for line in log if line.startswith("mpiifx ") and (" -o "+suffix+" ") in line+" "]
    return cmd
def run(cmd):
    print(shlex.join(cmd),flush=True)
    subprocess.run(cmd,check=True)
p=Path("../patch/lagRamses/flag_utils.kjhan.f90")
src=p.read_text()
assert src.count("call userflag_fine(ilevel)")==1
p.write_text(src.replace("call userflag_fine(ilevel)","if(nstep_coarse<4)call userflag_fine(ilevel)"))
run(command("flag_utils.kjhan.o"))
p=p.with_name("qumond_composite_runtime.f90")
src=p.read_text()
assert src.count("nflag=nflag+added")==1
src=src.replace("nflag=nflag+added","write(*,*) 'CLOUD_PARENT_COUNT',nstep_coarse,lev,myid,added\n          nflag=nflag+added")
tag="    call qumond_restore_published()\n    leaves=global_leaves()"
assert src.count(tag)==1
p.write_text(src.replace(tag,tag+"\n    call native_particles_export(export_count)\n    export_count=export_count+1"))
p=p.with_name("qumond_composite_particles.f90")
src=p.read_text()
tag="    start_x=xp(slots,:);start_v=vp(slots,:);start_a=accel"
assert src.count(tag)==1
boost=float(os.environ["TEST_BOOST"])
p.write_text(src.replace(tag,f"""    if(nstep_coarse==5)then
       vp(slots,2)=vp(slots,2)+{boost}d0
       vp(slots,1)=vp(slots,1)+{boost/2}d0
    endif
"""+tag))
run(command("qumond_composite_particles.o"))
run(command("qumond_composite_runtime.o"))
run(command("ramses_final3d"))
PY
cd ..
git -C "$repo" show "$rev:provenance/tools/peak_cloud_move.py" > measure.py
sha256sum job.sbatch revision.txt policy.txt run/effective.nml ic*/* ssp/* bin/ramses_final3d measure.py patch/lagRamses/* "$build/artifacts.sha256" > inputs.sha256
cd run
export RAR_QUMOND_GRAVITY_KICKS=1
srun --mpi=pmi2 --cpu-bind=cores --output=rank_%t.log --error=rank_%t.log ../bin/ramses_final3d effective.nml > launcher.log 2>&1
grep -Fq 'Run completed' rank_0.log
if [[ "$deck" == peak_cloud_limited ]];then grep -Fq "MUSCL: minmod with sound speed velocity slope limit" rank_0.log;fi
if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|did not converge' rank_*.log;then exit 1;fi
if compgen -G 'output_*' || compgen -G 'backup_*';then exit 1;fi
cd ..
"$py" -IsB measure.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum run/particle*.tsv > motion.sha256
sha256sum job.sbatch *.txt compile.log inputs.sha256 motion.sha256 run/{effective.nml,rank_*.log,launcher.log} measure.py summary.json > artifacts.sha256
echo CLOUD_MOVE_VERIFIED > COMPLETE
