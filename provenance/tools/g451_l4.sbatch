#!/bin/bash
#SBATCH --job-name=rar-g451-l4
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l4_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l4_%j.err
# Reproduce four updates from the original Lambda CDM checkpoint at z=58.832.
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
build=$base/builds/g451_live_reader_l_1897471
old=$base/runs/g451_step621_l_1804836
src=$base/runs/g451_extend_l_1804770
rev=$1
model=l
n=$2
case $n in
    8) mem=16384; preserve=1 ;;
    32) mem=8192; preserve=0 ;;
    128) mem=6144; preserve=0 ;;
    *) exit 2 ;;
esac
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_l4.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 77309411328
if [[ $3 == stage ]];then
    out=$(mktemp -d "$base/runs/g451_l4_${n}_XXXXXXXX")
    cd "$out"
    show g451_l4.sbatch >job.sbatch
    echo "$rev" >revision.txt
    cat >parents.sha256 <<EOF
96f60dc908550f0553208198c626593bcdf40530f198172392d57c1611f16219  $build/artifacts.sha256
96ec3089fe8640418a4833e77914f3137cdb9fa36be64aa2f3d9d6e2260d0892  $build/source/bin/ramses_final3d
5c2670baf65b6bb1b55685ed5bfd46622b6cc91100ddc68adafaae4f9f4ed632  $src/checkpoint.sha256
ee40ee1e2b8866d4f07de3b20d2a7d65e8fcdd3a06bc74cc642ff1aba24ae336  $old/inputs.sha256
EOF
    sha256sum --strict --status -c parents.sha256
    (cd "$build";grep -Fxq G451_LIVE_BUILT_l COMPLETE
     sha256sum --strict --status -c artifacts.sha256 binary.sha256 inputs.sha256 parents.sha256)
    (cd "$old";sha256sum --strict --status -c inputs.sha256)
    grep -Fxq 'G451_EXTENDED_VERIFIED l' "$src/COMPLETE"
    cmp "$old/zoom_hydro_runtime.sh" <(show zoom_hydro_runtime.sh)
    for name in ic{8..12} ssp;do ln -s "$old/$name" .;done
    ln -s "$src/output_00003" .
    cp "$build/source/bin/ramses_final3d" .
    cp "$old"/{zoom_hydro_runtime.sh,check_grafic_zoom_reader.py,check_qumond_cosmo_step.py} .
    for t in zoom_epoch.py peak_qpp_p3_epoch.py g451_live_header.py;do show "$t" >"$t";done
    # Set local capacities from the same total capacity for either layout.
    sed -e 's/nstepmax=1084$/nstepmax=576/' -e 's/aout=0.020007157295233967$/aout=1.1/' \
        -e 's/ngridmax=5000000$/ngridmax=0/' -e 's/npartmax=32000000$/npartmax=0/' \
        -e 's/foutput=1000000000$/foutput=576/' "$old/effective.nml" >effective.nml
    for key in nstepmax=576 nrestart=3 noutput=1 aout=1.1 tout=1.0d100 foutput=576 fbackup=1000000000 \
        use_fftw=.true. levelmin=8 levelmax=20 ngridtot=40000000 nparttot=256000000 nsubcycle=13*1 \
        ngridmax=0 npartmax=0 nremap=10 hydro=.true. pic=.true. use_mond=.false. cosmo=.true. \
        poisson=.true. metal=.true. cooling=.true. sink=.true. sink_AGN=.true. smbh=.true. \
        agn=.true. eps_star=0.01 haardt_madau=.true. rt=.false. dust_mass_enabled=.false. \
        maxiter_fine=100 abort_on_mg_nonconvergence=.true.; do
        test "$(sed 's/^[[:space:]]*//' effective.nml|grep -Fxc "$key")" = 1
    done
    grep -aq RAR_LCDM_REPARTITION_V1 ramses_final3d
    grep -aq RAR_LCDM_RESTORED_DM_V1 ramses_final3d
    grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$base/builds/peak_morton_1791971/source/patch/lagRamses/amr_step.jaehyun.f90"
    cat >policy.txt <<EOF
G451 short LCDM hydro restart at z=58.832 on $n ranks, $mem MiB per CPU, preserve Hilbert $preserve.
Effective input $out/effective.nml
Source $src/output_00003 linked. Steps 572 to 576.
noutput=1 dummy aout=1.1 tout=1e100 foutput=576 fbackup=1000000000.
One temporary output at 576 for the spatial and particle comparison, no backups.
Reference dump 17016522480 bytes. Allow 20 GiB for output and 2 GiB for logs. Free $free bytes.
EOF
    sha256sum job.sbatch revision.txt parents.sha256 effective.nml policy.txt ramses_final3d *.py *.sh ssp/* >inputs.sha256
    cat policy.txt
    exit 0
fi
out=$3
[[ $out == "$base"/runs/g451_l4_${n}_???????? && $SLURM_NTASKS == "$n" && $SLURM_MEM_PER_CPU == "$mem" ]]
cd "$out"
test "$PWD" = "$(pwd -P)"
cmp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
mkdir claimed
trap 'echo "$LINENO" >FAILED' ERR
echo "$SLURM_JOB_ID" >claimed/jobid
sha256sum --strict --status -c parents.sha256 inputs.sha256
test output_00003 -ef "$src/output_00003"
test ! -e output_00004
cat policy.txt
echo "Available bytes at launch $free"
(cd "$src";sha256sum --strict --status -c checkpoint.sha256)
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
source zoom_hydro_runtime.sh
export RAR_HDF5_PRESERVE_HILBERT="$preserve"
env |grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)'|LC_ALL=C sort >runtime.txt
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
    --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null >launcher.log 2>&1
shopt -s nullglob
dumps=(output_*);backups=(backup_*);logs=(rank_*.log)
[[ ${dumps[*]} == 'output_00003 output_00004' && ${#backups[@]} == 0 && ${#logs[@]} == "$n" ]]
test ! -L output_00004
grep -Fxq 00004 output_00004/COMPLETE
for marker in 'Run completed' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' \
    'HDF5 particle restore done.' STELLAR_SOURCE_RESTART_IDENTITY_PASS RAR_LCDM_RESTORED_DM_V1;do
    grep -Fq "$marker" rank_0.log
done
test "$(grep -c 'Time elapsed since last coarse step:' rank_0.log)" = 4
if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' rank_*.log;then exit 1;fi
sha256sum rank_*.log launcher.log >logs.sha256
sha256sum output_00004/* >raw.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB zoom_epoch.py measure l output_00004/data_00004.h5 --cap 20 >summary.json
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB - "$n" >header.json <<'PY'
from g451_live_header import counts
from pathlib import Path
import json,sys
r=counts(Path("output_00004"))
assert r["match"] and r["step"] == 576 and r["ranks"]==int(sys.argv[1])
assert r["hdf5"] == dict(total=51043042,dm=51043042,clouds=0,sinks=0,stars=0)
print(json.dumps(r, indent=2))
PY
sha256sum --strict --status -c parents.sha256 inputs.sha256 logs.sha256 raw.sha256
sha256sum job.sbatch revision.txt policy.txt runtime.txt effective.nml claimed/jobid inputs.sha256 parents.sha256 \
    summary.json header.json logs.sha256 raw.sha256 >artifacts.sha256
echo "G451_L4_MEASURED_$n" >COMPLETE
