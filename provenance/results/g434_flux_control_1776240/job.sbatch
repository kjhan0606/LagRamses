#!/bin/bash
#SBATCH --job-name=rar-g434-fctrl
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_flux_control_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_flux_control_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_flux_control.sbatch")
out=$base/runs/g434_flux_control_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 1073741824
cp "$0" job.sbatch
echo "$rev" > revision.txt
old=$base/runs/g434_drift_1776132
new=$base/runs/g434_mpi_flux_1776222
(cd "$old";grep -Fxq G434_DRIFT_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 fields.sha256)
(cd "$new";grep -Fxq G434_MPI_FLUX_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$new/ramses_final3d" .
grep '  ramses_final3d$' "$new/inputs.sha256" | sha256sum -c -
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_EVOLVE_DT=0.02
echo "Fixed L3-L5 periodic gas only. No stars, radiation, dust, sinks, metals or cooling.
32 steps, noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero dumps/backup bytes. free_bytes=$free" > output_policy.txt
sha256sum job.sbatch revision.txt ramses_final3d "$old/artifacts.sha256" "$new/artifacts.sha256" > inputs.sha256
for mode in default zero mismatch invalid; do
  for name in constant qconstant weak qweak; do
    unset RAR_QUMOND_NET_FLUX
    if [[ $mode == zero ]];then export RAR_QUMOND_NET_FLUX=0;fi
    if [[ $mode == mismatch || $mode == invalid ]];then
        [[ $name == qconstant ]] || continue
    fi
    ref=$old/${name}_32
    dst=${mode}_$name
    mkdir "$dst"
    cp "$ref/effective.nml" "$dst/"
    for l in 3 4 5;do ln -s "$ref/ic$l" "$dst/ic$l";done
    sha256sum "$dst/effective.nml" >> inputs.sha256
    (cd "$dst"
         echo "$PWD/effective.nml" >> "$out/output_policy.txt"
         mond=.false.
         if [[ $name == q* ]];then mond=.true.;fi
         for field in noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 nstepmax=32 "use_mond=$mond" cosmo=.true. hydro=.true. poisson=.true. pic=.false. cooling=.false. rt=.false. sink=.false. use_fftw=.true. abort_on_mg_nonconvergence=.true.;do
            grep -Fxq " $field" effective.nml
         done
    case $mode in
      mismatch|invalid)
        srun --mpi=pmi2 -n4 --cpu-bind=cores bash -c '
          export RAR_QUMOND_NET_FLUX=$((SLURM_PROCID % 2))
          if [[ $1 == invalid ]];then export RAR_QUMOND_NET_FLUX=2;fi
          exec ../ramses_final3d effective.nml' _ "$mode" >run.log 2>&1 || true
        grep -Fq 'ERROR: invalid or inconsistent RAR_QUMOND_NET_FLUX' run.log
        if grep -Eq 'Run completed|RAR_QUMOND_NET_FLUX_V1' run.log || compgen -G 'composite_epoch_00001*';then exit 1;fi
        echo "$dst rejected" >> ../summary.txt ;;
      *)
        srun --mpi=pmi2 -n1 --cpu-bind=cores ../ramses_final3d effective.nml >run.log 2>&1
        grep -Fq 'Run completed' run.log
        if grep -Eiq 'RAR_QUMOND_NET_FLUX_V1|failed to converge|FATAL:|ERROR:|MPI_ABORT|NaN/Inf detected' run.log;then exit 1;fi
        fields=(composite_epoch_*_leaf.tsv)
        test "${#fields[@]}" -eq 33
        for f in "${fields[@]}";do cmp "$ref/$f" "$f";done
        echo "$dst 33 identical" >> ../summary.txt ;;
    esac
    if compgen -G 'output_*' || compgen -G 'backup_*';then exit 1;fi)
  done
done
sha256sum --strict --status -c inputs.sha256
sha256sum */run.log */composite_epoch_*_leaf.tsv > fields.sha256
sha256sum summary.txt output_policy.txt job.sbatch revision.txt inputs.sha256 fields.sha256 > artifacts.sha256
echo G434_FLUX_CONTROL_VERIFIED > COMPLETE
