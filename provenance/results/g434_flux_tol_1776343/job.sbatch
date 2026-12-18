#!/bin/bash
#SBATCH --job-name=rar-g434-ftol
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_flux_tol_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_flux_tol_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_flux_tol.sbatch")
out=$base/runs/g434_flux_tol_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 1073741824
cp "$0" job.sbatch
echo "$rev" > revision.txt
new=$base/runs/g434_mpi_flux_1776222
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
git -C "$repo" archive "$rev" -- provenance/tools/{rar_evolving_thermal,g434_flux_clock,g434_flux_tol}.py tests/{qumond_thermal_clock,check_qumond_three_steps}.py tests/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py,qumond_cosmo_step.nml.in} | tar -xf -
export RAR_QUMOND_GRAVITY_KICKS=1 RAR_GLOBAL_INVENTORY=1 RAR_COOLING_COMMIT_LEDGER=1
prior=$base/runs/g434_flux_cooling_1776262
(cd "$prior";grep -Fxq G434_FLUX_COOLING_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 fields.sha256)
cmp ramses_final3d "$prior/ramses_final3d"
refined=$base/runs/g434_flux_clock_1776303
(cd "$refined";grep -Fxq G434_FLUX_CLOCK_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 fields.sha256)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1
export RAR_QUMOND_NET_FLUX=1
echo "Fixed L3-L5 gas z=49 with original cooling. No stars, metals, sinks, dust or RT.
32 hydro steps at cooling_varmax 2048 and 4096. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero dump and backup bytes. free_bytes=$free" > output_policy.txt
control=$base/runs/g434_flux_varmax_1776315
(cd "$control";grep -Fxq G434_FLUX_VARMAX_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 fields.sha256)
cmp ramses_final3d "$control/ramses_final3d"
sha256sum tests/* provenance/tools/*.py job.sbatch revision.txt ramses_final3d "$prior/artifacts.sha256" "$refined/artifacts.sha256" "$control/artifacts.sha256" > inputs.sha256
export RAR_QUMOND_EVOLVE_DT=0.00125
for limit in 2048 4096;do
    mkdir "$limit"
    for l in 3 4 5;do ln -s "$prior/1/ic$l" "$limit/ic$l";done
    for name in newtonian qumond;do
        mkdir "$limit/$name"
        sed "s/cooling_varmax=256[.]/cooling_varmax=$limit./;s/^ nstepmax=2$/ nstepmax=32/" "$prior/1/$name/effective.nml" > "$limit/$name/effective.nml"
        sha256sum "$limit/$name/effective.nml" >> inputs.sha256
        (cd "$limit/$name"
         echo "$PWD/effective.nml" >> "$out/output_policy.txt"
         mond=.false.
         if [[ $name == q* ]];then mond=.true.;fi
         for field in noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 "nstepmax=32" "use_mond=$mond" cosmo=.true. hydro=.true. poisson=.true. pic=.false. cooling=.true. "cooling_method='original'" cooling_varmax=$limit. metal=.false. eps_star=0. dust_mass_enabled=.false. rt=.false. sink=.false. use_fftw=.true. abort_on_mg_nonconvergence=.true.;do
            grep -Fxq " $field" effective.nml
         done
         srun --mpi=pmi2 -n1 --cpu-bind=cores "$out/ramses_final3d" effective.nml >run.log 2>&1
         grep -Fq 'Run completed' run.log
         grep -Fq RAR_QUMOND_EVOLVE_END_V1 run.log
         grep -Fq RAR_QUMOND_NET_FLUX_V1 run.log
         if grep -Eiq 'failed to converge|FATAL:|ERROR:|MPI_ABORT|NaN/Inf detected' run.log;then exit 1;fi
         if compgen -G 'output_*' || compgen -G 'backup_*';then exit 1;fi)
    done
done
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE PYTHONPATH="$out/tests" /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_flux_tol.py "$refined" "$control" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum [0-9]*/*/run.log [0-9]*/*/composite_*.tsv [0-9]*/*/gravity_kicks_*.tsv > fields.sha256
sha256sum summary.json output_policy.txt job.sbatch revision.txt inputs.sha256 fields.sha256 > artifacts.sha256
echo G434_FLUX_TOL_VERIFIED > COMPLETE
