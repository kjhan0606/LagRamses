#!/bin/bash
#SBATCH --job-name=rar-g434-mflux
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_mpi_flux_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_mpi_flux_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_mpi_flux.sbatch")
out=$base/runs/g434_mpi_flux_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 1073741824
cp "$0" job.sbatch
echo "$rev" > revision.txt
[[ $2 =~ ^[0-9]+$ ]]
prior=$base/runs/g434_transport_probe_$2
(cd "$prior";grep -Fxq G434_TRANSPORT_PROBE_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cmp "$prior/current.f90" <(git -C "$repo" show "$rev:patch/lagRamses/qumond_composite_runtime.f90")
cp "$prior/ramses_final3d" .
grep '  ramses_final3d$' "$prior/inputs.sha256" | sha256sum -c -
echo "$prior" > build_source.txt
git -C "$repo" archive "$rev" -- tests/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py,qumond_cosmo_step.nml.in} provenance/tools/{g434_transport_probe,g434_mpi_flux}.py | tar -xf -
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
git -C "$repo" show "$rev:provenance/tools/g434_mpi_flux_build.sh" > relink.sh
source ./relink.sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_QUMOND_NET_FLUX=1
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_EVOLVE_DT=0.02
py=(env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE PYTHONPATH="$out/tests" /home/kjhan/miniconda3/bin/python -sB)
"${py[@]}" provenance/tools/g434_transport_probe.py prepare
echo "MPI 1 and 4, gas-only L3-L5, 32 steps each. No cooling, stars, metals, sinks, dust or RT.
noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero dumps and backups, 0 bytes. free_bytes=$free" > output_policy.txt
sha256sum relink.sh build.log *.f90 build_source.txt job.sbatch revision.txt ramses_final3d tests/* provenance/tools/*.py > inputs.sha256
for name in constant qconstant weak qweak split qsplit;do
    if [[ $name == split ]];then "${py[@]}" provenance/tools/g434_mpi_flux.py prepare;fi
    for n in 1 4;do
        dst=${name}_$n
        if [[ $name != *split ]];then
            mkdir "$dst"
            cp "$name/effective.nml" "$dst/"
            for l in 3 4 5;do mkdir "$dst/ic$l";cp "$name/ic$l"/ic_* "$dst/ic$l/";done
        fi
        sed -i 's/^ nstepmax=1$/ nstepmax=32/' "$dst/effective.nml"
        sha256sum "$dst"/effective.nml "$dst"/ic?/ic_* >> inputs.sha256
        (cd "$dst"
         echo "$PWD/effective.nml" >> "$out/output_policy.txt"
         mond=.false.
         if [[ $name == q* ]];then mond=.true.;fi
         for field in noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 nstepmax=32 "use_mond=$mond" cosmo=.true. hydro=.true. poisson=.true. pic=.false. cooling=.false. rt=.false. sink=.false. use_fftw=.true. abort_on_mg_nonconvergence=.true.;do
            grep -Fxq " $field" effective.nml
         done
         srun --mpi=pmi2 --ntasks="$n" --cpu-bind=cores "$out/ramses_final3d" effective.nml > run.log 2>&1
         grep -Fq 'Run completed' run.log
         grep -Fq RAR_QUMOND_NET_FLUX_V1 run.log
         if grep -Eiq 'failed to converge|FATAL:|ERROR:|MPI_ABORT|NaN/Inf detected' run.log;then exit 1;fi
         test -z "$(find . -maxdepth 1 -type d \( -name 'output_*' -o -name 'backup_*' \) -print -quit)")
    done
done
"${py[@]}" provenance/tools/g434_mpi_flux.py check > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum *_?/run.log *_?/composite_epoch_*_leaf.tsv > fields.sha256
sha256sum summary.json output_policy.txt job.sbatch revision.txt inputs.sha256 fields.sha256 > artifacts.sha256
echo G434_MPI_FLUX_VERIFIED > COMPLETE
