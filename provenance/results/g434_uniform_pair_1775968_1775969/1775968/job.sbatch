#!/bin/bash
#SBATCH --job-name=rar-g434-uaudit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_uniform_recheck_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_uniform_recheck_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_uniform_recheck.sbatch")
case $2 in
    1775842) gravity=qumond; mond=.true.; oldrev=5dcab1534ed22125d9f97f9c3881a63999925409;;
    1775861) gravity=newton; mond=.false.; oldrev=4484169ba1445a8ce4d66a223993495bfaaa1639;;
    *) exit 2;;
esac
prior=$base/runs/g434_uniform_pair_$2
out=$base/runs/g434_uniform_pair_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$prior" > source_run.txt
(
    cd "$prior"
    test "$(cat revision.txt)" = "$oldrev"
    cmp job.sbatch <(git -C "$repo" show "$oldrev:provenance/tools/g434_uniform_pair.sbatch")
    sha256sum --strict --status -c inputs.sha256
    grep -Fxq " use_mond=$mond" effective.nml
    grep -Fxq ' aout=0.01046,0.01150' effective.nml
    test "$(printf '%s ' output_[0-9]*)" = 'output_00001 output_00002 '
    test -z "$(find . -maxdepth 1 -type d -name 'backup_*' -print -quit)"
    for n in 00001 00002;do
        test -f output_$n/COMPLETE
        test "$(stat -c %s output_$n/data_$n.h5)" -lt 8589934592
    done
    for f in rank_{0..15}.log;do
        test -f "$f"
        if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi
    done
)
ln -s "$prior"/{effective.nml,ic8,ramses_final3d,output_00001,output_00002,rank_0.log,timing.txt,output_policy.txt} .
git -C "$repo" archive "$rev" provenance/tools/{g434_uniform_pair,g434_qumond_parent_target,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar -xf -
sha256sum source_run.txt revision.txt job.sbatch "$prior"/{inputs.sha256,rank_*.log} effective.nml ramses_final3d provenance/tools/*.py tests/*.py > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE PYTHONPATH="$out/tests" /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_uniform_pair.py "$gravity" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json timing.txt rank_0.log output_*/{COMPLETE,data_*.h5,info_*.txt} > artifacts.sha256
echo G434_UNIFORM_PAIR_VERIFIED > COMPLETE
