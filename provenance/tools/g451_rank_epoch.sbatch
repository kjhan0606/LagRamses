#!/bin/bash
#SBATCH --job-name=rar-g451-rank-stage
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_rank_epoch_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_rank_epoch_%j.err
# Check both boundaries with example data and the real G451 stellar source tables.
set -Eeuo pipefail
umask 077
module purge
module load gnu14
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_rank_epoch.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
out=$base/analysis/g451_rank_epoch_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
l=$base/builds/g451_live_reader_l_1897471
q=$base/builds/g451_qdirect_reader_1897171
cat >parents.sha256 <<EOF
96f60dc908550f0553208198c626593bcdf40530f198172392d57c1611f16219  $l/artifacts.sha256
e6f09d99c805e903500d65cdf4cadf00401321b6b7e5531704f45fd254e19f8d  $q/artifacts.sha256
EOF
sha256sum --strict --status -c parents.sha256
for b in "$l" "$q";do
    (cd "$b"; test -s COMPLETE; test ! -e FAILED
     sha256sum --strict --status -c artifacts.sha256 binary.sha256 inputs.sha256)
done
origin=$base/analysis/g451_writer_1899194
(cd "$origin"; grep -Fxq G451_WRITER_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256)
cmp "$origin/comparison.json" <(show provenance/results/g451_writer_1899194/comparison.json)
cp "$origin/comparison.json" writers.json
sha256sum "$origin"/{artifacts.sha256,comparison.json} >>parents.sha256
for f in zoom_resume.py g451_rank_epoch.py test_g451_rank_epoch.py g451_resume.sbatch \
         g451_population.py peak_qpp_p3_epoch.py g451_same.py g451_same.sbatch \
         g451_budget.py g451_resources.py zoom_checkpoint_outlook.py \
         g451_writer.py g451_birth_conditions.py g451_pair_update.sbatch ramses_snapshot_units.py \
         zoom_hydro_runtime.sh g451_live_header.py;do
    show "provenance/tools/$f" >"$f"
done
for f in check_qumond_cosmo_step.py check_grafic_zoom_reader.py;do show "tests/$f" >"$f";done
for m in l q;do show "provenance/results/g451_z39_1804886/$m"_control.nml >"$m"_control.nml;done
for script in *.sbatch;do bash -n "$script";done
sha256sum *.sbatch revision.txt parents.sha256 writers.json *.py *_control.nml zoom_hydro_runtime.sh >inputs.sha256
unset PYTHONPATH PYTHONHOME LD_LIBRARY_PATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB test_g451_rank_epoch.py
shopt -s nullglob dotglob
folders=(*/)
(( ${#folders[@]} == 0 ))
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum *.sbatch revision.txt parents.sha256 inputs.sha256 staging.json *_direct.nml q_split.nml *_early.nml *_follow.nml *_same*.nml >artifacts.sha256
echo G451_RANK_STAGING_VERIFIED >COMPLETE
