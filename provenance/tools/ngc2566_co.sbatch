#!/bin/bash
#SBATCH --job-name=rar-ngc2566-co
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc2566_co_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc2566_co_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
raw=/home/kjhan/BackUP/rar/data/ngc2566_co21_20261221
src=provenance/tools
res=provenance/results
out=/gpfs/kjhan/RAR_QUMOND/analysis/ngc2566_co_${SLURM_JOB_ID:?}
rev=${1:?Supply the source revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:$src/ngc2566_co.sbatch")
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" "$src"/{vla_angst_metadata,ngc2566_co}.py \
  "$res"/phangs_v4_annuli/sources.csv "$res"/phangs_rings_1800866/matches.csv | tar -xf -
args=()
outputs=(co_rings.csv)
case ${2:-original} in
    original) ;;
    nominal)
        matches=$res/phangs_rings_1802256/matches.csv
        git -C "$repo" archive "$rev" "$matches" "$res/ngc2566_co_1800951/co_rings.csv" "$res/ngc2566_mass_1800941/psf.csv" | tar -xf -
        args=("$matches")
        outputs+=(quartets.csv) ;;
    *) exit 2 ;;
esac
cat > inputs.sha256 <<EOF
272e61d6887612d5542ba5a235f80d57331cb975dbd5ab8728e095c331aaa2c0  $raw/ngc2566_12m+7m+tp_co21_broad_emom0.fits
1647af44dd3ce2171c2fe8e888ed1b789bacbde584c79f395d676220fbc68265  $raw/ngc2566_12m+7m+tp_co21_broad_mom0.fits
11a5ba48e4bca67e1b0658a76258e997a758c57bea7c61ddcbcfc06a8d7af5b3  $raw/ngc2566_12m+7m+tp_co21_strict_emom0.fits
481ed5a422c9cfb210b5d71000b81f908cabca15461128acd5b3a56a189f36f1  $raw/ngc2566_12m+7m+tp_co21_strict_mom0.fits
EOF
sha256sum "$src"/*.py "$res"/*/*.csv >> inputs.sha256
sha256sum -c --status inputs.sha256
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun /home/kjhan/miniconda3/bin/python -EsB "$src/ngc2566_co.py" "$raw" "$res" . "${args[@]}"
sha256sum -c --status inputs.sha256
sha256sum "${outputs[@]}" inputs.sha256 revision.txt job.sbatch > artifacts.sha256
echo COMPLETE > COMPLETE
