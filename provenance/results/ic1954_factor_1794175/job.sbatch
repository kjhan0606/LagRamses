#!/bin/bash
#SBATCH --job-name=rar-ic1954-factor
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_factor_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_factor_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ic1954_factor.sbatch)
parent=$base/ic1954_planes_1793898
(cd "$parent"
 grep -Fxq IC1954_MIDPLANES_VERIFIED COMPLETE
 grep -Fxq cfe87cdbff083424af886093aba1f14ede635e56 revision.txt
 sha256sum --strict --status -c artifacts.sha256 planes.sha256 inputs.sha256)
out=$base/ic1954_factor_$SLURM_JOB_ID
mkdir "$out";cd "$out"
export MPLCONFIGDIR="$out/mpl"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail . | tail -1)" -gt 1073741824
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Intensity and static midplanes only. No measured velocity, new dump or backup." >policy.txt
for code in ic1954_beam disc_linear_response ic1954_joint ic1954_sky ic1954_mock ic1954_class ic1954_factor;do
    show "tools/$code.py" > "$code.py"
done
show results/mhongoose_dr3_photometry_1765694/light.json >light.json
show results/ic1954_sky_1793983/sky.json >sky.json
/home/kjhan/miniconda3/bin/python -sB -c 'from ic1954_class import tests,plan;from ic1954_factor import SEED,CASES;import json;tests();print(json.dumps(dict(plan(),seed=SEED,scenarios=CASES,noise="matched across scenarios at fixed flat null scale"),indent=2))' >plan.json
args=("$parent/predictions")
test "$2" == cross
echo "$2" >mode.txt
case "$2" in
    base) ;;
    cross)
        cross=$base/ic1954_cross_1793963
        (cd "$cross"
         grep -Fxq IC1954_CROSS_PLANES_VERIFIED COMPLETE
         grep -Fxq e3560b3625c9000e6f01ba2697d42116ca46f3de revision.txt
         sha256sum --strict --status -c artifacts.sha256 planes.sha256 inputs.sha256)
        cp "$cross/cross.json" .
        args+=("$cross/predictions")
        sha256sum "$cross"/{artifacts,planes}.sha256 >inputs.sha256 ;;
    *) exit 2 ;;
esac
sha256sum job.sbatch revision.txt mode.txt policy.txt *.py *.json "$parent"/{artifacts,planes}.sha256 >>inputs.sha256
/home/kjhan/miniconda3/bin/python -sB ic1954_factor.py "${args[@]}" >report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt mode.txt policy.txt inputs.sha256 report.txt plan.json factor.json classification.pdf preview.png >artifacts.sha256
echo IC1954_FACTOR_MEASURED > COMPLETE
