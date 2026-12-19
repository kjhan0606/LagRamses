#!/bin/bash
#SBATCH --job-name=rar-fr02-projection
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_fr02_projection_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_fr02_projection_%j.err
set -Eeuo pipefail
module purge
umask 077
base=/gpfs/kjhan/RAR_QUMOND/analysis
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_fr02_projection.sbatch")
out=$base/peak_fr02_projection_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in peak_fr02_projection peak_fr02_cross_read peak_fr02_amr;do
    git -C "$repo" show "$rev:provenance/tools/$f.py" >"$f.py"
done
git -C "$repo" show "$rev:provenance/results/peak_disc_error_1781493/summary.json" >errors.json
case "$2" in
    coarse) pairs="1789408:1791064:0.5 1789409:1791065:0.7";;
    full) pairs="1789408:1791064:0.5 1789409:1791065:0.7 1789416:1791062:0.5 1789417:1791063:0.7";;
    *) exit 2 ;;
esac
bank=provenance/results/peak_fr02_amr_1789450/peak_fr02_summary_1789450
count=0
for pair in $pairs;do
    IFS=: read -r i j ml <<< "$pair"
    a=$base/peak_fr02_amr_$i
    b=$base/peak_fr02_cross_$j
    (cd "$a";grep -Fxq FR02_AMR_MEASURED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    (cd "$b";grep -Fxq FR02_CROSS_SOLVED COMPLETE;grep -Fxq 1e917dc4e75b5dc26f9e1d2d06ca256add17f607 revision.txt
      sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    grep -Fq "ML=$ml " "$b/policy.txt"
    for f in surface.bin source.txt source_contract.json uniform.json uniform.csv units.json runtime200.f90 curves.py;do
        cmp "$a/$f" "$b/$f"
    done
    cmp "$a/curves.py" peak_fr02_amr.py
    case "$i" in 1789408|1789409) levels="9 10";; *) levels=11;; esac
    for lev in $levels;do
        cmp "$a/artifacts.sha256" <(git -C "$repo" show "$rev:$bank/$ml/L$lev/artifacts.sha256")
        ln -s "$a/L$lev" "wide_${ml}_$lev"
        ln -s "$b/L${lev}cross" "cross_${ml}_$lev"
        for d in "wide_${ml}_$lev" "cross_${ml}_$lev";do
            (cd "$d";sha256sum --strict --status -c plane.sha256)
        done
        count=$((count+1))
    done
done
echo "$count" >count.txt
cp "$a"/{source_contract.json,units.json,uniform.json} .
readlink -f wide_* cross_* >parents.txt
sha256sum *.py *.json *.txt job.sbatch wide_*/measurement.json {wide,cross}_*/{solve.log,plane.sha256} >inputs.sha256
case "$2" in
    coarse) reference=1791078;;
    full) reference=1791085;;
esac
prior=$base/peak_fr02_cross_read_$reference
(cd "$prior";grep -Fxq a548d4e0538abd079e37917fe5e5099ea09e56b1 revision.txt;grep -Fxq "FR02_CROSS_READ_VERIFIED $2" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cmp parents.txt "$prior/parents.txt"
cp "$prior/angles.npz" .
sha256sum angles.npz "$prior/artifacts.sha256" >>inputs.sha256
export MPLCONFIGDIR=$PWD/mpl
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_fr02_projection.py
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch count.txt parents.txt inputs.sha256 projection.npz projection.csv crossing.pdf crossing.png >artifacts.sha256
echo "FR02_PROJECTION_VERIFIED $2" >COMPLETE
