#!/bin/bash
#SBATCH --job-name=rar-g973-weight
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g973_weight_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g973_weight_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ic=$base/initial_conditions
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ && $2 =~ ^[0-9]+$ && $3 =~ ^[0-9]+$ && $4 =~ ^[0-9]+$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g973_weight.sbatch)
d=$base/analysis/g973_weight_${SLURM_JOB_ID:?}
mkdir "$d"
cd "$d"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "G973 absolute flow errors. Read only. No snapshots. Budget 1 GiB." >policy.txt
echo "$rev" >revision.txt
cp "$0" job.sbatch
for name in g973_weight g973_audit lcdm_g434_trace_density lcdm_g434_mode_pairs qumond_parent_spectra lcdm_g434_music_replay;do show "tools/$name.py" >"$name.py";done
show results/g973_ic_1757119/points.txt >points.txt
audit=$base/analysis/g973_audit_$2
grep -Fxq G973_DIAGNOSTICS_pair "$audit/COMPLETE"
(cd "$audit";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cmp points.txt "$audit/points.txt"
ln -s "$audit" audit
cmp g973_audit.py audit/g973_audit.py
ln -s "$ic/g973_pair_q_$3" q
ln -s "$ic/g973_pair_l_$4" l
sha256sum *.py points.txt policy.txt job.sbatch revision.txt "$audit/artifacts.sha256" >inputs.sha256
for key in q l; do
    target=$(readlink "$key")
    test "$target" = "$(readlink "$audit/$key")"
    grep -Fq "  $target/artifacts.sha256" "$audit/inputs.sha256"
    (cd "$target"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256 noise.sha256
        grep -E '  ics/level_008/ic_(deltab|velb[xyz])$' fields.sha256 >"$d/$key.sha256"
        test "$(wc -l < "$d/$key.sha256")" = 4
        sha256sum --strict --status -c "$d/$key.sha256")
    sha256sum "$target/artifacts.sha256" "$key.sha256" >>inputs.sha256
done
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 -IsB g973_weight.py
sha256sum --strict --status -c inputs.sha256
sha256sum *.py *.json job.sbatch revision.txt policy.txt points.txt inputs.sha256 q.sha256 l.sha256 >artifacts.sha256
echo G973_FLOW_WEIGHT >COMPLETE
