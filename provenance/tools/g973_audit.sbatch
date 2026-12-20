#!/bin/bash
#SBATCH --job-name=rar-g973-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g973_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g973_audit_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ic=$base/initial_conditions
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ && ( $mode == control || $mode == pair ) ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g973_audit.sbatch)
d=$base/analysis/g973_audit_${SLURM_JOB_ID:?}
mkdir "$d"
cd "$d"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "G973 $mode read-only mode and field statistics. No evolution or snapshots. Budget 1 GiB." >policy.txt
echo "$rev" >revision.txt
cp "$0" job.sbatch
for name in g973_audit lcdm_g434_mode_pairs lcdm_g434_trace_density qumond_parent_spectra lcdm_g434_music_replay;do
    show "tools/$name.py" >"$name.py"
done
show results/g973_ic_1757119/points.txt >points.txt
ln -s "$ic/g973_tf9_1794390" old
cmp old/artifacts.sha256 <(show results/g973_tf9_1794390/artifacts.sha256)
(cd old; sha256sum --strict --status -c artifacts.sha256 metadata.sha256 inputs.sha256 fields.sha256)
sha256sum *.py job.sbatch revision.txt policy.txt points.txt old/artifacts.sha256 >inputs.sha256
if [[ $mode == pair ]];then
    [[ $3 =~ ^[0-9]+$ && $4 =~ ^[0-9]+$ ]]
    ln -s "$ic/g973_pair_q_$3" q
    ln -s "$ic/g973_pair_l_$4" l
    for key in q l;do
        grep -Fxq G973_PAIRED_IC_GENERATED_ONLY "$key/COMPLETE"
        cmp "$key/job.sbatch" <(show tools/g973_pair.sbatch)
        cmp "$key/g973_pair.py" <(show tools/g973_pair.py)
        cmp "$key/noise.sha256" <(sed -n 's|  g973/wnoise_|  work/wnoise_|p' old/fields.sha256)
        cmp "$key/reference.conf" <(show "results/peak_reference_ic_1781020/$key/work/music.conf")
        (cd "$key";sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256 noise.sha256 fields.sha256)
        sha256sum "$(readlink "$key")/artifacts.sha256" >>inputs.sha256
    done
fi
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 -IsB g973_audit.py "$mode"
sha256sum --strict --status -c inputs.sha256
sha256sum *.py *.json job.sbatch revision.txt policy.txt points.txt inputs.sha256 >artifacts.sha256
echo "G973_DIAGNOSTICS_$mode" >COMPLETE
