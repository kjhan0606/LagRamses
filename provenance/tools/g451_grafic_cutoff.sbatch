#!/bin/bash
#SBATCH --job-name=rar-g451-l12-input-view
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_grafic_cutoff_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_grafic_cutoff_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_grafic_cutoff.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
case "$mode" in
    archive)
        [[ $# == 2 ]]
        l=lcdm_peak_l13_ic_1772684
        q=qumond_peak_l13_ic_1768731
        left=$base/initial_conditions/$l
        right=$base/initial_conditions/$q
        for name in "$l" "$q"; do
            (cd "$base/initial_conditions/$name"
             cmp artifacts.sha256 <(show "results/$name/artifacts.sha256")
             grep -E '  zoom/ics/level_01[23]/ic_(refmap|deltab|velb[xyz])$' artifacts.sha256 |
                 sha256sum --strict --status -c -)
        done
        grep -Fxq LCDM_PEAK_L13_PHASE_AND_MASK_VERIFIED "$left/COMPLETE"
        grep -Fxq QUMOND_PEAK_L13_IC_MEASURED "$right/COMPLETE"
        lfields=$left/zoom/ics
        qfields=$right/zoom/ics
        parents=("$left/artifacts.sha256" "$right/artifacts.sha256")
        ;;
    g451)
        [[ $# == 4 && $3 =~ ^[1-9][0-9]*$ && $4 =~ ^[a-f0-9]{40}$ ]]
        ic=$base/initial_conditions/g451_l13_ic_pair_$3
        (cd "$ic"; grep -Fxq G451_L13_IC_PAIR_VERIFIED COMPLETE
         grep -Fxq "$4" revision.txt
         sha256sum --strict --status -c artifacts.sha256
         grep -E '  [lq]/ics/level_01[23]/ic_(refmap|deltab|velb[xyz])$' fields.sha256 |
             sha256sum --strict --status -c -)
        lfields=$ic/l/ics
        qfields=$ic/q/ics
        parents=("$ic/artifacts.sha256" "$ic/fields.sha256")
        ;;
    *) exit 2 ;;
esac
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 4*1024**3 ))
out=$base/analysis/g451_grafic_cutoff_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$mode" >mode.txt
printf '%s\n' "Initial-condition audit. The views use source fields through L12 and a sparse zero mask at L12. Zero snapshots, backups or time evolution. Free bytes $free." >policy.txt
sha256sum "${parents[@]}" >parents.sha256
for name in g451_grafic_cutoff lcdm_g434_music_replay; do
    show "tools/$name.py" >"$name.py"
done
module purge
unset PYTHONOPTIMIZE PYTHONHOME PYTHONPATH LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB g451_grafic_cutoff.py "$lfields" "$qfields" >comparison.json
if [[ $mode == archive ]]; then
    # The published-field trial has completed. The G451 views are durable inputs.
    for model in l q; do
        mask="$model/ic12/ic_refmap"
        test -f "$mask" && test ! -L "$mask"
        sha256sum "$mask" >>trial_masks.sha256
        rm -- "$mask"
    done
    extra=(trial_masks.sha256)
else
    sha256sum {l,q}/ic12/ic_refmap >view_masks.sha256
    extra=(view_masks.sha256)
fi
sha256sum --strict --status -c parents.sha256
sha256sum *.py job.sbatch revision.txt mode.txt parents.sha256 policy.txt \
    comparison.json {l,q}/init_params.nml "${extra[@]}" >artifacts.sha256
echo "GRAFIC_L12_CUTOFF_VERIFIED $mode" >COMPLETE
