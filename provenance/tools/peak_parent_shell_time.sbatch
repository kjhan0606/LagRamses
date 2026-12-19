#!/bin/bash
#SBATCH --job-name=rar-shell-dt
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_shell_time_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_shell_time_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_shell_time.sbatch")
out=$base/analysis/peak_parent_shell_time_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/runs/peak_parent_qepoch_minmod_1774530" qcoarse
ln -s "$base/runs/peak_parent_qepoch_minmod_fine_1776009" qfine
ln -s "$base/runs/peak_parent_lepoch_1780511" lcoarse
ln -s "$base/analysis/peak_quarter_recover_1781200" lfine
echo '47dbd691bfb08b7baee28ea22903a4cfd26b88c253b31979baf353d47ff7b938  qcoarse/artifacts.sha256
3badf90d4727025b5d585b4cab134911d24079c1e8e4234c77718be8f8ddc86f  qfine/artifacts.sha256
e4ff5d7e64239e29e91c75d591ab8a5b130616bffa24d79a7d0c8d2c444a8e80  lcoarse/artifacts.sha256
5d31eed51343a9272ce27738eb36850efb30bc3c1d15b4a81efaa63fdfd8a73d  lfine/artifacts.sha256' | sha256sum --strict --status -c -
for b in q l;do
    for level in coarse fine;do
        (cd "$b$level"; grep -Eq '_VERIFIED$' COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    done
    (cd "$b"coarse; sha256sum ic8/ic_*) > "$b.init"
    (cd "$b"fine; sha256sum --strict --status -c "$out/$b.init")
done
for name in peak_parent_shell_time peak_parent_shells peak_reference_aperture_evolution g434_matched_density lcdm_g434_mode_pairs rar_zoom_source \
    analyze_qumond_spherical_reference lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
for item in peak_reference_zoom_1781057/pilot.tsv peak_zoom_sites_1774962/catalog.tsv peak_parent_shells_1790311/pilots.csv;do
    git -C "$repo" show "$rev:provenance/results/$item" > "${item##*/}"
done
readlink -f {q,l}{coarse,fine} > parents.txt
sha256sum revision.txt job.sbatch *.tsv *.init pilots.csv *.py parents.txt {q,l}{coarse,fine}/{inputs.sha256,artifacts.sha256,summary.json} > inputs.sha256
export MPLCONFIGDIR=$PWD/mpl
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_parent_shell_time.py
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 parents.txt time_steps.csv random.csv pilots.csv profiles.pdf profiles.png > artifacts.sha256
echo PILOT_SHELL_TIME_VERIFIED > COMPLETE
