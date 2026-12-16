#!/bin/bash
#SBATCH --job-name=rar-fdm-frame-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_frame_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_frame_audit_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?Pass the full audit revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_density_frame_reaudit.sbatch")
sync=$base/runs/fdm_grafic_phase_1764758
count=$base/runs/fdm_grafic_phase_1764826
(
    cd "$sync"
    grep -Fxq FDM_DIRECT_SYNCHRONOUS_TWO_INTERVAL_REPLAY_VERIFIED COMPLETE
    sha256sum --strict --status -c inputs.sha256 results.sha256
)
(
    cd "$count"
    grep -Fq 'Run completed' run.log
    grep -Fxq d0928143a227972a943e986dbee82523416db859 analysis_revision.txt
    sha256sum --strict --status -c inputs.sha256 executable.sha256
)
for item in transfer.sha256 transfer_path.txt executable.sha256 effective.nml ic/ic_vel{b,c}{x,y,z}; do
    cmp "$count/$item" "$sync/$item"
done
root=$base/analysis/fdm_density_frame_reaudit_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
cat > run_input.sha256 <<SHA
fe5ce41abd606098b6850f2a6fdffb6f073e44e57adfc0a01655cec458c35b43  $count/run.log
3c501cc979aca680295bf2258cef2e2957803bd2b02de54b1164cb47fd6fc2ca  $count/summary.json
63725fcd80becba8c51245cac1d5c741fb682a7866f1040aa2bf249ede6ae3b9  $count/output_00001/data_00001.h5
4feb613952f10da3d0cfdf5c0c0752c05373beb348631c5b2e596fa46c118559  $count/output_00002/data_00002.h5
23c3109ca3b6c890b9592c1030a351d02427ad857ee202e18054efb7f02b6265  $count/output_00003/data_00003.h5
SHA
sha256sum --strict --status -c run_input.sha256
git -C "$repo" archive "$rev" tests/{check_fdm_refresh,check_fdm_first_force,check_fdm_wave_step,check_fdm_clock,check_fdm_grafic_phase,check_grafic_zoom_reader}.py \
    provenance/tools/{analyze_qumond_spherical_reference,fdm_phase_velocity_response}.py | tar -xf -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH="$PWD/provenance/tools"
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB \
    tests/check_fdm_refresh.py "$count" --signed --sync-run "$sync" > paired.json
sha256sum --strict --status -c run_input.sha256
sha256sum job.sbatch revision.txt run_input.sha256 "$sync/results.sha256" \
    "$count/inputs.sha256" tests/*.py provenance/tools/*.py paired.json > artifacts.sha256
printf '%s\n' FDM_DIRECT_COUNT_TWO_INTERVAL_REPLAY_VERIFIED > COMPLETE
