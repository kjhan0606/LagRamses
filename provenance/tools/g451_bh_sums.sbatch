#!/bin/bash
#SBATCH --job-name=rar-g451-bh-sums
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:03:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_bh_sums_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_bh_sums_%j.err
set -euo pipefail
umask 077
module purge
module load gnu14
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
data=/gpfs/kjhan/RAR_QUMOND/runs/g451_original_capacity_YA3Wt3iQ
rev=$1
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ && $SLURM_JOB_ID =~ ^[0-9]+$ ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/tools/g451_bh_sums.$1"; }
cmp "$0" <(show sbatch)
out="$base/analysis/g451_bh_sums_$SLURM_JOB_ID"
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
show py >g451_bh_sums.py
cat >parents.sha256 <<EOF
85e7806c54307d6779c8ab2cd2a5a8fcb749311c5320770a667a31cfa2c51c90  $data/logs.sha256
45fdd34354f1508fb753e06831fd808bc5ddc6a0fd932a7bb45bfe1b7a71af16  $data/inputs.sha256
f0e716ffb37e6f8c21841f1e14afa66201bde40ee7032e720a3d9494bac1db67  $data/l/control/agn_coarse_state_v1.jsonl
f0e716ffb37e6f8c21841f1e14afa66201bde40ee7032e720a3d9494bac1db67  $data/l/expanded/agn_coarse_state_v1.jsonl
EOF
verify(){
    sha256sum --strict --status -c parents.sha256
    (cd "$data"; grep -Fxq 1923418 submitted.txt; sha256sum --strict --status -c inputs.sha256 logs.sha256)
}
verify
/home/kjhan/miniconda3/bin/python -IsB g451_bh_sums.py "$data" >report.json
verify
sha256sum revision.txt job.sbatch g451_bh_sums.py parents.sha256 report.json >artifacts.sha256
echo G451_BH_SUMS_MEASURED >COMPLETE
