#!/bin/bash
#SBATCH --job-name=rar-g451-bh-clock
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=1G
#SBATCH --time=00:03:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_bh_clock_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_bh_clock_%j.err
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
show(){ git -C "$repo" show "$rev:provenance/tools/g451_bh_clock.$1"; }
cmp "$0" <(show sbatch)
out="$base/analysis/g451_bh_clock_$SLURM_JOB_ID"
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
for file in g451_bh_sums g451_bh_clock test_g451_bh_clock test_g451_bh_sums; do
    git -C "$repo" show "$rev:provenance/tools/$file.py" >"$file.py"
done
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
echo 'Saved G451 test logs and text metadata only. No snapshots or backups.' >policy.txt
cat >parents.sha256 <<EOF
85e7806c54307d6779c8ab2cd2a5a8fcb749311c5320770a667a31cfa2c51c90  $data/logs.sha256
45fdd34354f1508fb753e06831fd808bc5ddc6a0fd932a7bb45bfe1b7a71af16  $data/inputs.sha256
f0e716ffb37e6f8c21841f1e14afa66201bde40ee7032e720a3d9494bac1db67  $data/l/control/agn_coarse_state_v1.jsonl
f0e716ffb37e6f8c21841f1e14afa66201bde40ee7032e720a3d9494bac1db67  $data/l/expanded/agn_coarse_state_v1.jsonl
8cb0d3ef8559a8935398b5cd4aafd85c0cbde55b1c5c06d6ea79f9cc90db3667  $data/l/cut/sink_log.csv
76d1fe5591a20098e140d8d71698cae41889ffad553a7997df91179de1d05c49  $data/l/cut/output_00002/info_00002.txt
b7c6fe2e982d8366de9308878bd0bbf463aac070ae6141ce41cfd09ecfd1d0f5  $data/l/control/sink_log.csv
d4a0acd172aa20f35754cc38a32560997c5f70fbbdec81c04794a8aee55b5fc0  $data/l/control/output_00003/info_00003.txt
b7c6fe2e982d8366de9308878bd0bbf463aac070ae6141ce41cfd09ecfd1d0f5  $data/l/expanded/sink_log.csv
d4a0acd172aa20f35754cc38a32560997c5f70fbbdec81c04794a8aee55b5fc0  $data/l/expanded/output_00003/info_00003.txt
2e3b10b7ede37b68e8e12ec2f2689bc9bcf7777b660c88866f6c6a4f60c1fe50  $data/q/cut/sink_log.csv
427ef719d4bf62768e98f5539f941d03ac5f692831519b01a86dc8ddcd5aa5bb  $data/q/cut/output_00001/info_00001.txt
cae1a832023bc18de5158be887d4a7d395d65af71268c4ed00bba9aac1974ba7  $data/q/control/sink_log.csv
70caff6c2a22823569bbaef583bab315700770d65357f0db5a3a849e26990f68  $data/q/control/output_00002/info_00002.txt
cae1a832023bc18de5158be887d4a7d395d65af71268c4ed00bba9aac1974ba7  $data/q/expanded/sink_log.csv
70caff6c2a22823569bbaef583bab315700770d65357f0db5a3a849e26990f68  $data/q/expanded/output_00002/info_00002.txt
EOF
verify(){
    sha256sum --strict --status -c parents.sha256
    (cd "$data"; grep -Fxq 1923418 submitted.txt; sha256sum --strict --status -c inputs.sha256 logs.sha256)
}
verify
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -m unittest -v test_g451_bh_clock test_g451_bh_sums >tests.txt 2>&1
"$py" -sB g451_bh_clock.py "$data"
verify
sha256sum revision.txt job.sbatch policy.txt *.py parents.sha256 tests.txt intervals.json >artifacts.sha256
echo G451_BH_CLOCK_VERIFIED >COMPLETE
