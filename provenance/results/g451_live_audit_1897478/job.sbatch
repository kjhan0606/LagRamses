#!/bin/bash
#SBATCH --job-name=rar-g451-live-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:06:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_live_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_live_audit_%j.err
# Read-only check of species counts and field differences. No new evolution.
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_live_audit.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_live_audit_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
show g451_live_header.py >g451_live_header.py
show g451_live_audit.py >g451_live_audit.py
prod=$base/runs/g451_extend_l_1804770
q=$base/runs/g451_live_q_iZZ4c0uH
old=$base/runs/g451_live_l_mQi5dPdu
new=$base/runs/g451_live_l_d1ea5n3Q
cat >parents.sha256 <<EOF
5c2670baf65b6bb1b55685ed5bfd46622b6cc91100ddc68adafaae4f9f4ed632  $prod/checkpoint.sha256
44777116e51761e3422db18aad9db13491d17d29a6e4a3aa4a0acf4d500f5985  $prod/output_00003/header_00003.txt
8694fb923d3931ed2c6f7de90fcb1bc9249f33e10f677ac2d1549977353794fd  $q/artifacts.sha256
5c2148e4a4a4961a7aa8794a822d32454a4ad7d34c4639850791b1c92b58af68  $old/artifacts.sha256
f3c1165ad29056fda382f1612038c3cceacc9e1e8f0cc297db55cd97f4707f76  $new/artifacts.sha256
EOF
sha256sum --strict --status -c parents.sha256
sha256sum revision.txt job.sbatch *.py parents.sha256 >inputs.sha256
(cd "$prod";grep -Fxq 'G451_EXTENDED_VERIFIED l' COMPLETE;sha256sum --strict --status -c checkpoint.sha256)
for d in "$q" "$old" "$new";do
 (cd "$d";test ! -e FAILED;test -s COMPLETE;sha256sum --strict --status -c artifacts.sha256 raw.sha256 logs.sha256)
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB g451_live_audit.py "$prod" "$q" "$old" "$new" >results.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum revision.txt job.sbatch *.py parents.sha256 inputs.sha256 results.json >artifacts.sha256
echo G451_LIVE_AUDITED >COMPLETE
