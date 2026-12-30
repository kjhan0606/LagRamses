#!/bin/bash
#SBATCH --job-name=rar-g451-q480-input
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=12G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_q480_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_q480_%j.err
# Read-only audit of the original G451 QUMOND four-step comparison.
set -Eeuo pipefail
umask 077
module purge
unset PYTHONHOME PYTHONPATH LD_LIBRARY_PATH PYTHONOPTIMIZE
export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_q480.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_q480_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
prior=$base/runs/g451_extend_q_1804769
p=$base/analysis/g451_repack_1895711
r=$base/runs/g451_step621_q_1804835
t=$base/runs/g451_scale_q_Gh19waFr
test -s "$t/FAILED" && test ! -e "$t/COMPLETE" || exit 1
grep -Fxq '1895771' "$t/claimed/jobid"
grep -Fxq 'G451_REPACK_VERIFIED_q_64' "$p/COMPLETE"
grep -Fxq 'G451_STEP621_VERIFIED q' "$r/COMPLETE"
test "$r/output_00003/data_00003.h5" -ef "$prior/output_00003/data_00003.h5"
test "$t/output_00003/data_00003.h5" -ef "$p/output_00003/data_00003.h5"
cmp "$r/ramses_final3d" "$t/ramses_final3d"
cat >parents.sha256 <<EOF
3da58eb08a250e2ebcee3bcd515d0ab27b65e74c04a5330e8515cf58fd734e31  $t/comparison.json
eb66a7f8e237c26f319f7e4d9da24fb01b1f64759f5ccacd50f2ed9174d130bc  $t/logs.sha256
4c5233a1f4577ef1205c73cbb84cec0d91973f3eed49045bc9abe5ed0537e2d4  $t/inputs.sha256
26f094c161c2dce174a0b4be1c935902cb618c6b8822f5c9bec1de73c4ef35ef  $t/baseline.json
93090eb0c4c2ddfe8c91f834f8aa1288f8c457948fe9f9f458b603bc30593fac  $t/trial.json
848f56b7b6162af6f8b4101ff01d853da7d11525fd369b451808b7b136882b50  $t/parents.sha256
82f464fcb6426a31b9f88a61463b304ae7231972e16df89b03c631d8c5b9fe7e  $r/rank_0.log
76be5b505120e5fae92a41f80c07f4a9e71d230c68dbd5c787f550fc47c50b4e  $base/logs/g451_scale_1895771.err
EOF
sha256sum "$prior"/{artifacts,checkpoint}.sha256 "$p"/{artifacts,checkpoint}.sha256 "$r"/{artifacts,logs}.sha256 >>parents.sha256
sha256sum --strict --status -c parents.sha256
(cd "$t"; sha256sum --strict --status -c inputs.sha256 logs.sha256 parents.sha256)
(cd "$r"; sha256sum --strict --status -c artifacts.sha256 logs.sha256)
for path in "$p" "$prior";do
    (cd "$path";sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
done
ln -s "$r" reference
ln -s "$t" trial
cp "$t"/{comparison,trial,baseline}.json .
for f in g451_q480 g451_q4_cells g451_repack g451_hilbert g451_scale;do
    show "provenance/tools/$f.py" >"$f.py"
done
show patch/cuRamses/hilbert.f90 >hilbert.f90
for f in check_qumond_cosmo_step check_grafic_zoom_reader;do show "tests/$f.py" >"$f.py";done
sacct -P --units=K -j 1895771,1804835,1896820,1897192,1897270 -o JobID,State,ExitCode,AllocCPUS,NTasks,MaxRSS,ElapsedRaw >accounting.psv
grep -q '^1895771|FAILED|1:0|' accounting.psv
grep -q '^1895771\.0|COMPLETED|0:0|64|64|' accounting.psv
sha256sum *.py hilbert.f90 revision.txt job.sbatch accounting.psv *.json parents.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_q480.py
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 inputs.sha256 *.json accounting.psv >artifacts.sha256
echo G451_Q480_DIAGNOSTIC_VERIFIED >COMPLETE
