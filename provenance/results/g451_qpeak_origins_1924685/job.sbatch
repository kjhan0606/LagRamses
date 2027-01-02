#!/bin/bash
#SBATCH --job-name=rar-g451-qpeak-origins
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_qpeak_origins_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_qpeak_origins_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
[[ $# == 1 && $1 =~ ^[0-9a-f]{40}$ && $SLURM_JOB_ID =~ ^[1-9][0-9]*$ && $SLURM_CPUS_PER_TASK == 2 ]]
rev=$1
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_qpeak_origins.sbatch)
out=$base/analysis/g451_qpeak_origins_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
free=$(df --output=avail -B1 .|tail -1)
(( free > 67108864 ))
printf 'Six existing QUMOND snapshots, initial velocities and mask. Read only. No snapshots or backups. Budget 64 MiB. Free bytes %s.\n' "$free" >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_qpeak_origins test_g451_qpeak_origins g451_expansion ramses_snapshot_units \
         lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density zoom_paired_ages;do
    show "tools/$f.py" >"$f.py"
done
show results/g451_expansion_1884603/seed_fields.sha256 |grep '  q/ics/level_008/' >seed.sha256
show results/g451_expansion_1884603/expansion.json >expansion.json
show results/g451_trace_ic_models_1802002/report.json >seed.json
show results/g451_pair_update_1923299/measurements.json >measurements.json
show results/qumond_peak_l13_ic_1768731/registration.json >registration.json
show results/qumond_peak_l13_ic_1768731/target_selection.json >target_selection.json
peak=$base/initial_conditions/qumond_peak_l13_ic_1768731
seed=$base/initial_conditions/g451_seed_pair_1801685
echo "$peak" >peak_root.txt
grep -Fxq 'G451_SHARED_NOISE_Z99_PAIR_VERIFIED' "$seed/COMPLETE"
grep -Fxq 'QUMOND_PEAK_L13_IC_MEASURED' "$peak/COMPLETE"
grep -Fq "\"seed\": \"$seed\"" seed.json
cmp "$peak/registration.json" registration.json
cmp "$peak/target_selection.json" target_selection.json
[[ $(wc -l <seed.sha256) == 4 ]]
sed "s|  q/|  $seed/q/|" seed.sha256 >sources.sha256
echo "acd4ae75fc9f255f88bff337871eba3de37dad41ccb5464cbd66a08e16dc0eaf  $peak/zoom/ics/level_013/ic_refmap
a1a724d3f25da5b8ccc8f2e74ef6c67a447b3aa4e7ea66278cf14bc91c2d312e  $peak/zoom/ics/level_013/ic_deltab" >>sources.sha256
echo '641009a37d3e2bbc9db00d9771fcf4507cb56884076f22d0b41cf24b097cb345  measurements.json
f0066464c8f97129c47e208ea493d4f29957f7701e8ced2e82292ef795f4590c  expansion.json
5dedfadb0ef0e3df2517849ce96055260d8daa2a63274b59185224c98372fffd  seed.json
0c6e6a617666f474d910930d54410e8732df5563c8456fdb8cca159e28a00311  registration.json
99da494ec7ab34d29043c0593183f25d73a1e4276c9a393599d0b6856c7c77c1  target_selection.json' |sha256sum --strict --status -c -
i=0
while read -r stage marker digest;do
    i=$((i+1))
    printf -v num '%05d' "$i"
    path=$base/runs/g451_$stage
    data=output_$num/data_$num.h5
    [[ ! -e $path/FAILED && -f $path/$data && ! -L $path/$data ]]
    grep -Fxq "G451_${marker}_VERIFIED q" "$path/COMPLETE"
    (cd "$path"
     echo "$digest  artifacts.sha256" |sha256sum --strict --status -c -
     sha256sum --strict --status -c artifacts.sha256
     for file in summary.json checkpoint.sha256;do grep -Fxq "$(sha256sum "$file")" artifacts.sha256;done
     grep -Fq "  $data" checkpoint.sha256
     grep -Fq "  output_$num/info_$num.txt" checkpoint.sha256)
    echo "$path/$data" >>snapshots.txt
    sed "s|  output_|  $path/output_|" "$path/checkpoint.sha256" >>checkpoints.sha256
    sha256sum "$path"/{COMPLETE,summary.json,artifacts.sha256,checkpoint.sha256} >>sources.sha256
done <<'INPUTS'
epoch_q_1801899 EPOCH 025e46c14f57ef7cffc91ac5407460530f6c200c45bf7bb0e80c26a996eb0c3f
resume_q_1802555 RESUMED 8f1b1068ea55bf5aae1fa3520f2f2c941a8a1b5962a3e8e14c71a199e2dafd76
extend_q_1804769 EXTENDED e9a43e9f929825374156f75a435a5a870b18f934f8e197f7ffdeeb136e067433
step621_q_1804835 STEP621 ea914b4762f0295add8e8c88a9e7b2e03dee0f48ef583069e0fab9590863f4b6
z39_q_1910324 Z39 b88952ec6c89263dd3ee22a1ccdd1c5172dc2f28dcd7a03b87e70f15bdd7c9c3
z29_q_1913546 Z29 17026dd003bf7cd4bd6b3c25ed59be25dc36c10de4e99ced83ca7cb63382e9e2
INPUTS
snapshot_identity(){ cut -c67- checkpoints.sha256 |xargs stat -c '%d %i %s %y %n'; }
snapshot_identity >before.txt
sha256sum --strict --status -c sources.sha256 checkpoints.sha256
sha256sum job.sbatch *.py *.txt *.json seed.sha256 sources.sha256 checkpoints.sha256 >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -m unittest -v test_g451_qpeak_origins >tests.txt 2>&1
"$py" -sB g451_qpeak_origins.py >progress.txt
sha256sum --strict --status -c inputs.sha256 sources.sha256
snapshot_identity |cmp - before.txt
sha256sum job.sbatch revision.txt policy.txt snapshots.txt inputs.sha256 sources.sha256 checkpoints.sha256 \
    tests.txt progress.txt origins.json >artifacts.sha256
sha256sum --strict --status -c artifacts.sha256
echo G451_QPEAK_ORIGINS_VERIFIED >COMPLETE
