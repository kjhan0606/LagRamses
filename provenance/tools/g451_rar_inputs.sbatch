#!/bin/bash
#SBATCH --job-name=rar-g451-rar-inputs
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --time=00:15:00
#SBATCH --nice=100
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_rar_inputs_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_rar_inputs_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
[[ $# == 1 && $1 =~ ^[0-9a-f]{40}$ && $SLURM_JOB_ID =~ ^[1-9][0-9]*$ ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 && $SLURM_MEM_PER_NODE == 3072 ]]
rev=$1
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_rar_inputs.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_rar_inputs_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Two concurrent readers, one existing checkpoint and the local SPARC catalogue. Zero dumps or backups.' >policy.txt
for tool in g451_sparc g451_purity_replay; do
    show "$tool.sbatch" >"$tool.sbatch"
done
bash "$out/g451_purity_replay.sbatch" "$rev" paired >cdm.log 2>&1 &
cdm_pid=$!
bash "$out/g451_sparc.sbatch" "$rev" paired >sparc.log 2>&1 &
sparc_pid=$!
a=0
b=0
wait "$cdm_pid" || a=$?
wait "$sparc_pid" || b=$?
printf 'cdm %d\nsparc %d\n' "$a" "$b" >workers.txt
(( a == 0 && b == 0 ))
check_worker(){
    local d=$base/analysis/g451_${1}_$SLURM_JOB_ID
    (
        cd "$d"
        test ! -e FAILED
        grep -Fxq "$2" COMPLETE
        cmp revision.txt "$out/revision.txt"
        sha256sum --strict --status -c inputs.sha256 artifacts.sha256
    )
    sha256sum "$d/COMPLETE" "$d/artifacts.sha256" >>workers.sha256
}
check_worker sparc G451_SPARC_REFERENCE_VERIFIED
check_worker purity_replay G451_CDM_APERTURE_REPLAY_VERIFIED
sha256sum *.sbatch policy.txt revision.txt workers.txt workers.sha256 *.log >artifacts.sha256
echo G451_RAR_INPUTS_VERIFIED >COMPLETE
