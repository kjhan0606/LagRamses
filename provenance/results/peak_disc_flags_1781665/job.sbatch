#!/bin/bash
#SBATCH --job-name=rar-disc-flags
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_flags_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_flags_%j.err
set -euo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
root=/gpfs/kjhan/RAR_QUMOND/analysis/peak_disc_flags_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
cmp job.sbatch <(git -C "$repo" show "$rev:provenance/tools/peak_disc_flags.sbatch")
git -C "$repo" archive "$rev" patch/lagRamses/{amr_parameters.jaehyun.f90,flag_utils.kjhan.f90,amr_index.h} tests/test_rar_disc.f90 | tar xf -
src=patch/lagRamses
sha256sum "$src"/* tests/* > inputs.sha256
sed -n '/^subroutine sub_userflag_fine(/,/^end subroutine sub_userflag_fine/p' "$src/flag_utils.kjhan.f90" > flag.f90
gfortran --version > compiler.txt
for nv in 18 19;do
    gfortran -I"$src" -cpp -DNDIM=3 -DNPRE=8 -DNVAR=$nv -DNENER=0 -DPHASE0_STELLAR_ENRICHMENT -O2 -ffree-line-length-none -fcheck=all -ffpe-trap=invalid,zero,overflow "$src/amr_parameters.jaehyun.f90" tests/test_rar_disc.f90 flag.f90 -o test$nv
    ./test$nv > disc$nv.log
    grep -q 'PASS disc flags' disc$nv.log
done
cmp disc18.log disc19.log
sha256sum revision.txt job.sbatch compiler.txt inputs.sha256 disc*.log > artifacts.sha256
echo PASS > COMPLETE
