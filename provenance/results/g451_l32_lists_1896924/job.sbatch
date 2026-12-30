#!/bin/bash
#SBATCH --job-name=rar-g451-l32-lists
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l32_lists_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l32_lists_%j.err
# Log analysis only. Read just the HDF5 header to check the restart epoch.
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_MEM_PER_CPU == 2048 ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_l32_lists.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_l32_lists_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
d=$base/runs/g451_scale_l_Z6yTUWH0
old=$base/runs/g451_step621_l_1804836
src=$base/builds/peak_morton_1791971/source/patch
ln -s "$d" trial
ln -s "$base/runs/g451_extend_l_1804770/rank_0.log" prior.log
grep -Fxq 1896315 trial/claimed/jobid
test ! -e trial/COMPLETE
test -f trial/FAILED
cat >parents.sha256 <<EOF
5d72e777a427d51baa5b49649baa48812dae8b609712856617582c47071cde64  $d/logs.sha256
59df082f50353175cfb83501574e2fe9e0376797206542e181984f5d78c0b186  $d/inputs.sha256
26e6e20a953f7ab08eeb7519179d57aabe1f491c2df13cd7705c8f066946cded  $d/comparison.json
ac8d8d8e1d86d81ec851b58d35f479f1e8031d4dca34453a4aa323b3d8d1a1b2  $base/runs/g451_extend_l_1804770/rank_0.log
6b897e0d5750e95c297679b11413de00dc92a67387875d2c94199b03e2483aa3  $src/cuRamses/diag_eint.f90
053452f3b3f8edfe2ba3cc287dee1bfa7de9735a11996a0361b889725f59907a  $src/lagRamses/sink_particle.kjhan.f90
EOF
sha256sum --strict --status -c parents.sha256
(cd trial;sha256sum --strict --status -c logs.sha256 inputs.sha256 parents.sha256)
cmp -n "$(stat -c %s trial/reference.txt)" trial/reference.txt "$old/rank_0.log"
cmp trial/ramses_final3d "$old/ramses_final3d"
for key in g451_l32_lists.py g451_scale.py g434_sink_tree_summary.py;do show "$key" >"$key";done
cp trial/{zoom_resume.py,check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
for n in 8 32;do
    mkdir "$n"
    root=$old
    if [[ $n == 32 ]];then root=$d;fi
    for ((i=1;i<=n;i++));do
        printf -v name 'sink_tree_audit_rank%08d.txt' "$i"
        # The 8-rank production files are still growing. Freeze complete
        # records for just the first five rebuilds in the shared interval.
        awk '$2>=1 && $2<=5' "$root/$name" >"$n/$name"
        test -s "$n/$name"
    done
done
sha256sum 8/* 32/* >trees.sha256
sha256sum job.sbatch revision.txt *.py parents.sha256 trees.sha256 >inputs.sha256
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB g451_l32_lists.py >diagnosis.json
sha256sum --strict --status -c inputs.sha256 parents.sha256 trees.sha256
sha256sum job.sbatch revision.txt inputs.sha256 parents.sha256 trees.sha256 diagnosis.json >artifacts.sha256
echo G451_L32_PARTICLE_LISTS_CHECKED >COMPLETE
