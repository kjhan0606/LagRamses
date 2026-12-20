#!/bin/bash
#SBATCH --job-name=rar-q14-check320
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_q320_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_q320_check_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
site=${2:-l_PP}
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_q320_check.sbatch)
out=$base/analysis/peak_q320_check_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read-only restart check with synthetic scheduler states. No evolution, output or backup. Budget 1 GiB.' >policy.txt
test "$(df -B1 --output=avail . | tail -1)" -gt 1073741824
show tools/peak_q320_site.sh >site.sh
source ./site.sh
for f in "${parent_files[@]}";do
    cmp "$parent/$f" <(show "results/$parent_name/$f")
done
(cd "$parent"
 grep -Fxq "$parent_flag" COMPLETE
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
(cd "$old"
 grep -Fxq "$pin" revision.txt
 grep -Fxq "$previous" AUDITED
 echo "$inputs  inputs.sha256" | sha256sum --strict --status -c -
 sha256sum --strict --status -c "${extra[@]}" inputs.sha256)
git -C "$repo" show "$pin:$runner" >original.sbatch
cmp original.sbatch "$old/job.sbatch"
cmp "$old/ramses_final3d" "$parent/ramses_final3d"
sed -e 's/^ nrestart=1$/ nrestart=2/' -e 's/^ nstepmax=161$/ nstepmax=321/' -e 's/^ foutput=160$/ foutput=320/' "$parent/effective.nml" >effective.nml
cmp effective.nml "$old/effective.nml"
echo '7fb66d9478e6a29ddb374ab032caf52ef184a7ce95bd48ec7e2e8a82fb93c7ea  effective.nml' |sha256sum --strict --status -c -
show tools/peak_q320_guard.py >guard.py
show tools/peak_q320_retry.sbatch >retry.sbatch
bash -n retry.sbatch
bash -n original.sbatch
/home/kjhan/miniconda3/bin/python -IsB guard.py test "$parent" "$site" >check.json
sha256sum "$old/inputs.sha256" "$parent"/{inputs.sha256,artifacts.sha256,full.sha256} >sources.sha256
for f in "${extra[@]}";do sha256sum "$old/$f" >>sources.sha256;done
sha256sum job.sbatch site.sh policy.txt revision.txt effective.nml guard.py check.json original.sbatch retry.sbatch sources.sha256 >artifacts.sha256
echo PEAK_Q320_CHECK_ONLY >COMPLETE
