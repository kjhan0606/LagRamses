#!/bin/bash
#SBATCH --job-name=rar-ic1954-joint
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_joint_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_joint_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ic1954_joint.sbatch)
parent=$base/ic1954_planes_1793898
(cd "$parent"
 grep -Fxq IC1954_MIDPLANES_VERIFIED COMPLETE
 grep -Fxq cfe87cdbff083424af886093aba1f14ede635e56 revision.txt
 sha256sum --strict --status -c artifacts.sha256 planes.sha256 inputs.sha256)
out=$base/ic1954_joint_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail . | tail -1)" -gt 1073741824
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Intensity and static midplanes only. No measured velocity, new dump or backup." >policy.txt
for code in ic1954_beam disc_linear_response ic1954_joint;do
    show "tools/$code.py" > "$code.py"
done
show results/ic1954_beam_1793907/velocity.json >velocity.json
show results/ic1954_cap_1793924/bounded.json >bounded.json
export MPLCONFIGDIR="$out/mpl"
sha256sum job.sbatch revision.txt policy.txt *.py velocity.json bounded.json "$parent"/{artifacts,planes}.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB ic1954_joint.py "$parent/predictions/maps" >report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 report.txt joint.json joint.pdf joint.png >artifacts.sha256
echo IC1954_JOINT_HARMONICS_MEASURED > COMPLETE
