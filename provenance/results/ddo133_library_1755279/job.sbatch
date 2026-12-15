#!/bin/bash
#SBATCH --job-name=rar-d13-library
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_library_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_library_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo133_library.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo133_library_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Archived synthetic spectra only. No galaxy velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/ddo133_support_1754018 provenance/results/ddo133_gradient_1754035 provenance/results/ddo133_domain_1754053 provenance/results/ddo133_tracer_1754110 provenance/results/ddo133_faces_1754164 provenance/results/ddo133_public_inputs provenance/results/ddo133_light_1753075 provenance/results/ddo133_baryons_1674140 | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
checkdir() {
    local parent="$1" signature="$2" pinned="$3"
    grep -Fxq "$signature" "$parent/COMPLETE"
    grep -Fxq "$pinned" "$parent/revision.txt"
    (cd "$parent"; sha256sum -c --status artifacts.sha256)
    sha256sum "$parent/artifacts.sha256" >> parents.sha256
}
checkdir "$base/ddo133_shellnoise_1754630" DDO133_SHELLNOISE_COMPLETE a381a68a57d3ca06b67fd491a5b8ab4121ee13f3
checkdir "$base/ddo133_shellcenter_1754644" DDO133_SHELLCENTER_COMPLETE d91b1cf68e93b1d73273af21d74f9d3ce4af7939
checkdir "$base/ddo133_shellreject_1754654" DDO133_SHELLREJECT_COMPLETE c8c23bb6e175c7487450d010c83e218140a9c457
checkdir "$base/ddo133_quadnoise_1754679" DDO133_QUADNOISE_COMPLETE c290426691054c441f215c13a4d406ad4fced4b2
checkdir "$base/ddo133_quadscore_1754708" DDO133_QUADSCORE_COMPLETE ecac72678b7531e9c42e5c5e1ebdb7701620ca74
checkdir "$base/ddo133_blindhalo_1755272" DDO133_BLINDHALO_COMPLETE bd674e35acb83b4bce98309a4ce1620ffd55d9b8
export MPLCONFIGDIR=$root/mpl
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_library.py "$base" products
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO133_LIBRARY_COMPLETE > COMPLETE
