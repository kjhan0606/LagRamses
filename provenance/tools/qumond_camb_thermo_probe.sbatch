#!/bin/bash
#SBATCH --job-name=rar-camb-thermo
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/q_camb_thermo_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/q_camb_thermo_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/camb_l512_1269774
out=$base/analysis/q_camb_thermo_${SLURM_JOB_ID:?}
python=/home/kjhan/miniconda3/bin/python3
tool=provenance/tools/qumond_camb_thermo_probe
revision=${1:?Pass the committed full RAR Git revision}
profile=${2:-parent}
redshift=49
case "$profile" in
    parent)
        cases=(coarse fine coarse_fixed coarse_fixed_tighter)
        nominal_kmax=40
        ;;
    zoom|zoom99)
        cases=(coarse_fixed fine fine_tighter)
        nominal_kmax=640
        if [[ "$profile" == zoom99 ]]; then redshift=99; fi
        out=$base/analysis/q_camb_thermo_${profile}_${SLURM_JOB_ID}
        ;;
    *) printf 'Unknown CAMB probe profile: %s\n' "$profile" >&2; exit 2 ;;
esac
budget_bytes=$((256*1024**2))
minimum_free_bytes=$((2*1024**3))
library_sha=80f1c00e1eec8a7ece819b762a2c4a5d7fd70b385bd4397d93b15088d3de7ee0

test "$(git -C "$repo" rev-parse "$revision^{commit}")" = "$revision"
cmp -s "$0" <(git -C "$repo" show "$revision:$tool.sbatch")
test -f "$build/COMPLETE"
test "$(sha256sum "$build/source/camb/camblib.so" | cut -d ' ' -f1)" = "$library_sha"
(cd "$build" && sha256sum -c artifacts.sha256 --status)
free_bytes=$(df -B1 "$base" | awk 'END {print $4}')
test "$free_bytes" -ge "$minimum_free_bytes"
mkdir "$out"
trap 'touch "$out/FAILED"' ERR
cp "$0" "$out/job.sbatch"
cp "$build/"{artifacts.sha256,source_revisions.txt} "$out/"
mv "$out/artifacts.sha256" "$out/camb_build.sha256"
git -C "$repo" show "$revision:$tool.py" > "$out/probe.py"
printf '%s\n' "$revision" > "$out/rar_revision.txt"
printf 'purpose=compare_z%s_GR_baryon_transfers\nprofile=%s\nnominal_kmax_Mpc_inv=%s\nCAMB_redshifts=%s,0\narchived_CAMB_build=%s\nRAMSES_snapshots=0\nGRAFIC_sets=0\nexpected_bytes_below=25000000\nreserved_bytes=%s\nfree_bytes_before=%s\n' \
    "$redshift" "$profile" "$nominal_kmax" "$redshift" "$build" "$budget_bytes" "$free_bytes" > "$out/output_policy.txt"

export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 PYTHONPATH="$build/source" PYTHONDONTWRITEBYTECODE=1
export OMP_DYNAMIC=FALSE OMP_PROC_BIND=close OMP_PLACES=cores
export PYTHONNOUSERSITE=1
cd "$out"
srun --mpi=pmi2 --cpu-bind=cores env -u LD_LIBRARY_PATH "$python" \
    -c 'import camb; print(camb.__version__); print(camb.__file__)' > import.log 2>&1
grep -Fxq '1.6.5' import.log
grep -Fxq "$build/source/camb/__init__.py" import.log

artifacts=(job.sbatch probe.py rar_revision.txt output_policy.txt import.log camb_build.sha256 source_revisions.txt)
if [[ "$profile" == zoom99 ]]; then
    cp "$base/initial_conditions/lcdm_g434_enclosing_z99_1746560/200/transfer_z99.dat" lcdm_z99.dat
    printf '%s  lcdm_z99.dat\n' fe6282a9c192146ce1dcea1fe8f682c5b1b325b0eacf27ceccc8e509242cb6b3 | sha256sum -c -
    artifacts+=(lcdm_z99.dat)
fi
for case in "${cases[@]}"; do
    srun --mpi=pmi2 --cpu-bind=cores env -u LD_LIBRARY_PATH "$python" \
        "$out/probe.py" --profile "$profile" solve "$case" "$out/$case" > "$case.log" 2>&1
    test -s "$case/samples.npz"
    test "$(du -sb "$out" | cut -f1)" -le "$budget_bytes"
    artifacts+=("$case.log" "$case/settings.json" "$case/samples.npz")
done

srun --mpi=pmi2 --cpu-bind=cores env -u LD_LIBRARY_PATH "$python" \
    "$out/probe.py" --profile "$profile" compare "$out"
sha256sum "${artifacts[@]}" comparison.json > artifacts.sha256
sha256sum -c artifacts.sha256 --status
printf 'diagnostic=complete\nRAMSES_snapshots=0\n' > COMPLETE
