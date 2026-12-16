#!/bin/bash
#SBATCH --job-name=rar-g480-hot12
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_hot12_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_hot12_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_hot12.sbatch")
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 17179869184
root=$base/analysis/g480_hot12_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
ref=provenance/results
tools=provenance/tools
git -C "$repo" archive "$rev" "$tools"/{g480_hot12,lcdm_g434_metal_layout}.py "$ref"/{g480_l12_1758504/forecast.json,g480_read12_1758889/reader.json,g480_thermal_1763124/zoom/effective.nml,g434_hllc_1762380/hllc/gate.nml,g480_pfix_1763400/binary.sha256,g480_h12_1763096/effective.nml} | tar -xf -
sha256sum "$tools"/*.py "$ref"/{g480_l12_1758504/forecast.json,g480_read12_1758889/reader.json,g480_thermal_1763124/zoom/effective.nml,g434_hllc_1762380/hllc/gate.nml} > parents.sha256
build=$base/builds/g480_pfix_1763400
(cd "$build"; sha256sum -c --status "$root/$ref/g480_pfix_1763400/binary.sha256")
sha256sum "$build/binary.sha256" >> parents.sha256
echo "Preparation only. No solver execution or dumps. Staging budget 8 GiB free_bytes=$free $root/effective.nml" > storage.txt
py=/home/kjhan/miniconda3/bin/python
files=()
if [[ $2 == test ]]; then
    srun -n1 "$py" -Bs "$tools/g480_hot12.py" test
else
    test "$2" = stage
    [[ $3 =~ ^[0-9]+$ ]]
    prior=$base/analysis/g480_hot12_$3
    grep -Fxq G480_HOT12_TEST "$prior/COMPLETE"
    cmp "$prior/revision.txt" revision.txt
    (cd "$prior"; sha256sum -c --status artifacts.sha256)
    reader=$base/runs/g480_h12_1763105
    ic=$base/initial_conditions/g480_fluid12_1763079
    grep -Fxq G480_H12_ONLY "$reader/COMPLETE"
    grep -Fxq G480_FLUID_IC_AUDITED "$ic/COMPLETE"
    cmp "$reader/effective.nml" "$ref/g480_h12_1763096/effective.nml"
    (cd "$reader"; sha256sum -c --status artifacts.sha256 inputs.sha256 parents.sha256)
    (cd "$ic"; sha256sum -c --status artifacts.sha256 inputs.sha256)
    sha256sum "$reader/artifacts.sha256" "$ic/artifacts.sha256" "$prior/artifacts.sha256" >> parents.sha256
    cp "$reader/reader.json" .
    grep '  ics/level_' "$ic/artifacts.sha256" > selected_inputs.sha256
    srun -n1 "$py" -Bs "$tools/g480_hot12.py" stage "$ic"
    cmp effective.nml "$prior/effective.nml"
    cmp plan.json "$prior/plan.json"
    sha256sum ic*/ic_pvar_* > scalars.sha256
    files=(reader.json selected_inputs.sha256 scalars.sha256)
fi
cat storage.txt plan.json effective.nml
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 storage.txt plan.json effective.nml "${files[@]}" > artifacts.sha256
echo "G480_HOT12_${2^^}" > COMPLETE
