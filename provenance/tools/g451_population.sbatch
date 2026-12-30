#!/bin/bash
#SBATCH --job-name=rar-g451-pop
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_population_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_population_%j.err
# Read existing controls only. No integration and no snapshot copies.
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_population.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_population_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in g451_population g451_live_header peak_qpp_p3_epoch ramses_snapshot_units;do show "$name.py" >"$name.py";done
l=$base/runs/peak_l_p3r_AddKbgNh
q=$base/runs/peak_qmpi_1791735
cat >parents.sha256 <<EOF
67f3693410d309fcfd4874bf737ba487db955a8aa340bbe941c951084068aeba  $l/logs.sha256
4b1ded05a6a433b248b09d32785adb07d5b9fa58f47b4e3190569f5fc243ad1e  $l/artifacts.sha256
e06963cb1c13735442d0c1de9a3b600d23e157736f115d73ff020cf75764ad6e  $q/logs.sha256
28ed964b9374fd81ac0f594a928c5bc2e9e47a4151fa2155015283ee792da55f  $q/artifacts.sha256
9d1ea62b5d1a1a13c99dd88e1e926e14d4f49c7d70f29a97094fdf7be5ce9c1c  $q/initial.sha256
EOF
sha256sum --strict --status -c parents.sha256
for src in "$l" "$q";do
    (cd "$src";test -s COMPLETE;sha256sum --strict --status -c artifacts.sha256 logs.sha256)
    sha256sum "$src"/continuous/output_0000[12]/header_*.txt "$src"/resume/output_00002/header_*.txt >>parents.sha256
    sha256sum "$src"/{continuous,resume}/output_00002/info_00002.txt >>parents.sha256
done
(cd "$q";sha256sum --strict --status -c initial.sha256)
sha256sum revision.txt job.sbatch *.py parents.sha256 >inputs.sha256
unset PYTHONOPTIMIZE PYTHONHOME PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB - "$l" "$q" <<'PY'
from pathlib import Path
import sys, json, math
from g451_population import snapshot, transition, stellar_budget
assert not sys.flags.optimize
def file(folder, number):
    return folder/f'output_{number:05d}'/f'data_{number:05d}.h5'
report = {}
for case, folder, dm, n, original, added, sinks in (
        ('l',Path(sys.argv[1]),960,8,75,51,1), ('q',Path(sys.argv[2]),0,4,83,2,0)):
    first = file(folder/'continuous', 1)
    for arm in ('continuous','resume'):
        root = folder/arm
        last = file(root, 2)
        if arm == 'resume' and case == 'l':
            try:
                snapshot(last, dm, n)
            except ValueError as exc:
                assert str(exc) == 'writer or text header disagrees with HDF5'
                report['incorrect_header_rejected'] = str(exc)
            else:
                raise AssertionError('accepted archived CDM count error')
            continue
        row = transition(first,last,dm,n,root,continuous=arm=='continuous')
        assert row['preserved_stars'] == original and row['new_stars'] == added
        assert row['after']['species']['sinks'] == sinks
        assert row['old_stellar_mass_returned'] > 0
        row['budget'] = stellar_budget(last,row)
        print(case,arm,row['preserved_stars'],row['new_stars'],flush=True)
        report[case+'_'+arm] = row
assert report['q_continuous']['after']['species'] == report['q_resume']['after']['species']
for key in ('birth_mass_msun','stellar_mass_loss_msun','final_stellar_mass_msun'):
    assert math.isclose(report['q_continuous']['budget'][key],report['q_resume']['budget'][key],rel_tol=1.e-8)
Path('population.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
PY
sha256sum --strict --status -c parents.sha256 inputs.sha256
sha256sum revision.txt job.sbatch parents.sha256 inputs.sha256 population.json >artifacts.sha256
echo G451_POPULATION_VERIFIED >COMPLETE
