#!/bin/bash
#SBATCH --job-name=rar-g451-hydro-compare
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:04:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_hydro_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_hydro_compare_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1; mixed=$2; matched=$3; stage=$4
[[ $# == 4 && $rev =~ ^[a-f0-9]{40}$ && $mixed =~ ^[1-9][0-9]*$ && $matched =~ ^[1-9][0-9]*$ ]]
[[ ( $stage == z39 && $mixed != "$matched" ) || ( $stage == step621 && $mixed == "$matched" ) ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g451_hydro_compare.sbatch")
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_hydro_compare_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for pair in "$mixed" "$matched"; do
    src=$base/analysis/g451_pair_update_$pair
    grep -Fxq "G451_PAIR_VERIFIED $stage" "$src/COMPLETE"
    (cd "$src"; sha256sum --strict --status -c artifacts.sha256 sources.sha256)
    sha256sum "$src"/{COMPLETE,artifacts.sha256,report.json,measurements.json,snapshots.txt} >>parents.sha256
done
/home/kjhan/miniconda3/bin/python -sB - "$base" "$mixed" "$matched" "$stage" >comparison.json <<'PY'
import json
import math
from pathlib import Path
import sys


def load(path):
    return json.loads(path.read_text())


def observables(root, model):
    report = load(root/'report.json')['models'][model]
    measures = load(root/'measurements.json')
    full = report['full']
    condition = measures['conditions'][model]
    assert full['cells'] == 2015
    data = dict(
        enclosed_mass_change_since_previous_output=full['change_since_last'],
        mean_density_over_cosmic_mean=full['density_over_mean'],
        enclosed_tagged_gas_fraction=full['fraction_tagged'],
        peak_tagged_hydrogen_density_cm3=condition['peak_sf_nh_cm3'],
        finest_tagged_amr_level=condition['finest_tagged_level'],
        active_stars=report['active_stars'],
        stellar_births=report['births'],
        sinks=report['sinks'],
    )
    expansion = measures['fixed_sites']['expansion'].get(model)
    if expansion is not None:
        data['expansion_over_H_at_fixed_g451_site'] = expansion['sites']['g451_4']['proper_over_H']
    assert all(math.isfinite(x) for x in data.values())
    return data


base, mixed, matched, stage = sys.argv[1:]
left, right = (Path(base)/'analysis'/f'g451_pair_update_{i}' for i in (mixed, matched))
left_files, right_files = [(p/'snapshots.txt').read_text().split() for p in (left, right)]
assert len(left_files) == len(right_files) == 3
assert left_files[0] == right_files[0] == stage and left_files[2] == right_files[2]
reports = [load(root/'report.json') for root in (left, right)]
assert all(r['stage'] == stage and r['scope'] == 'pair' for r in reports)
assert reports[0]['preceding_stage'] == reports[1]['preceding_stage']
assert math.isclose(reports[0]['z'], reports[1]['z'], rel_tol=1.e-11)
if stage == 'z39':
    assert left_files[1] != right_files[1] and reports[0]['preceding_stage'] == 'step621'
    policies = [load(Path(snapshot).parents[1]/'policy.json') for snapshot in
                (left_files[1], right_files[1], right_files[2])]
    assert policies[0].get('hydro_transport', 'hllc_minmod') == 'hllc_minmod'
    assert [p['hydro_transport'] for p in policies[1:]] == ['llf_sonic_minmod'] * 2
    assert math.isclose(reports[0]['z'], 39., rel_tol=1.e-11)

hllc = observables(left, 'l')
llf = observables(right, 'l')
qumond = observables(right, 'q')
assert qumond == observables(left, 'q')
comparison = {}
for name in hllc:
    if name not in llf or name not in qumond:
        continue
    a, b, c = hllc[name], llf[name], qumond[name]
    comparison[name] = dict(
        lcdm_hllc=a, lcdm_llf=b, qumond_llf=c,
        lcdm_llf_minus_hllc=b-a, qumond_minus_lcdm_llf=c-b,
        qumond_minus_lcdm_hllc=c-a,
    )
    assert math.isclose((b-a)+(c-b), c-a, abs_tol=1.e-13)
print(json.dumps(dict(stage=stage, redshift=reports[0]['z'],
    compared_pair_reports=dict(mixed=int(mixed), matched=int(matched)),
    snapshots=dict(lcdm_hllc=left_files[1], lcdm_llf=right_files[1], qumond=right_files[2]),
    purpose='Self-check with one native pair' if stage == 'step621'
        else 'Fixed-epoch gas and stellar response to matching the LCDM and QUMOND fluxes',
    measurements=comparison), indent=2, allow_nan=False))
PY
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 comparison.json >artifacts.sha256
echo "G451_HYDRO_COMPARE_VERIFIED $stage" >COMPLETE
