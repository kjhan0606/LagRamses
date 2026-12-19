#!/bin/bash
#SBATCH --job-name=rar-lcdm-census-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_calibrated_census_pilot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_calibrated_census_pilot_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/lcdm_calibrated_census_pilot.sbatch")
reader=$base/runs/peak_ledger_run_1781289
pilot=$base/runs/peak_zoom_lepoch_1776871
out=$base/analysis/lcdm_calibrated_census_pilot_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
(cd "$reader";grep -Fxq 'REFERENCE_LEDGER_VERIFIED l' COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 calibrated.sha256)
(cd "$pilot";grep -Fxq LCDM_ZOOM_EARLY_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
for level in {8..14};do cmp "$reader/ic$level/ic_refmap" "$pilot/ic$level/ic_refmap";done
for name in lcdm_zoom_halo_particles ramses_snapshot_units;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
sha256sum job.sbatch revision.txt *.py "$reader"/{summary.json,effective.nml,artifacts.sha256} "$pilot/artifacts.sha256" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -sB - "$reader" "$pilot/output_00001/data_00001.h5" <<'PY'
import json, sys
from pathlib import Path
import lcdm_zoom_halo_particles as halo
reader,snapshot=map(Path,sys.argv[1:])
_,levels,expected,masses=halo.initial_classes(reader)
result=halo.inventory(snapshot,[.5,.5,.5],1.,.01007596192292711,float(masses[-1]),ic_reader=reader)
assert result['domain_cdm_count']==int(expected.sum())==49970817
assert result['cdm_initial_classes']['domain_counts']==expected.tolist()
assert result['finest_cdm_mass_class_checked_against_reader']
result['scope']='Synthetic 1-kpc test sphere at the box centre; not a halo or galaxy.'
Path('summary.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
PY
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json > artifacts.sha256
echo CALIBRATED_CDM_CENSUS_PILOT_VERIFIED > COMPLETE
