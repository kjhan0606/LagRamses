#!/bin/bash
#SBATCH --job-name=rar-p2-fit-dense
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_fit_dense_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_fit_dense_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_wallaby_fit_dense.sbatch")
base=/gpfs/kjhan/RAR_QUMOND/analysis
mom=$base/rar_p2_wallaby_maps_1768714
chan=$base/rar_p2_wallaby_chancount_1768961
nfw=$base/rar_p2_wallaby_nfw_1769197
for parent in "$mom" "$chan" "$nfw"; do (cd "$parent" && test -f COMPLETE && sha256sum --strict --status -c artifacts.sha256); done
out=$base/rar_p2_fit_dense_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/results/rar_p2_wallaby_force_1769157/accelerations.csv provenance/tools/{rar_paper2_wallaby_project,rar_paper2_wallaby_fit_dense,rar_paper2_wallaby_shape,rar_paper2_wallaby_mock_velocity,rar_paper2_wallaby_hi_radial,rar_paper2_wallaby_optical_geometry}.py provenance/results/rar_p2_wallaby_hi_radial_1769068/{provisional_candidates,hi_profiles}.csv provenance/results/wallaby_dr1_paper2_source_quality/quality.csv provenance/results/rar_p2_wallaby_optgeom_1769032/geometry_fits.csv provenance/results/wallaby_dr1_paper2_flux/flux.csv provenance/results/wallaby_dr1_paper2_identity/kt_group_matches.csv | tar xf -
previous=$base/rar_p2_wallaby_mockvel_1769270
(cd "$previous"; grep -Fxq WALLABY_DR1_PAPER2_CONDITIONAL_MOCK_VELOCITY_COMPLETE COMPLETE; sha256sum --strict --status -c artifacts.sha256)
cp "$previous"/{dipole_predictions.npz,contract.json} .
sha256sum dipole_predictions.npz contract.json provenance/tools/*.py provenance/results/*/*.csv "$mom/manifest.csv" "$chan/manifest.csv" "$nfw/draws.npz" job.sbatch revision.txt > inputs.sha256
reference=$base/rar_p2_refit_1774056
(cd "$reference"; grep -Fxq DR1_FIT_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
sha256sum "$reference"/{scores.csv,group_logs.npz} >> inputs.sha256
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/rar_paper2_wallaby_fit_dense.py provenance/results/rar_p2_wallaby_hi_radial_1769068/provisional_candidates.csv provenance/results/wallaby_dr1_paper2_source_quality/quality.csv provenance/results/rar_p2_wallaby_hi_radial_1769068/hi_profiles.csv provenance/results/rar_p2_wallaby_optgeom_1769032/geometry_fits.csv "$mom/manifest.csv" "$chan/manifest.csv" provenance/results/wallaby_dr1_paper2_flux/flux.csv provenance/results/wallaby_dr1_paper2_identity/kt_group_matches.csv "$nfw/draws.npz" "$mom/maps" "$chan/channel_count" > summary.txt
sha256sum --strict --status -c inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB - <<'PYCHECK'
import csv
import numpy as np
from scipy.special import logsumexp
old=np.load('/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_refit_1774056/group_logs.npz')
new=np.load('group_logs.npz')
assert set(old.files)==set(new.files)
for key in old.files:
    np.testing.assert_allclose(new[key][:2],old[key],rtol=0,atol=1e-9)
with open('scores.csv',newline='') as f:
    rows=list(csv.DictReader(f))
priors=('constant_sfr_broad','broad_formed_mass')
for row in rows:
    if int(row['points'])>4:
        continue
    selected=[old[k] for k in old.files if k!=row['omitted']]
    t=sum(selected)
    q=logsumexp(t[:,:,:,:,:,0,:],axis=4)-np.log(2)
    h=logsumexp(t[:,:,:,:,:,1,:],axis=4)-np.log(2)
    j=(2,4).index(int(row['points']))
    c=('original','straight').index(row['case'])
    p=priors.index(row['prior'])
    b=('qumond','nfw').index(row['source'])
    margin=(q-h)[j,c,p,b]
    assert int(row['choose_q'])==np.count_nonzero(margin>0)
    np.testing.assert_allclose(float(row['median_log_ratio']),np.median(margin),rtol=0,atol=1e-9)
print('Original 2- and 4-point likelihoods reproduced; corrected model scores independently verified')
PYCHECK
sha256sum inputs.sha256 job.sbatch revision.txt checks.csv scores.csv recovery.csv library.npz group_logs.npz summary.txt > artifacts.sha256
echo DR1_FIT_DENSE_VERIFIED > COMPLETE
