#!/bin/bash
#SBATCH --job-name=rar-p2-refit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_refit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_refit_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_wallaby_refit.sbatch")
base=/gpfs/kjhan/RAR_QUMOND/analysis
out=$base/rar_p2_refit_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/results/rar_p2_wallaby_force_1769157/accelerations.csv provenance/tools/{rar_paper2_wallaby_project,rar_paper2_wallaby_fit,rar_paper2_wallaby_shape,rar_paper2_wallaby_mock_velocity,rar_paper2_wallaby_hi_radial,rar_paper2_wallaby_optical_geometry}.py provenance/results/rar_p2_wallaby_hi_radial_1769068/{provisional_candidates,hi_profiles}.csv provenance/results/wallaby_dr1_paper2_source_quality/quality.csv provenance/results/rar_p2_wallaby_optgeom_1769032/geometry_fits.csv provenance/results/wallaby_dr1_paper2_flux/flux.csv provenance/results/wallaby_dr1_paper2_identity/kt_group_matches.csv | tar xf -
src=$base/rar_p2_wallaby_fit_1774049
(cd "$src";sha256sum --strict --status -c artifacts.sha256)
cp "$src"/{checks.csv,library.npz} .
sha256sum library.npz job.sbatch revision.txt checks.csv provenance/tools/*.py "$src"/{group_logs.npz,recovery.csv} > inputs.sha256
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH PYTHONPATH="$out/provenance/tools" /home/kjhan/miniconda3/bin/python -B - "$src" <<'PY' > summary.txt
from pathlib import Path
import numpy as np,sys
from rar_paper2_wallaby_fit import score
lib=np.load("library.npz")
groups={}
for i in sorted(int(k.split("_")[0]) for k in lib.files if k.endswith("_meta")):
    name,group=lib[f"{i}_meta"]
    fields={k:lib[f"{i}_{k}"] for k in ("points","lib","tests","true","lo","hi")}
    groups.setdefault(str(group),[]).append((str(name),fields))
score(groups)
old=np.load(Path(sys.argv[1])/"group_logs.npz")
new=np.load("group_logs.npz")
for g in groups:
    np.testing.assert_allclose(new[g],old[g],atol=1e-9,rtol=0)
print("All per-group likelihoods reproduced")
PY
cmp recovery.csv "$src/recovery.csv"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt checks.csv scores.csv recovery.csv library.npz group_logs.npz summary.txt > artifacts.sha256
echo DR1_FIT_VERIFIED > COMPLETE
