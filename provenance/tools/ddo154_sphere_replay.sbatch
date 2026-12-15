#!/bin/bash
#SBATCH --job-name=rar-ddo154-fit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_fit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_fit_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
old=$base/analysis/ddo154_vertical_1751249
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo154_sphere_replay.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
root=$base/analysis/ddo154_fit_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
printf '%s\n' "$rev" > revision.txt
printf '%s\n' 'Replay only the saved DDO 154 columns. No new field solves, snapshots or backups.' "free_bytes=$free" > output_policy.txt
(
    cd "$old"
    printf '%s\n' 'ed16d1e8002abf060bf547a141e1b64f9239afd40e13944b6d33d155842542d4  inputs.sha256' \
        '7402918d1bfcd0f3b3e820b4596ff0b844d5307bbabe9c43ddc28a7f07afcb38  vertical.json' | sha256sum -c -
    sha256sum -c --status inputs.sha256
    test "$(cat inputs/options.txt)" = --balance
)
mkdir inputs
cp "$old"/inputs/{iorio.txt,hi_profile_code.dat} inputs/
cp "$old"/{inputs.sha256,vertical.json} inputs/
for name in ddo154_reference_grid ddo154_vertical analyze_qumond_spherical_reference ngc2403_external_halo ngc2403_cpu512_radial_holdout ngc2403_fr02_periodic_boxes ngc2403_radial_contrast ddo154_column ddo154_balance; do
    cp "$old/$name.py" .
done
git -C "$repo" show "$rev:provenance/tools/ddo154_observed_sphere.py" > ddo154_observed_sphere.py
cp "$0" job.sbatch
sha256sum inputs/* *.py job.sbatch revision.txt output_policy.txt > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$root/mpl"
/home/kjhan/miniconda3/bin/python -B - <<'PY'
import json
from pathlib import Path
import numpy as np
from ddo154_vertical import GRIDS
from ddo154_balance import joint_support, kernels
from ddo154_observed_sphere import from_columns

report = json.loads(Path("inputs/vertical.json").read_text())
table = np.loadtxt("inputs/iorio.txt")
gas = np.loadtxt("inputs/hi_profile_code.dat",skiprows=1)
out = from_columns(report,table,gas,GRIDS)
# Reproduce the parent evaluate() operators from the exact archived knots.
# Multiplying the angular conversion factors in another order can move a
# window boundary one ulp past a knot and change the LP basis.
r = np.asarray(report["settings"][0]["balance"]["radius_kpc"])
np.testing.assert_array_equal(r,table[3:24,0]*4040*np.pi/648000)
np.testing.assert_allclose(r,out["radius_kpc"],rtol=0.,atol=1.e-12)
scale = 4040*np.pi/648000
ops = [kernels(r,gas*[64.,1.],r[4:17:2],width*scale) for width in (30,60)]
mass,pressure = (np.vstack(items) for items in zip(*ops))
for case in report["settings"]:
    item = case["balance"]
    np.testing.assert_array_equal(r,item["radius_kpc"])
    for name,values in item["profiles"].items():
        print(case["height_kpc"],case["box_kpc"],case["mesh"],name,flush=True)
        actual = joint_support(mass,pressure,np.asarray(values["gravity_v2"]),
                               np.asarray(values["required_dispersion2"]),table[3:24])
        for mode in ("isotropic","constant_ratio","variable_ratio"):
            saved = item["joint_support"][name][mode]
            if saved["status"]!=actual[mode]["status"]:
                raise ValueError("Changed native support status")
            np.testing.assert_allclose(saved["dilation_v2"],actual[mode]["dilation_v2"],rtol=1.e-9,atol=1.e-8)
out["parent_job"] = 1751249
with open("observed_sphere.json","x") as stream:
    json.dump(out,stream,allow_nan=False,indent=2)
PY
sha256sum -c --status inputs.sha256
sha256sum observed_sphere.json inputs/vertical.json > results.sha256
sha256sum -c --status results.sha256
printf 'DDO154_SPHERE_REPLAY_COMPLETE\n' > COMPLETE
