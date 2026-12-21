#!/bin/bash
#SBATCH --job-name=rar-stellar-rings
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_stellar_rings_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_stellar_rings_%j.err
set -Eeuo pipefail
umask 077
module purge
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?source revision}
out=$base/analysis/zoom_stellar_rings_${SLURM_JOB_ID:?}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/zoom_stellar_ring_control.sbatch")
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch; echo "$rev" >revision.txt
for f in rar_zoom_matched_rar rar_zoom_force_convergence test_zoom_baryon_ring analyze_qumond_spherical_reference rar_zoom_source rar_zoom_ring_forces rar_zoom_gas_rotation zoom_stellar_groups test_zoom_stellar_rotation ramses_snapshot_units ngc2403_radial_contrast lcdm_g205_spatial_refinement_z49; do
    git -C "$repo" show "$rev:provenance/tools/$f.py" >"$f.py"
done
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
src=$base/runs/g434_popiii_restart_energy_experiment_1767122/continuous/output_00001
file=$src/data_00001.h5
echo "0b28982aced668f3f641730a8cb0b2d71cfb4e5120d68b51ab21164154f2193b  $file" | sha256sum --strict -c -
sha256sum "$src/info_00001.txt" >parent_info.sha256
"$py" -sB -m unittest -v test_zoom_stellar_rotation test_zoom_baryon_ring >unit_tests.txt 2>&1
"$py" -sB rar_zoom_ring_forces.py "$file" automatic.json --stellar-group-id 1 --link-kpc 50 --min-stars 2 --stellar-gas-kinematics --baryon-grid 5 32 --radius-kpc 10 20 40 --azimuths 32
"$py" -sB - "$file" <<'PY' >verification.json
import json
import sys
from pathlib import Path
from subprocess import run
from test_zoom_stellar_rotation import verify_native
auto=json.loads(Path("automatic.json").read_text())
checked=verify_native(Path(sys.argv[1]),50.)
group,=(g for g in checked["tested_groups"] if g["first_star_id"]==1)
assert group==auto.pop("stellar_frame")["group"]
args=["--center-box",*map(str,group["centre_box"]), "--normal",*map(str,group["kinematics"]["spin_axis"]),
      "--ideal-gas-systemic-kms",*map(str,group["kinematics"]["bulk_velocity_kms"]),
      "--baryon-grid","5","32","--radius-kpc","10","20","40","--azimuths","32"]
run([sys.executable,"-sB","rar_zoom_ring_forces.py",sys.argv[1],"manual.json",*args],check=True)
assert json.loads(Path("manual.json").read_text())==auto
# Repeat the source solve on a finer grid spanning the same physical volume.
args[args.index("--baryon-grid")+1:args.index("--baryon-grid")+3]=["6","64"]
run([sys.executable,"-sB","rar_zoom_ring_forces.py",sys.argv[1],"finer.json",*args],check=True)
fine=json.loads(Path("finer.json").read_text())
import numpy as np
for k in ("gas","stars","black_holes","cdm"):
    np.testing.assert_allclose(auto["baryon_source"]["mass_msun"][k],fine["baryon_source"]["mass_msun"][k],rtol=1e-11)
# Compare both grids with the previous single Poisson solve of the combined mass.
parent=Path("/gpfs/kjhan/RAR_QUMOND/analysis/zoom_stellar_rings_1805025")
run(["sha256sum","--strict","--status","-c","artifacts.sha256"],cwd=parent,check=True)
for filename,current in (("automatic.json",auto),("finer.json",fine)):
    original=json.loads((parent/filename).read_text())
    assert current["snapshot"]==original["snapshot"] and current["baryon_source"]==original["baryon_source"]
    for new,old in zip(current["rings"],original["rings"],strict=True):
        for key in old:
            if key=="newtonian_baryon_inward_median_m_s2":
                np.testing.assert_allclose(new[key],old[key],rtol=1.e-10,atol=0)
            else:
                assert new[key]==old[key]
        assert new["newtonian_sink_inward_median_m_s2"]!=0
from ramses_snapshot_units import M_PER_KPC
for a,b in zip(auto["rings"],fine["rings"],strict=True):
    assert a["inward_force_median_m_s2"]==b["inward_force_median_m_s2"] and a["gas"]==b["gas"]
    expected=(1000*a["gas"]["mean_vphi_km_s"])**2/(a["radius_physical_kpc"]*M_PER_KPC)
    assert a["gas_rotation_acceleration_m_s2"]==b["gas_rotation_acceleration_m_s2"]==expected
    for ring in (a,b):
        assert ring["newtonian_gas_stars_inward_median_m_s2"] < 0
        rar=ring["rar_gas_stars"]
        assert "nonpositive_stellar_and_gas_acceleration" in rar["flags"]
        assert rar["gravity_residual_dex"] is None and rar["gas_rotation_residual_dex"] is None

bad=run([sys.executable,"-sB","rar_zoom_ring_forces.py",sys.argv[1],"missing.json",
         "--stellar-group-id","0","--min-stars","2","--link-kpc","50","--radius-kpc","10"],capture_output=True,text=True)
assert bad.returncode==2 and "no qualifying association" in bad.stderr and not Path("missing.json").exists()
print(json.dumps(dict(stars=group["stars"],radii_kpc=[r["radius_physical_kpc"] for r in auto["rings"]],
                      distinct_cells=[r["distinct_leaf_cells"] for r in auto["rings"]],
                      identical_manual_rings=True,unmatched_id_rejected=True),indent=2))
PY
sha256sum *.py *.json job.sbatch revision.txt unit_tests.txt parent_info.sha256 >artifacts.sha256
echo STELLAR_RING_CONTROL_VERIFIED >COMPLETE
