#!/bin/bash
#SBATCH --job-name=rar-ddo154-live-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_live_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_live_pair_%j.err
set -euo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?source revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo154_live_pair.sbatch")
out=$base/analysis/ddo154_live_pair_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/results/ddo154_force_grid_1749741/profile.json" > profile.json
for i in 0 1; do
  src=$base/runs/ddo154_live_disc_response_1768536_$i
  mkdir "$i"
  (cd "$src"
   grep -Fx DDO154_NATIVE_DISC_RESPONSE_VERIFIED COMPLETE
   grep -E '  (inputs.sha256|verified.json|disc_response.csv)$' artifacts.sha256 | sha256sum -c -
   grep -E '  (hi_profile_code.dat|star_profile_code.dat|iorio.txt|revision.txt)$' inputs.sha256 | sha256sum -c -
   cp inputs.sha256 artifacts.sha256 verified.json disc_response.csv revision.txt "$out/$i/"
  )
done
cmp 0/revision.txt 1/revision.txt
for f in hi_profile_code.dat star_profile_code.dat iorio.txt; do
  cmp <(grep -F "  $f" 0/inputs.sha256) <(grep -F "  $f" 1/inputs.sha256)
done
python3 - <<'PY'
import csv, json, math
from pathlib import Path
p=json.loads(Path("profile.json").read_text())
r=[p["field_radii_kpc"][i] for i in p["scored_indices"]]
assert len(r)==7
rows=[dict(radius_kpc=x) for x in r]
report={}
for i,m in enumerate(("nfw","qumond")):
    v=json.loads(Path(str(i),"verified.json").read_text())
    assert v["model"]==m and 20<=v["time_myr"]<=21 and abs(v["relative_mass_error"])<1e-8
    report[m+"_Myr"]=v["time_myr"]
    with open(str(i)+"/disc_response.csv") as f:
        data=[{k:float(x) for k,x in row.items()} for row in csv.DictReader(f)]
    for x,row in zip(r,rows):
        a,=[a for a in data if abs(a["radius_kpc"]-x)<1e-8]
        assert all(map(math.isfinite,a.values()))
        row[m+"_vc"]=math.sqrt(x*3.0856775814913673e21*a["gtotal_cgs"])/1e5
        for key in ("initial_vphi_kms","final_vphi_kms","final_vr_kms","final_mean_abs_z_kpc","gbar_cgs","gtotal_cgs"):
            row[m+"_"+key]=a[key]
    report[m+"_max_abs_drift_kms"]=max(abs(a[m+"_final_vphi_kms"]-a[m+"_initial_vphi_kms"]) for a in rows)
for key in ("initial_vphi_kms","final_vphi_kms","vc"):
    n,q=([a[m+"_"+key] for a in rows] for m in ("nfw","qumond"))
    obs=p["observations"]["circular" if key=="vc" else "rotation"]["speed_kms"]
    assert len(obs)==len(n)==len(q)==7
    for a,b,c,o in zip(rows,n,q,obs):
        a["q_minus_n_"+key]=c-b
        a["obs_"+key]=o
    def contrasts(u,v):
        return [sum(t*2*math.log10(x/y) for t,x,y in zip(w,u,v)) for w in p["weights"]]
    report[key]=dict(q_minus_n_dex=contrasts(q,n),obs_minus_n_dex=contrasts(obs,n),
                     obs_minus_q_dex=contrasts(obs,q),q_minus_n_kms=[c-b for b,c in zip(n,q)])
with open("rings.csv","x") as f:
    writer=csv.DictWriter(f,fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
Path("summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
PY
sha256sum revision.txt [01]/* rings.csv summary.json > results.sha256
