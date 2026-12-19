"""Gas contrast growth relative to LCDM at common comoving scales and epochs."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from peak_density_growth import analyse, snapshot
from peak_density_resolution import compare, seed13
from peak_eint_gate import reject_negative_internal_energy
from peak_seed_force_audit import read

stage = sys.argv[1]
assert stage in ("early","segment")
early = stage == "early"
target = .01007596192292711 if early else .0116998777905789
pilot = json.loads(Path("pilot.json").read_text())["rows"]
data = {}
report = dict(stage=stage, target=target, levels={}, resolution={})
for level in (13,14):
    initial = {m:seed13(m) if level==13 else read(m,root="seed").astype(float) for m in "ql"}
    evolved = {}
    for model in "ql":
        root=Path(f"{model}{level}")
        number=2 if not early and level==14 and model=="q" else 1
        ranks=8 if model=="l" else 16
        logs=[(root/f"rank_{i}.log").read_text() for i in range(ranks)]
        reject_negative_internal_energy(logs)
        a,d=snapshot(model,number,8 if early else 160,level,root)
        np.testing.assert_allclose(a,target,rtol=1e-10,atol=0)
        if model=="l":
            info=json.loads((root/"summary.json").read_text())
            with h5py.File(root/"output_00001/data_00001.h5") as f:
                assert f["header"].attrs["nstep_coarse"].item()==info["steps"]
            np.testing.assert_allclose(info["epochs"][-1],a,rtol=1e-10,atol=0)
        evolved[model]=d
        data[model,level]={"initial":initial[model],"final":d,"change":d-initial[model]}
    rows=analyse(initial,evolved)
    for count,row in rows.items():
        for method in ("centered","detrended"):
            group=row[method]
            q,l=group["q"],group["l"]
            before=q["initial_rms"]/l["initial_rms"]
            after=q["final_rms"]/l["final_rms"]
            np.testing.assert_allclose(after/before,q["rms_ratio"]/l["rms_ratio"],rtol=1e-12,atol=0)
            if early and level==14:
                for model in "ql":
                    for key,value in group[model].items():
                        np.testing.assert_allclose(value,pilot[str(count)][method][model][key],rtol=1e-9,atol=1e-15)
            group["q_over_l"]=dict(initial=before,final=after,relative_growth=after/before)
    report["levels"][level]=rows

for model in "ql":
    report["resolution"][model]={}
    for label in ("initial","final","change"):
        report["resolution"][model][label]={n:compare(data[model,13][label],data[model,14][label],n)
                                            for n in (32,16,8)}
print(json.dumps(report,indent=2,allow_nan=False))
