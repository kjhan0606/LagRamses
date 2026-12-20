"""Compare transport at a fixed position using the scale factor at the beginning of each step."""
import csv
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,'.')
from g434_qepochs import extract, compare
from g434_qwork import parse
from g434_track import state, thermal

def position():
    cell = json.loads(Path("mesh.json").read_text())['cell_xyz']
    return (np.asarray(cell)+.5)/4096

def original():
    rows = {}
    for line in Path("reference.log").read_text().splitlines():
        if line.startswith("G434_QWORK_V1") and line.split()[2]=="12":
            r = parse(line)
            assert r['rank']==2 and r['step'] not in rows
            np.testing.assert_array_equal(r["xyz"],position())
            rows[r['step']] = np.array([r['old'],r['transported']])
    return rows

def read_sonic():
    data = {}
    for rank in range(16):
        for line in Path(f"sonic/rank_{rank}.log").read_text().splitlines():
            if not line.startswith("G434_TRACK_V1"):
                continue
            w = line.split()
            step,level,owner,x,y,z=map(int,w[1:7])
            assert (level,owner)==(12,rank+1) and step not in data
            np.testing.assert_array_equal((np.array([x,y,z])+.5)/4096,position())
            data[step] = np.asarray(w[8:],float).reshape(2,5)
    return data

def summarize(name, data, epochs, reference):
    rows = []
    assert sorted(data)==list(range(276,280))
    np.testing.assert_allclose(data[276][0],reference[276][0],rtol=1e-11,atol=0)
    a0 = json.loads(Path("checkpoint.json").read_text())["header"]["aexp"]
    for step,a in enumerate([a0]+[row["a"] for row in epochs],276):
        old,pre = data[step]
        ref = reference[step][0]
        assert old[0]>0 and pre[0]>0 and thermal(old)>0
        assert (thermal(pre)<=0)==(name=="HLLC2" and step==279)
        start = state(old,a)
        base = state(ref,a)
        k = thermal(old)/old[0]**(5/3)
        # The last failed state has no temperature or positive entropy.
        ratio = (thermal(pre)/pre[0]**(5/3))/k if thermal(pre)>0 else None
        rows.append(dict(method=name,step=step,start_a=a,density=old[0],
            T_over_mu_K=start['T_over_mu_K'],speed_kms=np.linalg.norm(start['velocity_kms']),
            velocity_difference_kms=np.linalg.norm(np.subtract(start['velocity_kms'],base['velocity_kms'])),
            density_difference_fraction=old[0]/ref[0]-1,
            T_difference_fraction=start['T_over_mu_K']/base['T_over_mu_K']-1,
            transport_energy_before=thermal(old),transport_energy_after=thermal(pre),
            entropy_proxy_ratio=ratio))
    return rows

def main():
    ref = original()
    old = extract(Path('master.log').read_text(),1)
    summary = json.loads(Path('epochs.json').read_text())["original"]
    delta = compare(summary,old)
    for r in delta:
        assert abs(r['relative']['a'])<1e-12
    out = summarize("HLLC2",ref,old,ref)
    assert all(r['velocity_difference_kms']==0 and r['T_difference_fraction']==0 for r in out)
    report = dict(original_vs_replay=delta,scope="Eulerian gas and K=P/rho^(5/3). The ratio across transport can include advection. No valid HLLC2 endpoint at 280.")
    if sys.argv[1]=='pair':
        current = extract(Path('sonic/rank_0.log').read_text(),1)
        changes = compare(old,current)
        assert all(abs(r['relative']['a'])<1e-10 for r in changes)
        report['sonic_vs_replay'] = changes
        new = summarize("LLF9",read_sonic(),current,ref)
        tracked = json.loads(Path("sonic/tracked.json").read_text())["history"]
        for r in new:
            s = tracked[str(r["step"])]
            np.testing.assert_allclose(r['transport_energy_after'],s["transported"]["internal"],rtol=1e-10,atol=0)
        out.extend(new)
    with open('cell.csv','x') as f:
        writer = csv.DictWriter(f,fieldnames=list(out[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(out)
    Path('comparison.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    main()
