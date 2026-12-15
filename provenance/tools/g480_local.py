"""Compare L11 with restricted L12 z49 fields in parent-defined regions."""
from pathlib import Path
import json
import sys
import numpy as np
from g480_pair import field, metrics, FIELDS
from rar_dwarf_rank import write


def compare(x, y, z):
    # x and y are L11 samples and restricted L12. z is the full L12
    # data in groups of eight equal-volume children of each L11 cell.
    a, b = x-x.mean(), y-y.mean()
    raw = metrics(x,y)
    local = metrics(a,b)
    internal = z-y[...,None]
    child_power = np.mean(internal**2)
    # Exact variance decomposition checks the averaging and normalisation.
    np.testing.assert_allclose(np.mean((z-x[...,None])**2),
                               child_power+np.mean((y-x)**2),rtol=1e-10,atol=1e-25)
    return dict(raw_corr=raw['correlation'],raw_rel=raw['relative_rms'],
                local_corr=local['correlation'],local_rel=local['relative_rms'],
                bulk_change_in_sigma=raw['mean_change']/x.std(),
                subcell_in_sigma=np.sqrt(child_power)/x.std())


def run(base,labels):
    paths = [base/'initial_conditions'/s for s in ('dmo_g480_l11_1758457','dmo_g480_l12_1758504')]
    ref = json.loads((paths[1]/'pair.json').read_text())
    assert ref['registered']
    with np.load(labels) as f:
        cells,v,i = (f[k] for k in ('xyz','virial_votes','inner_votes'))
    assert cells.shape==(2930,3) and v.shape==i.shape==(2930,)
    assert np.all((i>=0)&(i<=v)&(v<=5))
    masks = dict(all=v>=0,virial_all=v==5,virial_any=v>0,inner_any=i>0,outside=v==0)
    shifts = []
    for p in paths:
        np.testing.assert_array_equal(np.loadtxt(p/'points.txt'),(cells+.5)/256)
        shifts.append(np.array(json.loads((p/'audit.json').read_text())['shift_xyz']))
    rows = []
    for name in FIELDS:
        x = field(paths[0],shifts[0],cells,11,name)
        z = field(paths[1],shifts[1],cells,12,name).reshape(-1,8,2,8,2,8,2)
        z = z.transpose(0,1,3,5,2,4,6).reshape(-1,8,8,8,8)
        y = z.mean(axis=-1)
        for region,take in masks.items():
            assert take.sum()>1
            stats = compare(x[take],y[take],z[take])
            if region=='all':
                expected = ref['fields'][name]['raw']
                np.testing.assert_allclose([stats['raw_corr'],stats['raw_rel']],
                                           [expected['correlation'],expected['relative_rms']],rtol=1e-9)
            rows.append(dict(field=name,region=region,parents=int(take.sum()),**stats))
    assert len(rows)==35
    write(Path('fields.csv'),rows)


if __name__=='__main__':
    run(Path(sys.argv[1]),Path(sys.argv[2]))
