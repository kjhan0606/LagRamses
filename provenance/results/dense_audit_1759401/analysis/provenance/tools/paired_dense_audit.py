"""Separate transfer replacement from spatial refinement at matched scale factors."""
import json
from pathlib import Path
import sys
import numpy as np

from paired_mesh_audit import TARGETS, evaluate, shift
from paired_sonic import write_table
from paired_growth import norm


def compare(root, last):
    if last not in (5,6):
        raise ValueError('Require two or three pairs of grids')
    states, fields, rows, changes = {}, {}, [], []
    for lev in range(4,last+1):
        current=root/str(lev)
        prior=Path((current/'prior.txt').read_text().strip())
        for key,folder in [('archive',prior),('dense',current)]:
            for branch in ('newtonian','qumond','lcdm'):
                if key=='dense' and branch=='lcdm':
                    continue
                n,dt=(60,'native') if branch=='lcdm' else (68,'0.02')
                print(lev,key,branch,flush=True)
                label=key+'_'+branch
                state,clock,f=evaluate(folder/branch,lev,branch,branch,n,dt,9,rows)
                for row in rows[-len(TARGETS):]:
                    row['case']=label
                states[str(lev)+'_'+label]=state
                fields[lev,key,branch]=f
                if branch=='lcdm':
                    continue
                if (lev,key,branch)==(4,'archive','newtonian'):
                    common=clock
                np.testing.assert_allclose(clock,common,rtol=2.e-12,atol=0.)
                if branch=='newtonian':
                    same_grid=clock
                else:
                    np.testing.assert_array_equal(clock,same_grid)
                if branch=='qumond':
                    for band in f[49.]:
                        np.testing.assert_array_equal(f[49.][band],fields[lev,key,'newtonian'][49.][band])
                if lev>4:
                    seed=f[49.]['0_7']
                    ref=fields[4,key,branch][49.]['0_7']
                    state['seed_change']=norm(seed-ref)/norm(ref)
                    if state['seed_change']>1e-6:
                        raise ValueError('Different initialization across resolutions')
    for epoch in TARGETS:
        for band in fields[4,'archive','qumond'][49.]:
            def response(lev,key):
                q=fields[lev,key,'qumond'][epoch][band]
                n=fields[lev,key,'newtonian'][epoch][band]
                return q-n
            for lev in range(4,last+1):
                x,y=[response(lev,key) for key in ('archive','dense')]
                changes.append(dict(z=epoch,band=band,base=2**lev,comparison='change_seed',
                                    **shift(x,y)))
                if lev>4:
                    for key in ('archive','dense'):
                        changes.append(dict(z=epoch,band=band,base=2**lev,comparison='refine_'+key,
                                            **shift(response(lev-1,key),response(lev,key))))
    write_table('growth.csv',rows)
    write_table('responses.csv',changes)
    Path('audit.json').write_text(json.dumps(states,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    compare(Path(sys.argv[1]),int(sys.argv[2]))
