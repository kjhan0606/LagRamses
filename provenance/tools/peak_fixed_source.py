"""Cross the two evolved gas fields with two force prescriptions on the same periodic grid."""
from pathlib import Path
import csv
import runpy
import numpy as np
from g434_matched_density import snapshot_density
from peak_uniform_force import forces

state = runpy.run_path(str(Path(__file__).with_name('peak_epoch_sites.py')))
l,lb,q,qb,unit,ref,sites = (state[k] for k in ('l','lb','q','qb','unit','ref','sites'))
gas,meta = snapshot_density(Path('data.h5'))
rhs = (gas-gas.mean())*(1.5*meta['omega_m']*meta['aexp']*meta['gas_mass_code'])
check,ql,en,eq = forces(rhs,ref['a0_code'])
assert np.linalg.norm(check-lb)<1e-10*np.linalg.norm(lb)
del gas,rhs,check
# LCDM particles are held fixed when substituting gas. This diagnostic
# combines density contrasts in acceleration units without adding a mean.
lq = (l-lb)+qb
def dot(a,b):
    return (a*b).sum(axis=0).mean(axis=-1)
def norm(x):
    return np.sqrt(dot(x,x))

columns = 'selection radius n evolved_ratio same_l_gas_ratio same_q_gas_ratio same_l_cos same_q_cos force_share gas_share force_share_l_path force_share_q_path interaction_over_gap'.split()
with open('cross.tsv','x') as out:
    writer = csv.writer(out,delimiter='\t',lineterminator='\n')
    writer.writerow(columns)
    for radius in (2,4):
        off = np.indices((2*radius+1,)*3).reshape(3,-1)-radius
        off = off[:,(off**2).sum(0)<=radius**2]
        for name,xyz in sites.items():
            records=[]
            for first in range(0,len(xyz),256):
                idx = (slice(None),)+tuple((xyz[first:first+256].T[:,:,None]+off[:,None,:])%256)
                def local(field):
                    g = field[idx]*unit
                    return g-g.mean(axis=2,keepdims=True)
                a,b,c,d = map(local,(l,ql,lq,q))
                gap = d-a
                force = .5*((b-a)+(d-c))
                source = .5*((c-a)+(d-b))
                ss = dot(gap,gap)
                assert np.all(ss>0)
                np.testing.assert_allclose(force+source,gap,atol=1e-25,rtol=1e-11)
                records.append(np.column_stack([norm(d)/norm(a),norm(b)/norm(a),norm(d)/norm(c),
                    dot(b,a)/(norm(b)*norm(a)),dot(d,c)/(norm(d)*norm(c)),
                    dot(force,gap)/ss,dot(source,gap)/ss,dot(b-a,gap)/ss,dot(d-c,gap)/ss,
                    norm((b-a)-(d-c))/np.sqrt(ss)]))
            table=np.vstack(records)
            assert np.isfinite(table).all()
            np.testing.assert_allclose(table[:,5]+table[:,6],1,rtol=1e-11)
            np.testing.assert_allclose(table[:,5],table[:,7:9].mean(axis=1),atol=1e-12)
            writer.writerow([name,radius,len(table),*np.median(table,axis=0)])
            np.save(f'{name}_{radius}.npy',table,allow_pickle=False)
Path('residuals.txt').write_text(f'Newtonian {en:.15g}\nQUMOND {eq:.15g}\n')
