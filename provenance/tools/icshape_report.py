"""Check the radial transfer of IC 5152 morphology changes without selecting on velocities."""
from pathlib import Path
import sys
import numpy as np
from lvhis_na import read,save
from icpair import distance

def values(data,law,age):
    rows = [v for v in data if v['law']==law and int(v['myr'])==age and v['modes'] in ('initial','full')]
    assert len(rows)==24
    np.testing.assert_array_equal([int(v['m']) for v in rows],[1,2,3,4]*6)
    np.testing.assert_array_equal([float(v['arcsec']) for v in rows],np.repeat([88,168,248,104,184,264],4))
    def z(k):
        return np.array([complex(float(v[k+'_c']),float(v[k+'_s'])) for v in rows]).reshape(6,4)
    return z('obs'),z('pred')

def joint(case,t,law):
    rows = [v for v in case if v['law']==law and int(v['myr'])==t and v['modes']=='full' and v['beam']=='LVHIS']
    assert [int(v['mid']) for v in rows]==[168,184]
    return dict(x=float(rows[0]['mean_kms']),y=float(rows[1]['mean_kms']))

def main(dirs):
    histories,folds,scores = [],[],[]
    for i,folder in enumerate(dirs):
        case = read(folder/'response.csv')
        meta = dict(idx=i,**{k:case[0][k] for k in ('origin','ml','spacing','pattern','reservoir')})
        table = read(folder/'harmonics.csv')
        source = read(folder/'metrics.csv')
        obs,start = values(table,'initial',0)
        blocks = len(table)//96
        assert blocks in (6,12) and len(table)==24+96*blocks
        for law in ('q','h'):
            changes = []
            for t in range(10,10*blocks+1,10):
                measured,model = values(table,law,t)
                np.testing.assert_array_equal(measured,obs)
                changes.append(model-start)
            for label,cols in [('odd',[0,2]),('even',[1,3]),('all',[0,1,2,3])]:
                y = (obs-start)[:,cols]
                p = np.stack(changes)[:,:,cols]
                # A block has both adjacent radii in the same radial zone.
                err = (abs(p-y)**2).sum(axis=2).reshape(blocks,2,3).sum(axis=1)
                base = (abs(y)**2).sum(axis=1).reshape(2,3).sum(axis=0)
                direct = np.sqrt(err.sum(1)/base.sum())
                target = [float(v['error']) for v in source if v['law']==law and v['modes']=='full' and v['group']==label]
                np.testing.assert_allclose(direct,target,atol=1e-12)
                optimal = int(np.argmin(direct))
                key = dict(**meta,law=law,group=label)
                for k,x in enumerate(direct):
                    histories.append(dict(**key,myr=(k+1)*10,error=x,amplitude=np.linalg.norm(p[k])/np.linalg.norm(y)))
                loss = 0.
                for j in range(3):
                    train = err.sum(1)-err[:,j]
                    k = int(np.argmin(train))
                    loss += err[k,j]
                    folds.append(dict(**key,hold=j,age=10*(k+1),
                                      train=np.sqrt(train[k]/(base.sum()-base[j])),
                                      held=np.sqrt(err[k,j]/base[j])))
                # The match is chosen entirely by brightness before looking up any simulated bend.
                t = 10*(optimal+1)
                scores.append(dict(**key,age=t,best=direct[optimal],held=np.sqrt(loss/base.sum()),
                                   **joint(case,t,law)))
    assert len(scores)==72
    save('ages.csv',scores)
    save('folds.csv',folds)
    save('history.csv',histories)
    for group in ('all','odd','even'):
        pair = []
        for law in ('q','h'):
            rs = [r for r in scores if r['group']==group and r['law']==law]
            assert len(rs)==12
            print(group,law,'age',[r['age'] for r in rs])
            for name in ('best','held'):
                v = np.array([r[name] for r in rs])
                print(name,(v<1).sum(),v.min(),np.median(v),v.max())
            pair.append(np.array([[r['x'],r['y']] for r in rs]))
        print(group,'joint_distance',distance(*pair))
    for law in ('q','h'):
        for mode in ('all','odd','even'):
            v = [r for r in folds if r['law']==law and r['group']==mode]
            print(law,mode,'held zones improved',sum(r['held']<1 for r in v),'of',len(v))

if __name__=='__main__':
    main(list(map(Path,sys.argv[1:])))
