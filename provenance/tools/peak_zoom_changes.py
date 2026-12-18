"""Join the frozen catalogue to fixed-site changes without reselecting peaks."""
import csv,json
from pathlib import Path
import numpy as np

def evaluate(rows,sites,changes,reference):
    seen={k:set() for k in sites}
    out={}
    pilot=[]
    for row in rows:
        key=row['sample_signs']
        group,signs=key.split('_')
        i=int(row['source_index'])
        assert 0<=i<len(sites[group]) and i not in seen[group]
        seen[group].add(i)
        assert sites[group][i].tolist()==[int(row['i'+a]) for a in 'xyz']
        assert ''.join('P' if float(row[m+'_per_myr'])>0 else 'M' for m in 'ql')==signs
        x=[float(changes[f'{group}_full_{m}'][i]) for m in 'qln']
        assert np.isfinite(x).all()
        block=out.setdefault(key,[])
        assert int(row['rank'])==len(block)+1
        if not block and group!='random':
            pilot.append([key,i,*x,x[0]-x[2]])
        block.append(x)
    assert len(pilot)==6
    for group in sites:
        assert seen[group]==set(range(len(sites[group])))
        allrows=np.vstack([v for k,v in out.items() if k.startswith(group+'_')])
        for j,m in enumerate('qln'):
            assert (allrows[:,j]>0).sum()==reference[group]['full'][m]['positive']
    summary={}
    for key,v in out.items():
        q,l,n=np.asarray(v).T
        summary[key]=dict(count=len(q),positive_qln=[int(sum(m>0)) for m in (q,l,n)],
            opposite_ql=int(sum(q*l<0)),opposite_qn=int(sum(q*n<0)),
            median_q_minus_n=float(np.median(q-n)),median_q_minus_l=float(np.median(q-l)))
    return pilot,summary

if __name__=='__main__':
    with open('catalog.tsv') as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    with open('pilot.tsv') as f:
        assert list(csv.DictReader(f,delimiter='\t'))==[r for r in rows if r['rank']=='1' and not r['sample_signs'].startswith('random')]
    ref=json.loads(Path('final.json').read_text())
    assert .020<=ref['aexp']<.021
    sites=dict(np.load('sites.npz',allow_pickle=False))
    changes=dict(np.load('changes.npz',allow_pickle=False))
    pilot,summary=evaluate(rows,sites,changes,ref)
    with open('pilot_changes.tsv','x') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow('sample_signs source_index change_q change_l change_n q_minus_n'.split())
        writer.writerows(pilot)
    print(json.dumps(dict(aexp=ref['aexp'],groups=summary),indent=2,allow_nan=False))
