"""Reconstruct the six stages of the L8 replay. Never approve a physics run."""
from collections import Counter
import csv
import json
import math
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

HEADER='# rank cell grid octant phase x y z density total kinetic internal dual threshold mask'
PAT=r'rank=\s*(\d+) godunov\+sync lev=\s*8 eint_min=\s*(\S+) neg=\s*(\d+)'
STAGES=('flux','gravity','pdv','commit','kick','cooling')


def diagnose(root,old):
    log=(root/'run.log').read_text()
    reports=re.findall(r'RAR_TRACE12_V1\s+(\d+)\s+(\d+)',log)
    counts={int(i):int(n) for i,n in reports}
    assert len(reports)==8 and set(counts)==set(range(1,9))
    cells=[]
    positions=set()
    for rank,n in sorted(counts.items()):
        lines=(root/f'trace12_{rank:04}.txt').read_text().splitlines()
        assert lines[0].strip()==HEADER and len(lines)==1+6*n
        ids=set()
        for k in range(n):
            states=[]
            for phase in range(1,7):
                fields=lines[k*6+phase].split()
                assert len(fields)==15
                i,cell,grid,octant,j=map(int,fields[:5])
                vals=list(map(float,fields[5:]))
                x,y,z,d,total,ke,e,dual,cut,mask=vals
                assert (i,j)==(rank,phase) and 1<=octant<=8 and min(cell,grid)>0
                assert all(map(math.isfinite,vals)) and d>0 and ke>=0 and cut>=0
                tol=64*math.ulp(max(abs(total),ke,abs(e)))
                assert abs(total-ke-e)<=tol
                identity=(cell,grid,octant,x,y,z,mask)
                if phase==1:
                    first=identity
                    assert cell not in ids and (x,y,z) not in positions
                    ids.add(cell)
                    positions.add((x,y,z))
                assert identity==first
                states.append((e,dual,cut,tol))
            energy,aux,threshold,eps=zip(*states)
            assert min(energy[3:])<=0
            branch='dual' if energy[2]<threshold[2] else 'conserved'
            if abs(energy[2]-threshold[2])<=eps[2]:
                branch='near_threshold'
            expected=aux[2] if branch=='dual' else energy[2]
            def onset(vec):
                return next((stage for stage,value in zip(STAGES,vec) if value<=0),'none')
            cells.append(dict(rank=rank,cell=cell,grid=grid,octant=octant,x=x,y=y,z=z,mask=mask,
                              first_nonpositive=onset(energy),first_dual_nonpositive=onset(aux[:3]),
                              branch=branch,dual_pdv=aux[2]-aux[1],threshold=threshold[2],
                              dual=aux[2],commit_consistent=branch!='near_threshold' and
                              abs(expected-energy[3])<=eps[2]+eps[3],
                              kick_change=energy[4]-energy[3],cooling_change=energy[5]-energy[4],
                              **dict(zip(STAGES,energy))))
    def summary(text):
        return sorted((int(i),int(n),float(e)) for i,e,n in re.findall(PAT,text))
    actual=[]
    # MPI stdout does not guarantee rank order.
    for i in sorted(counts):
        seq=[c['kick'] for c in cells if c['rank']==i and c['kick']<0]
        if seq:
            actual.append((i,len(seq),float(format(min(seq),'.3e'))))
    current=summary(log)
    original=summary(old)
    assert len(original)==4 and sum(r[1] for r in original)==6
    result=dict(physics_approved=False,selected=len(cells),original=original,replay=current,
                traced_kick=actual,rank_minima_and_counts_reproduced=original==current==actual,
                branches=dict(Counter(c['branch'] for c in cells)),
                commit_mismatch_or_ambiguous=sum(not c['commit_consistent'] for c in cells),
                nonpositive={s:sum(c[s]<=0 for c in cells) for s in STAGES})
    return result,cells


def smoke(old):
    with TemporaryDirectory(dir='.') as tmp:
        root=Path(tmp)
        lines=[old]
        for i in range(1,9):
            records=[HEADER]
            for rank,minimum,count in re.findall(PAT,old):
                if int(rank)!=i:
                    continue
                for k in range(int(count)):
                    val=float(minimum)/(k+1)
                    for j in range(1,7):
                        e=val if j in (4,5) else 1e-12
                        records.append(f'{i} {k+1} 1 {k+1} {j} {i/16} {k/16} 0 1 {1+e} 1 {e} {val} 1e-11 0')
            lines.append(f'RAR_TRACE12_V1 {i} {(len(records)-1)//6}')
            (root/f'trace12_{i:04}.txt').write_text('\n'.join(records)+'\n')
        # A replay can receive the same trace messages in another order.
        (root/'run.log').write_text('\n'.join([lines[0], *lines[:0:-1]]))
        result,cells=diagnose(root,old)
        assert result['rank_minima_and_counts_reproduced'] and result['branches']=={'dual':6}
        assert all(c['commit_consistent'] and c['first_nonpositive']=='commit' for c in cells)
        # An actual change to one minimum must not be hidden by sorting.
        modified = re.sub(PAT, lambda m: m[0].replace(m[2], '-1.000e-10'), old, count=1)
        mismatch, _ = diagnose(root, modified)
        assert not mismatch['rank_minima_and_counts_reproduced']
        p=root/'trace12_0001.txt'
        p.write_text(p.read_text().replace('1 1 1 1 2 ','1 1 1 1 3 ',1))
        try:
            diagnose(root,old)
        except AssertionError:
            return
        raise RuntimeError('malformed phase sequence accepted')


if __name__=='__main__':
    old=Path('original.txt').read_text()
    smoke(old)
    if len(sys.argv)>1:
        result,cells=diagnose(Path(sys.argv[1]),old)
        Path('summary.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
        with open('cells.csv','x') as f:
            if cells:
                writer=csv.DictWriter(f,fieldnames=cells[0],lineterminator='\n')
                writer.writeheader()
                writer.writerows(cells)
    print('TRACE_PARSER_TESTS_PASSED')
