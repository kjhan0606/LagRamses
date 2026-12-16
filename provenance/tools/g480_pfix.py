"""Join leaf pressure changes to cooling calls and require unchanged evolution."""
import csv
import json
from pathlib import Path
import math
from lcdm_g434_stellar_start import thermal_difference


def run():
    ref = Path(__file__).resolve().parents[1]/'results/g480_twelve_1763185/zoom'
    assert Path('effective.nml').read_bytes()==(ref/'effective.nml').read_bytes()
    control = json.loads((ref/'audit.json').read_text())
    new = json.loads(Path('audit.json').read_text())
    for key in ('main','proper_Myr','initial_density'):
        assert new[key]==control[key],key
    for x,y in zip(new['steps'],control['steps'],strict=True):
        assert all(x[k]==y[k] for k in x if k!='energy')
    calls = new['thermal']['calls']
    relative = thermal_difference(calls,control['thermal']['calls'])
    summary = pressure(Path('run.log').read_text(),calls,relative)
    assert summary[0][2]==863524766


def pressure(log,calls,relative=None):
    records = [s.split() for s in log.splitlines()
               if s.strip().startswith('RAR_PRESSURE_V1')]
    rows = []
    for r,c in zip(records,calls,strict=True):
        assert len(r)==14 and r[0]=='RAR_PRESSURE_V1'
        k,i = map(int,r[1:3])
        assert (k,i,float(r[3]))==(c['step'],c['level'],c['time_code'])
        count,changed,neg0,neg1,bad = map(int,r[4:9])
        assert count==c['leaf_updates'] and bad==0 and 0<=changed<=count
        assert 0<=neg0<=count and 0<=neg1<=count
        pos,minus,before,after,scale = map(float,r[9:])
        assert all(math.isfinite(v) for v in (pos,minus,before,after,scale))
        assert min(pos,minus,scale)>=0 and (changed==0)==(pos+minus==0)
        assert abs(after-before-pos+minus)<=1e-8*(scale+pos+minus)
        u = c['energy_unit_erg']
        rows.append([k,i,c['aexp'],count,changed,neg0,neg1,u*pos,u*minus,
                     u*before,u*after,u*scale,u*(c['heating_rhs_code']+c['cooling_rhs_code'])])
    summary = []
    for label in ['all','refined',*sorted({r[1] for r in rows})]:
        group = [r for r in rows if label=='all' or r[1]==label or (label=='refined' and r[1]>8)]
        n,m,p,q = [sum(r[j] for r in group) for j in range(3,7)]
        a,b,s,g = [math.fsum(r[j] for r in group) for j in (7,8,11,12)]
        summary.append([label,len(group),n,m,m/n,p,q,a,b,(a+b)/s,(a+b)/g,relative])
    with open('pressure.csv','w') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow('step level aexp leaves changed nonpositive_before nonpositive_after added_erg removed_erg before_erg after_erg abs_before_erg gross_thermal_erg'.split())
        writer.writerows(rows)
    with open('pressure_summary.csv','w') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow('level calls leaves changed fraction nonpositive_before nonpositive_after added_erg removed_erg gross_over_abs_before gross_over_thermal replay_difference'.split())
        writer.writerows(summary)
    assert summary[0][6]==0,'Review nonpositive internal energy after correction'
    return summary


if __name__=='__main__':
    run()
