"""Reconstruct terminal internal energy from each synchronized AMR descent."""
import csv
import json
import math
from pathlib import Path
import struct
import sys

ref = Path('provenance/results/g480_pfix_run_1763411/zoom')
mh,kb,rhoc = 1.66e-24,1.38062e-16,1.88e-29


def table(path,cols,rows):
    with open(path,'w') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow(cols.split())
        out.writerows(rows)


def endpoints(src,n):
    report = json.loads((src/'audit.json').read_text())
    with (src/'pressure.csv').open() as f:
        records = list(csv.DictReader(f))
    with Path('header.bin').open('rb') as f:
        m,nx,ny,nz,dx,x,y,z,a0,om,ol,h0,ob,last = struct.unpack('<4i9fi',f.read(56))
    assert m==last==48 and (nx,ny,nz)==(256,)*3 and abs(a0-.01)<1e-8
    unit_mass = om*rhoc*(h0/100)**2*(nx*dx*3.08e24)**3
    config = (src/'effective.nml').read_text()
    for line in ['gamma=1.666666666666667d0','T2_star=0.','jeans_ncells=0.','sink=.false.',
                 'cooling=.true.','isothermal=.false.','delayed_cooling=.false.','rt=.false.']:
        assert config.splitlines().count('  '+line)==1,line
    assert len(report['steps'])==len(report['main'])==n
    pairs = list(zip(report['thermal']['calls'],records,strict=True))
    for c,p in pairs:
        assert (c['step'],c['level'],c['leaf_updates'],c['aexp'])==(
            int(p['step']),int(p['level']),int(p['leaves']),float(p['aexp']))
        assert int(p['nonpositive_after'])==c['nonfinite_cells']==0
    for k,step in enumerate(report['steps']):
        assert step['step']==k
        a = step['aexp']
        cells = {int(i):count for i,count in step['leaf_counts'].items()}
        use = [(c,p) for c,p in pairs if c['step']==k and math.isclose(c['aexp'],a,rel_tol=1e-13)]
        assert [c['level'] for c,p in use]==sorted(cells,reverse=True)
        assert all(cells[c['level']]==c['leaf_updates'] for c,p in use)
        assert math.fsum(v/8**i for i,v in cells.items())==1
        unit_energy = unit_mass*(nx*dx*h0*1e5/a)**2
        assert all(math.isclose(c['energy_unit_erg'],unit_energy,rel_tol=2e-6) for c,p in use)
        assert math.isclose(step['gas'],ob/om,rel_tol=1e-7)
        state = []
        for c,p in use:
            before,added,removed,after = [float(p[key+'_erg']) for key in ('before','added','removed','after')]
            thermal = c['committed_energy_code']*c['energy_unit_erg']
            assert abs(after-before-added+removed)<1e-8*(float(p['abs_before_erg'])+added+removed)
            assert math.isfinite(after+thermal) and after+thermal>0
            state.append((before,added-removed,thermal,after+thermal))
        raw,fix,heat,total = map(math.fsum,zip(*state))
        t2 = total*(2/3)*mh/(kb*step['gas']*unit_mass)
        main = float(report['main'][k][-1])
        assert float(f'{total/unit_energy:.2e}')==main,(k,total/unit_energy,main)
        yield [k,a,1/a-1,len(cells),raw,fix,heat,total,total/unit_energy,main,
               total/unit_energy/main-1,t2,fix/total]


def interval_work(src,width):
    with (src/'pressure.csv').open() as f:
        rows = list(csv.DictReader(f))
    for k in range(4):
        group = [r for r in rows if int(r['step'])//width==k]
        assert sum(int(r['level'])==8 for r in group)==width
        yield math.fsum(float(r['added_erg'])+float(r['removed_erg']) for r in group)


def change(b,h,q):
    # Signed successive differences expose nonmonotonic trends.
    d1,d2 = h-b,q-h
    return [b,h,q,d1,d2,abs(d2/d1) if d1 else None]


def main():
    assert change(4,2,3)==[4,2,3,-2,1,.5] and change(1,1,2)[-1] is None
    data = list(endpoints(ref,12))
    columns = 'step aexp redshift levels raw_erg pressure_erg thermal_erg internal_erg internal_code printed_eint relative_to_printed T_over_mu_K pressure_over_internal'
    table('base.csv',columns,data)
    if len(sys.argv)>=2:
        other = list(endpoints(Path(sys.argv[1]),8))
        table('half.csv',columns,other)
        paired = []
        for b,h in zip(data[:4],other[1::2],strict=True):
            assert abs(b[1]/h[1]-1)<2e-5
            paired.append([b[0],b[1],h[1],b[11],h[11],h[11]/b[11]-1,b[12],h[12]])
        table('pairs.csv','interval a_base a_half T2_base T2_half relative_T2 final_pressure_fraction_base final_pressure_fraction_half',paired)
    if len(sys.argv)==3:
        fine = list(endpoints(Path(sys.argv[2]),16))
        table('quarter.csv',columns,fine)
        work = [list(interval_work(path,width)) for path,width in
                zip((ref,Path(sys.argv[1]),Path(sys.argv[2])),(1,2,4),strict=True)]
        series = []
        for i,(b,h,q) in enumerate(zip(data[:4],other[1::2],fine[3::4],strict=True)):
            assert abs(q[1]/b[1]-1)<2e-5 and abs(h[1]/q[1]-1)<2e-5
            for name,values in [('T_over_mu_K',(b[11],h[11],q[11])),
                                ('gross_pressure_erg',[r[i] for r in work])]:
                series.append([i,b[1],h[1],q[1],name,*change(*values)])
        table('comparison.csv','interval a_base a_half a_quarter quantity base half quarter half_minus_base quarter_minus_half absolute_change_ratio',series)


if __name__=='__main__':
    main()
