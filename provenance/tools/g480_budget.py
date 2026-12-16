"""Split matched T/mu differences using cumulative signed source increments."""
import csv
import json
import math
from pathlib import Path
import sys

from g480_temp import endpoints, ref, table


def budget(root, count, width):
    report = json.loads((root/'audit.json').read_text())
    with (root/'pressure.csv').open() as f:
        entries = list(zip(report['thermal']['calls'],csv.DictReader(f),strict=True))
    states = list(endpoints(root,count))
    for epoch in range(1,5):
        k = width*epoch-1
        end = states[k]
        # Use the endpoint conversion, so each earlier energy is first
        # expressed in supercomoving units using its own time and level.
        conversion = end[11]/end[8]
        parts = [[],[],[],[]]
        for c,r in entries:
            if c['step']>k:
                continue
            unit = c['energy_unit_erg']
            assert math.isclose(unit*c['aexp']**2,end[7]/end[8]*end[1]**2,rel_tol=2e-6)
            assert math.isclose(abs(c['heating_rhs_code'])+abs(c['cooling_rhs_code']),
                                float(r['gross_thermal_erg'])/unit,rel_tol=5e-11)
            signed = (float(r['added_erg'])-float(r['removed_erg']))/unit
            parts[int(c['level']!=8)].append(signed)
            parts[2].append(c['committed_energy_code'])
            if c['step']==k and math.isclose(c['aexp'],end[1],rel_tol=1e-13):
                parts[3].append(signed)
        base, fine, heat, last = [math.fsum(x)*conversion for x in parts]
        assert math.isclose(last,end[11]*end[12],rel_tol=3e-6,abs_tol=1e-11)
        rest = end[11]-base-fine-heat
        yield [epoch,width,end[1],end[11],base,fine,heat,rest,last]


def differences(left,right):
    for x,y in zip(left,right,strict=True):
        assert x[0]==y[0] and x[1]*2==y[1] and abs(x[2]/y[2]-1)<2e-5
        delta,b,f,h,r,last = [v-u for u,v in zip(x[3:],y[3:],strict=True)]
        assert abs(delta-math.fsum((b,f,h,r)))<1e-10
        yield [x[0],x[1],y[1],delta,b,f,h,r,last,(b+f)/delta if delta else None]


if __name__=='__main__':
    assert __debug__ and len(sys.argv) in (2,3)
    sources = [ref]+[Path(x) for x in sys.argv[1:]]
    series = [list(budget(src,n,w)) for src,n,w in zip(sources,[12,8,16],[1,2,4])]
    table('budget.csv','epoch subdivision a T2_K pressure_L8_K pressure_fine_K thermal_K remainder_K terminal_pressure_K',
          [r for rows in series for r in rows])
    table('offsets.csv','epoch from_div to_div dT2_K dpressure_L8_K dpressure_fine_K dthermal_K dremainder_K dterminal_pressure_K signed_ratio',
          [r for left,right in zip(series,series[1:]) for r in differences(left,right)])
