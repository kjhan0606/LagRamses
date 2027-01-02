"""Conditional Courant step counts from redshift one to zero for G451."""
import csv
import json
from math import sqrt, isclose, ceil
from pathlib import Path


def integral(m, k, v, n=4096):
    # Composite Simpson integration of dz/E(z) from 0 to 1.
    def inv(i):
        x = 1 + i/n
        return 1/sqrt(m*x**3 + k*x**2 + v)
    return (inv(0)+inv(n)+sum((4 if i%2 else 2)*inv(i) for i in range(1,n)))/(3*n)


def rows():
    assert isclose(integral(1,0,0),2*(1-1/sqrt(2)),rel_tol=1e-12)
    assert integral(0,0,1) == 1
    times = {'l':json.loads(Path('live.json').read_text())['l']['windows']['12']['seconds_per_update'],
             'q':json.loads(Path('rates.json').read_text())['z24']['q']['rates']['12']['step_s']}
    for model, seconds in times.items():
        deck = {line.strip() for line in Path(model+'.nml').read_text().splitlines()}
        assert {'nsubcycle=13*1','levelmax=20','rar_birth_level=20','courant_factor=0.4'} <= deck
        keys = {'unit_l','unit_t','boxlen','aexp','omega_m','omega_k','omega_l'}
        info = {}
        for line in Path(model+'.info').read_text().splitlines():
            name, _, val = line.partition('=')
            if name.strip() in keys:
                info[name.strip()] = float(val)
        assert info.keys() == keys and info['boxlen'] == 1
        # Physical peculiar speed unit is H0 L / a.
        scale = info['aexp']*info['unit_l']/info['unit_t']/1e5
        assert isclose(scale,2500,rel_tol=1e-6)
        background = [info['omega_'+i] for i in 'mkl']
        I = integral(*background)
        assert isclose(I,integral(*background,n=2048),rel_tol=1e-11)
        for level in (13,16,18,20):
            per_speed = 2**level*I/(.4*scale)
            for speed in (30,100,300):
                steps = ceil(per_speed*speed)
                yield dict(model=model,level=level,signal_kms=speed,cfl_steps=steps,
                           measured_seconds=seconds,conditional_days=steps*seconds/86400,
                           max_signal_for_1024_kms=1024/per_speed,
                           min_segments_1024=ceil(steps/1024))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    table = list(rows())
    with Path('cost.csv').open('x') as f:
        writer = csv.DictWriter(f, fieldnames=table[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(table)
