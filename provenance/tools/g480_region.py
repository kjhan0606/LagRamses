"""Check synchronized leaf moments against independent energy and mass receipts."""
import json
import math
from pathlib import Path
import sys

from g480_half import deck, ref, run
from g480_temp import endpoints, table
from lcdm_g434_stellar_history import census


def moments(row, factor):
    cells, volume, mass, energy, kin, tag, e2, rho2, tagged, invalid = row
    assert all(map(math.isfinite, row)) and invalid == 0
    assert cells > 0 and int(cells) == cells and min(volume, mass, energy) > 0
    mean = energy / mass
    variance = e2 / mass - mean**2
    clumping = volume*rho2/mass**2
    assert variance >= -1e-10*mean**2 and clumping >= 1-1e-10 and kin >= 0
    return [factor*mean, factor*math.sqrt(max(0, variance)), clumping]


def analyze(n):
    log = Path('run.log').read_text()
    chunks = census(log, n, expected_particles=30465513)
    audit = json.loads(Path('audit.json').read_text())
    replay = json.loads(Path('replay.json').read_text())
    if n==32:
        # No prior integration at this step size. Check all 16 matched epochs.
        assert len(replay['steps'])==16
        for a,b in zip(audit['steps'][1::2],replay['steps'],strict=True):
            assert abs(a['aexp']/b['aexp']-1)<2e-5
            assert math.isclose(a['gas'],b['gas'],rel_tol=1e-8)
    else:
        assert audit['main'] == replay['main'][:n]
    rows = [line.split()[1:] for line in log.splitlines() if line.strip().startswith('RAR_REGION_V1 ')]
    assert len(rows) == 2*n
    for k, endpoint in enumerate(endpoints(Path.cwd(), n)):
        step = audit['steps'][k]
        if n!=32:
            previous = replay['steps'][k]
            assert all(step[key] == previous[key] for key in ('step','aexp','leaf_counts'))
        group = []
        for zone, record in enumerate(rows[2*k:2*k+2], 1):
            assert list(map(int,record[:2])) == [k, zone] and len(record) == 13
            assert math.isclose(float(record[2]),step['aexp'],rel_tol=1e-13)
            group.append(list(map(float,record[3:])))
        total = list(map(math.fsum,zip(*group)))
        inv = chunks[k][-1]
        assert total[0] == sum(step['leaf_counts'].values()) and total[1] == 1
        for got, expected in [(total[2],step['gas']), (total[5],inv[20]), (total[3]+total[4],inv[7])]:
            assert math.isclose(got,expected,rel_tol=2e-9), (k,got,expected)
        assert math.isclose(total[3],endpoint[8],rel_tol=2e-6), (k,total[3],endpoint[8])
        factor = endpoint[11]*step['gas']/endpoint[8]
        for label, row in zip(('outside','marked','box'),group+[total]):
            yield [k, step['aexp'],label,*row[:9],*moments(row,factor),
                   row[2]/total[2],factor*total[8]/total[5],total[3]/endpoint[8]-1]


if __name__ == '__main__':
    mode, width = sys.argv[1], int(sys.argv[2])
    assert mode in ('test','run') and __debug__
    source = {1:'g480_origin_run_1763567',2:'g480_half_1763537',4:'g480_quarter_1763623'}[min(width,4)]
    earlier = (ref/source/'zoom/effective.nml').read_text()
    if width==8:
        assert earlier==deck(4)
        lines = deck(8).splitlines()
        changes = [b.strip() for a,b in zip(earlier.splitlines(),lines,strict=True) if a!=b]
        assert len(changes)==2 and changes[0]=='nstepmax=32'
        assert changes[1].startswith('aexp_step_limit=')
        cap = float(changes[1].split('=')[1].replace('d','e'))
        assert abs((1-cap/2)**8-.95)<1e-14 and '  nremap=40' in lines
    else:
        assert deck(width)==earlier
    # Equal masses with specific energies 1 and 3 in equal volumes.
    assert moments([2,1,2,4,0,2,10,4,4,0],3) == [6,3,1]
    run(mode == 'test',width)
    if mode == 'run':
        table('region.csv','step a region leaves volume mass internal kinetic tracer energy2 rho2 tagged_energy '
              'T2_K std_T2_K clumping mass_fraction all_tracer_T2_K box_energy_relative_error',
              analyze(4*width))
