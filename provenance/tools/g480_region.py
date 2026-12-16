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
    assert audit['main'] == replay['main'][:n]
    rows = [line.split()[1:] for line in log.splitlines() if line.strip().startswith('RAR_REGION_V1 ')]
    assert len(rows) == 2*n
    for k, endpoint in enumerate(endpoints(Path.cwd(), n)):
        step = audit['steps'][k]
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
    source = {1:'g480_origin_run_1763567',2:'g480_half_1763537',4:'g480_quarter_1763623'}[width]
    assert deck(width) == (ref/source/'zoom/effective.nml').read_text()
    # Equal masses with specific energies 1 and 3 in equal volumes.
    assert moments([2,1,2,4,0,2,10,4,4,0],3) == [6,3,1]
    run(mode == 'test',width)
    if mode == 'run':
        table('region.csv','step a region leaves volume mass internal kinetic tracer energy2 rho2 tagged_energy '
              'T2_K std_T2_K clumping mass_fraction all_tracer_T2_K box_energy_relative_error',
              analyze(4*width))
