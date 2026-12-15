"""Reconstruct the conservative and auxiliary L8 updates at six fixed positions."""
import csv
import itertools
import json
import math
from pathlib import Path
import sys
from collections import Counter

STAGES = ('entry', 'before_local', 'local', 'after_exchange')


def numbers(fields, size):
    values = tuple(map(float, fields))
    if len(values) != size or not all(map(math.isfinite, values)):
        raise ValueError('invalid record')
    return values


def energy(u):
    if u[0] <= 0:
        raise ValueError('nonpositive density')
    return u[4] - 0.5*u[0]*sum((p/u[0])**2 for p in u[1:4])


def update(pre, faces):
    u = list(pre[3:])
    dual = pre[1]
    terms = []
    for axis in range(1, 4):
        left, right = faces[axis, 0], faces[axis, 1]
        for i in range(18):
            u[i] += left[i] - right[i]
        dual += left[-1] - right[-1]
        terms.extend([left[-1], -right[-1]])
    return u, dual, sum(max(t, 0.) for t in terms), sum(max(-t, 0.) for t in terms)


def onset(values):
    return next((s for s, v in zip(STAGES, values) if v <= 0), 'none')


def audit(root, site, target, trace):
    ident = None
    records = {}
    for stage in ('entry', 'stencil', 'faces'):
        rows = [r.split() for r in (root/f'site_{site}_{stage}.txt').read_text().splitlines()]
        head = tuple(map(int, rows[0][1:]))
        assert rows[0][0] == 'RAR_SITE12_'+stage and len(head) == 9
        assert head[0] == site and head[-1] == 0 and head[5:8] == target
        if ident is None:
            ident = head
        assert head == ident
        records[stage] = numbers(rows[1], 21), rows[2:]
    assert trace[:4] == ident[1:5]
    entry, old = records['entry']
    before, grid = records['stencil']
    pre, flux = records['faces']
    assert before == pre and entry[0] == pre[0] > 0
    assert len(old) == 1 and numbers(old[0], 18) == entry[3:]
    dx, gamma, smallr, smallc = numbers(grid[0], 4)
    assert dx > 0 and abs(gamma-5/3) < 1.e-12 and smallr > 0 and smallc > 0
    region = {}
    for row in grid[1:]:
        i, j, k, refined = map(int, row[:4])
        assert (i,j,k) not in region and refined in (0,1)
        region[i,j,k] = refined, numbers(row[4:], 21)
    assert set(region) == set(itertools.product(range(-1, 5), repeat=3))
    centre = tuple(1+((ident[4]-1) >> d & 1) for d in range(3))
    assert not region[centre][0]
    neighbours = [v for key, v in region.items() if sum(abs(i-j) for i,j in zip(centre,key)) == 1]
    assert len(neighbours) == 6
    faces = {}
    for row in flux:
        key = tuple(map(int, row[:2]))
        assert key not in faces
        faces[key] = numbers(row[2:], 20)
    assert set(faces) == set(itertools.product(range(1,4), range(2)))
    local, local_dual, incoming, outgoing = update(pre, faces)
    density, total, kinetic, eint, dual = trace[4:]
    e = energy(entry[3:]), energy(pre[3:]), energy(local), eint
    a = entry[1], pre[1], local_dual, dual
    return dict(site=site, rank=ident[1], x=target[0]/512, y=target[1]/512, z=target[2]/512,
                dt=pre[0], dx=dx, refined_faces=sum(flag for flag,_ in neighbours),
                centre_e=energy(region[centre][1]), min_neighbour_e=min(energy(u) for _,u in neighbours),
                first_e=onset(e), first_dual=onset(a), dual_in=incoming, dual_out=outgoing,
                dual_change_before_local=pre[1]-entry[1], dual_change_local=local_dual-pre[1],
                dual_exchange_residual=dual-local_dual, e_exchange_residual=eint-e[2],
                density_exchange_residual=density-local[0], total_exchange_residual=total-local[4],
                **{'e_'+s:v for s,v in zip(STAGES, e)}, **{'dual_'+s:v for s,v in zip(STAGES, a)})


def main(root):
    with open('targets.csv') as f:
        targets = [tuple(512*float(r[k]) for k in 'xyz') for r in csv.DictReader(f)]
    trace = {}
    for path in root.glob('trace12_*.txt'):
        for line in path.read_text().splitlines()[1:]:
            fields = line.split()
            if fields[4] == '1':
                key = tuple(512*x for x in numbers(fields[5:8], 3))
                assert key not in trace
                trace[key] = tuple(map(int, fields[:4])) + numbers(fields[8:13], 5)
    assert len(trace) == len(targets) == 6 and set(trace) == set(targets)
    cells = [audit(root, i, t, trace[t]) for i,t in enumerate(targets, 1)]
    with open('flux.csv', 'x') as f:
        w = csv.DictWriter(f, fieldnames=cells[0], lineterminator='\n')
        w.writeheader()
        w.writerows(cells)
    summary = json.loads(Path('summary.json').read_text())
    assert summary['rank_minima_and_counts_reproduced'] and not summary['physics_approved']
    result = {k:Counter(c[k] for c in cells) for k in ('first_e','first_dual','refined_faces')}
    result['max_abs_residuals'] = {k:max(abs(c[k]) for c in cells) for k in cells[0] if k.endswith('_residual')}
    result['physics_approved'] = False
    Path('flux.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')


def smoke():
    pre = [1, 2, 0, 1, 0, 0, 0, 2] + [0]*13
    faces = {k:[0.]*20 for k in itertools.product(range(1,4), range(2))}
    faces[1,0][-1] = .25
    faces[2,1][-1] = 1.5
    faces[3,0][-1] = -1.
    faces[2,1][4] = 3.
    u, a, inc, out = update(pre, faces)
    assert (energy(u), a, inc, out) == (-1., -.25, .25, 2.5)
    assert onset((2, 2, a, a)) == 'local'
    assert onset((1, 1, 1, -1)) == 'after_exchange'
    assert onset((-1, 1, 1, 1)) == 'entry'
    assert onset((1, 0, 1, 1)) == 'before_local'
    # A full synthetic octant with one refined neighbour exercises the text formats.
    import tempfile
    with tempfile.TemporaryDirectory(dir='.') as tmp:
        root = Path(tmp)
        def row(seq):
            return ' '.join(map(str, seq))+'\n'
        def put(phase, data):
            (root/f'site_1_{phase}.txt').write_text('RAR_SITE12_'+phase+
                ' 1 2 3 4 8 1 3 5 0\n'+row(pre)+data)
        put('entry', row(pre[3:]))
        put('stencil', row([1/256,5/3,1e-10,1e-5])+''.join(
            row([i,j,k,int((i,j,k)==(1,2,2)),*pre[3:],0,0,0])
            for i,j,k in itertools.product(range(-1,5), repeat=3)))
        items = [row([*key,*value]) for key,value in faces.items()]
        put('faces', ''.join(items))
        args = root, 1, (1,3,5), (2,3,4,8,1,-1,0,-1,-.25)
        result = audit(*args)
        assert result['refined_faces']==1 and result['first_dual']=='local'
        assert result['first_e']=='local' and result['e_exchange_residual']==0
        put('faces', ''.join(items[:-1]+[items[0]]))
        try:
            audit(*args)
        except AssertionError:
            pass
        else:
            raise RuntimeError('accepted duplicate face')
    print('FLUX_SIGN_AND_RECORD_TESTS_PASSED')


if __name__ == '__main__':
    smoke()
    if len(sys.argv) == 2:
        main(Path(sys.argv[1]))
