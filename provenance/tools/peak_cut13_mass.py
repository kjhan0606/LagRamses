"""Separate catalogue and assignment changes in matched CDM apertures."""
import json
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from peak_particle_phase import read, centres, direct, deposit, sample

radii = (4, 8, 16)
assert len(centres) == 343 and abs(centres).max() + max(radii) + 2 <= 68
old = json.loads(Path('phase.json').read_text())['results']['1.0']
data = {}
for level, spacing in [(13, 2), (14, 1)]:
    x, mass, scale = read(f'l{level}', level)
    assert len(x) == {13:343765, 14:2753981}[level]
    tree = cKDTree(x)
    offset = np.full(3, .5)
    grid = deposit(x, mass, spacing, offset)
    for r in radii:
        raw = direct(x, mass, r, tree)
        mesh = sample(grid, spacing, offset, r)
        assert np.isfinite([raw, mesh]).all() and raw.std() > 0
        data[level,r] = raw, mesh
        if level == 14:
            ref = old[str(r)]
            np.testing.assert_allclose([raw.std(), (mesh-raw).std()/raw.std()],
                                       [ref['direct_std'], ref['native_offset_error']], rtol=1e-9, atol=0)
    del grid, tree, x, mass

report = {}
with open('apertures.csv','x') as f:
    print('ix,iy,iz,radius,direct13,mesh13,direct14,mesh14',file=f)
    for r in radii:
        a, b = data[13,r]
        c, d = data[14,r]
        for pos, values in zip(centres, zip(a,b,c,d), strict=True):
            print(*pos, r, *values, sep=',',file=f)
        cat = a-c
        assign = (b-a)-(d-c)
        total = b-d
        np.testing.assert_allclose(cat+assign,total,atol=1e-15,rtol=0)
        def relative(z):
            return z.std()/c.std()
        def projection(z):
            return np.mean((z-z.mean())*(total-total.mean()))/total.var()
        np.testing.assert_allclose(projection(cat)+projection(assign),1,atol=1e-12,rtol=0)
        report[r] = dict(direct14_std=c.std(), catalogue=relative(cat),
                         assignment=relative(assign), total=relative(total),
                         coarse_assignment=relative(b-a), fine_assignment=relative(d-c),
                         catalogue_projection=projection(cat), assignment_projection=projection(assign),
                         direct_mean_shift=cat.mean(), mesh_mean_shift=total.mean(),
                         direct_sign_matches=int((a*c>0).sum()))
print(json.dumps(report,allow_nan=False,indent=2))
