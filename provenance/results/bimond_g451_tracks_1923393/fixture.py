"""Synthetic input with three populated harmonics, no cosmological data."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import h5py
import numpy as np
import verify_music_modes as vm
import music_tracks as tr
from test_chart_fft import bind
from chart_particles import particles, vertex_fields

vm.mp.mp.dps = 45
box, mass = map(float, vm.units())
waves = np.array([[1,0,0], [-3,4,1], [0,0,8]], np.int32)
rows = 1054
wave = np.resize(waves, (rows,3))
angles = np.linspace(.1, 4., rows)
run = dict(start=float(vm.START), end=float(vm.END), mass_per_sector_mpc_minus2=mass,
           vacuum=0., box_mpc=box, mesh=32, cosmological_normalization=False)
original = tr.integrate
# Keep the input file dimensions. The empty rows supply no forcing.
def three(lib, settings, xyz, initial, analytic, steps):
    assert not np.any(initial[3:]) and not np.any(analytic[3:])
    out = original(lib, settings, xyz[:3], initial[:3], analytic[:3], steps)
    return tuple(np.pad(a, [(0,rows-3)]+[(0,0)]*(a.ndim-1)) for a in out)

with TemporaryDirectory() as tmp:
    path = Path(tmp)
    (path/"comparison.json").write_text(json.dumps(run))
    state = np.zeros((rows,4))
    for sector in ("common", "relative"):
        y, ref = np.zeros_like(state), np.zeros_like(state)
        for i, shell in enumerate(np.sum(waves**2, axis=1)):
            y[i], ref[i] = vm.basis(int(shell), sector=="relative")[:2]
        state += ref
        np.savez(path/(sector+".npz"), xyz=wave, phase=angles, shells=np.arange(3),
                 initial=y, analytic=ref, final=ref)
    _, project, _, _ = bind()
    grid = np.empty((32,32,32,2,10))
    assert project(run["end"],run["end"],mass,0.,box,32,rows,wave,angles,1,state,grid)==0
    amp = 1.e-4 / np.max(abs(grid[...,0]))
    x, v, _ = particles(vertex_fields(grid),amp)
    (path/"input.json").write_text(json.dumps(dict(amplitude=amp,linear_test_only=True,
                                                   transfer_scale_factor=run["end"])))
    d = path/"output_00001"
    d.mkdir()
    with h5py.File(d/"data_00001.h5", "w") as f:
        f.create_group("header").attrs.update(nstep_coarse=0,aexp=1.,boxlen=1.)
        p = f.create_group("particles")
        p["identity"] = np.arange(1,2*32**3+1)[::-1]
        p["ptypep"] = np.repeat([30,1],32**3)
        for j in range(3):
            p[f"x_{j+1}"] = ((x[...,j]-.5)+.5).ravel()[::-1]
            p[f"v_{j+1}"] = v[...,j].ravel()[::-1]
    with patch.object(tr, "integrate", three):
        result = tr.run_check(path, path)
        result["populated_modes"] = 3
        result["synthetic"] = True
        print(json.dumps(result, indent=2, allow_nan=False))
