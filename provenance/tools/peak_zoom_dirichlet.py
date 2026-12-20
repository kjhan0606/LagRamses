"""Split peculiar gravity on a fully covered L14 patch with a measured boundary."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.fft import dstn

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from peak_density_growth import snapshot
from peak_eint_gate import reject_negative_internal_energy
from peak_paired_shells import target, vertex
from ramses_snapshot_units import physical_units, M_PER_KPC

DX = 2.**-14


def interior(a, n=1):
    return a[..., n:-n, n:-n, n:-n]


def lap(p):
    return sum(np.moveaxis(np.diff(np.moveaxis(p, i, 0), n=2, axis=0)[:, 1:-1, 1:-1], 0, i)
               for i in range(3))


def force(p, order=2):
    """Minus gradient in mesh units, always drop the outer two layers."""
    def diff(axis, k):
        v = np.moveaxis(p, axis, 0)
        delta = v[2-k:len(p)-2-k, 2:-2, 2:-2] - v[2+k:len(p)-2+k, 2:-2, 2:-2]
        return np.moveaxis(delta, 0, axis)
    if order == 2:
        return np.array([diff(i, 1)/2 for i in range(3)])
    assert order == 4
    return np.array([(8*diff(i, 1)-diff(i, 2))/12 for i in range(3)])


def solve(source):
    # Unit mesh spacing. The padded layer contains the zero boundary values.
    n = len(source)
    assert source.shape == (n,)*3
    lam = -4*np.sin(np.pi*np.arange(1, n+1)/(2*(n+1)))**2
    spectrum = lam[:, None, None]+lam[None, :, None]+lam[None, None, :]
    transform = lambda x: dstn(x, type=1, norm="ortho")
    p = np.pad(transform(transform(source)/spectrum), 1)
    assert np.linalg.norm(lap(p)-source) < 2e-10*np.linalg.norm(source)
    return p


def test():
    x, y, z = np.indices((20,)*3)-9.5
    tide = 2*x*y + 3*z + x*x-y*y
    p = (x*x+y*y+z*z)/6 + tide
    np.testing.assert_allclose(lap(p), 1., atol=1e-11)
    np.testing.assert_allclose(force(p), force(p, 4), atol=1e-12)
    u = np.pad(np.random.default_rng(7).normal(size=(18,)*3), 1)
    np.testing.assert_allclose(solve(lap(u+tide)), u, atol=2e-12)


def gravity(path, centre):
    result = np.full((4, 128, 128, 128), np.nan)
    with h5py.File(path) as h:
        attrs = h["header"].attrs
        a, box, h0, om, ob = [attrs[k].item() for k in ("aexp","boxlen_ini","h0","omega_m","omega_b")]
        units = physical_units(path, a, box, h0, om)
        g, f = h["amr/level_14"], h["gravity/level_14"]
        parent = grid_parent_coordinates(np.column_stack([g[f"xg_{i}"][:] for i in (1,2,3)]),14)
        for start in range(0, len(parent), 65536):
            sl = slice(8*start, 8*(start+65536))
            idx = np.flatnonzero(g["son_flag"][sl] == 0)
            pos = 2*parent[start+idx//8]+CHILD_BITS[idx%8]-centre+64
            ok = ((pos >= 0) & (pos < 128)).all(axis=1)
            if not ok.any():
                continue
            where = tuple(pos[ok].T)
            assert np.isnan(result[0][where]).all()
            for field, name in zip(result, ("phi", "f_1", "f_2", "f_3")):
                field[where] = f[name][sl][idx[ok]]
    assert np.isfinite(result).all()
    scale = units.box_kpc*M_PER_KPC/units.time_seconds**2
    return result[0]*scale/DX, result[1:]*scale, 1.5*a*ob*scale*DX, units.box_kpc*DX


def centre_field(f):
    return f-f.mean(axis=1, keepdims=True)


def rms(v):
    return np.linalg.norm(v)/np.sqrt(v.shape[-1])


def analyse(p, gbar, native, half):
    # phi is in acceleration units after dividing by one mesh spacing.
    p, gbar, native = [interior(v, 64-half) if half < 64 else v for v in (p, gbar, native)]
    source = lap(p)
    local = solve(source)
    bar = solve(interior(gbar))
    fixed = force(p)
    measured = interior(native, 2)
    variations = lambda f: centre_field(f.reshape(3, -1))
    result = dict(gradient_relative_errors={
        order: rms(variations(force(p, order)-measured))/rms(variations(measured))
        for order in (2, 4)}, source_gas_relative_error=np.linalg.norm(source-interior(gbar))/np.linalg.norm(interior(gbar)),
        apertures={})
    boundary = force(p-local)
    baryons = force(bar)
    residual = force(local-bar)
    axis = np.arange(2-half, half-2)+.5
    r2 = axis[:,None,None]**2+axis[None,:,None]**2+axis[None,None,:]**2
    for radius in (4, 8, 16, 32, 40):
        mask = r2 < radius**2
        assert not mask[0].any()
        total, gas, other, edge, direct = [
            centre_field(v[:, mask]) for v in (fixed, baryons, residual, boundary, measured)]
        assert rms(total-gas-other-edge) < 1e-9*rms(total)
        projection = lambda v: (total*v).sum()/(total**2).sum()
        area = 4*np.pi*(3*mask.sum()/(4*np.pi))**(2/3)
        result["apertures"][radius] = dict(cells=int(mask.sum()), rms_ms2=rms(total),
            native_rms_ms2=rms(direct), boundary_rms_ms2=rms(edge),
            gas_projection=projection(gas), residual_projection=projection(other),
            boundary_projection=projection(edge), inward_ms2=interior(source)[mask].sum()/area,
            gas_inward_ms2=interior(gbar, 2)[mask].sum()/area)
    return result


def main(site, mode):
    test()
    reference = json.loads(Path("reference.json").read_text())
    centre = vertex(site)
    np.testing.assert_array_equal(centre, reference["centre_l14"])
    assert reference["site"] == site and reference["cdm"]["fixed_inside_clear"]
    step, epoch = {"early": (8, target), "late": (160, .011699877790578905),
                   "320": (320, .01387312356273937)}[mode]
    result = dict(site=site, aexp=epoch, centre=centre.tolist(), models={})
    for m in "nql":
        root = Path(site, m)
        reject_negative_internal_energy((root/f"rank_{i}.log").read_text()
                                        for i in range(8 if m == "l" else 16))
        k = {8: 1, 160: 2 if m == "q" else 1, 320: {"q": 3, "n": 2, "l": 1}[m]}[step]
        from peak_density_growth import snapshot_number
        k = snapshot_number(site, m, step, k)
        a, delta = snapshot(m, k, step, root=root, centre=centre)
        np.testing.assert_allclose(a, epoch, rtol=1e-10, atol=0)
        p, native, factor, dx = gravity(root/f"output_{k:05d}"/f"data_{k:05d}.h5", centre)
        np.testing.assert_allclose(dx, result.setdefault("cell_kpc", dx), rtol=1e-10, atol=0)
        data = result["models"][m] = {h: analyse(p, factor*delta, native, h) for h in (48,64)}
        for r, row in data[64]["apertures"].items():
            for key in ("rms_ms2", "inward_ms2", "gas_inward_ms2"):
                np.testing.assert_allclose(row[key], data[48]["apertures"][r][key], rtol=1e-11, atol=0)
    return result


if __name__ == "__main__":
    print(json.dumps(main(*sys.argv[1:]), indent=2, allow_nan=False))
