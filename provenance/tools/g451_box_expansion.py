"""Place the same four-cell sphere at every base-grid centre of G451.

The result describes a volume in one periodic realization. Neighbouring
apertures share gas. No calculation uses the counts as independent trials.
"""
from pathlib import Path
import json

import numpy as np
from scipy.fft import rfftn, irfftn

from g451_expansion import (SHAPE, check, dilation, evolved_grid, initial_grid,
                            measure, read, regions)


RADIUS = 4
OFFSETS = np.mgrid[-4:5, -4:5, -4:5].reshape(3, -1).T
OFFSETS = OFFSETS[(OFFSETS**2).sum(axis=1) <= RADIUS**2]
COUNT = len(OFFSETS)
assert COUNT == 257


def census(data, dx, hubble, *, offsets=OFFSETS):
    """Return mean density over cosmic and d ln R_rms / d ln a for all centres."""
    density = data[0]
    shape = density.shape
    assert offsets.ndim == 2 and offsets.shape[1] == 3
    assert min(shape) > 2*np.abs(offsets).max() and data.shape == (4,*shape)
    count = len(offsets)
    assert np.isfinite(data).all() and density.min() > 0 and min(dx, hubble)>0

    def kernel(weights):
        # Convolution samples f(centre - i). Put positive offsets at -i.
        array = np.zeros(shape)
        array[tuple(-offsets.T)] = weights
        return rfftn(array)

    def convolve(f, g):
        return irfftn(f*g, s=shape, overwrite_x=True)

    window = kernel(1.)
    rho = rfftn(density)
    m = convolve(rho, window)
    np.testing.assert_allclose(m.mean()/count, density.mean(), rtol=2.e-13, atol=0)
    assert m.min()>0
    inertia = convolve(rho,kernel((offsets**2).sum(axis=1)))
    flow = np.zeros(shape)
    for velocity, component in zip(data[1:], offsets.T):
        axis = kernel(component)
        first = convolve(rho,axis)
        momentum = rfftn(density*velocity)
        # Central spatial second moment and mixed position-velocity moment.
        inertia -= first**2/m
        flow += convolve(momentum,axis) - first*convolve(momentum,window)/m
    assert inertia.min()>0 and np.isfinite(flow).all()
    return m/count, 1+flow/(hubble*dx*inertia)


def direct(data, dx, hubble, centre):
    ids = (OFFSETS+centre) % data.shape[1:]
    cells = data[(slice(None), *ids.T)].T
    rate = dilation(dx*OFFSETS, cells[:,1:], cells[:,0], hubble)
    return [cells[:,0].mean(), rate["proper_over_H"]]


def selftest():
    check()
    rng = np.random.default_rng(451)
    shape = (13,15,14)
    data = rng.normal(size=(4,*shape))
    data[0] = np.exp(data[0])
    density, rate = census(data, .4, .2)
    # Every centre, including all wraps of an asymmetric, odd-sized grid.
    for xyz in np.ndindex(shape):
        np.testing.assert_allclose([density[xyz],rate[xyz]],
                                   direct(data,.4,.2,xyz),atol=2.e-12,rtol=0)
    for position, velocity in zip(OFFSETS, -2*OFFSETS+np.cross(OFFSETS,[1,2,3])+50.):
        data[(slice(1,4), *position)] = velocity
    np.testing.assert_allclose(census(data,1.,1.)[1][0,0,0], -1., atol=1.e-12,rtol=0)


def map_stats(values):
    return dict(minimum=float(values.min()), mean=float(values.mean()),
                maximum=float(values.max()), std=float(values.std()))


def detail(fields, anchors):
    density, rate = fields
    return {key: dict(density=float(density[tuple(xyz)]), D=float(rate[tuple(xyz)]),
                      denser=int(np.count_nonzero(density > density[tuple(xyz)])),
                      smaller_D=int(np.count_nonzero(rate < rate[tuple(xyz)])))
            for key, xyz in anchors.items()}


def spatial_r(x, y):
    """Pearson correlation of the continuous maps, with equal volume weights."""
    a, b = x-x.mean(), y-y.mean()
    return float(np.vdot(a,b)/np.sqrt(np.vdot(a,a)*np.vdot(b,b)))


def compare(left, right):
    a, b = left
    c, d = right
    return dict(density_r=spatial_r(a,c), D_r=spatial_r(b,d),
                left_smaller_D=int(np.count_nonzero(b<d)),
                opposite_sides_of_H=int(np.count_nonzero((b<1)!=(d<1))),
                both_slower_and_dense=int(np.count_nonzero((a>1)&(b<1)&(c>1)&(d<1))))


def check_reference(value,reference):
    if isinstance(value,dict):
        for key,entry in value.items():
            check_reference(entry,reference[key])
    else:
        np.testing.assert_allclose(value,reference,rtol=1.e-11,atol=1.e-13)


def analyse(data, dx, hubble, reference, anchors, sites):
    # Equality with all previously archived fixed apertures after extracting
    # the common grid reader. Independent direct sums test the FFT result.
    original = measure(data,sites,dx,hubble)
    check_reference(original,reference)
    return measure_box(data, dx, hubble, reference, anchors)


def measure_box(data, dx, hubble, reference, anchors):
    """Check the all-centre census against direct sums and both fixed sites."""
    fields = census(data, dx, hubble)
    density, rate = fields
    peaks = {name: list(map(int,np.unravel_index(index, SHAPE))) for name,index in
             (("densest",density.argmax()),("slowest",rate.argmin()))}
    controls = dict(anchors, **peaks, origin=[0,0,0], edge=[255,255,255])
    for key,xyz in controls.items():
        value = [density[tuple(xyz)],rate[tuple(xyz)]]
        np.testing.assert_allclose(value,direct(data,dx,hubble,xyz),atol=2.e-12,rtol=0)
        if key in ("g451","q_parent"):
            site = reference["sites"][key+"_4"]
            np.testing.assert_allclose(value,[site["mean_over_cosmic"],site["proper_over_H"]],
                                       atol=2.e-12,rtol=0)
    record = dict(redshift=reference["redshift"], radius_kpc=RADIUS*dx, H_kms_kpc=hubble,
                  density=map_stats(density), D=map_stats(rate),
                  contracting=int(np.count_nonzero(rate<0)),
                  slower_and_dense=int(np.count_nonzero((rate<1)&(density>1))),
                  density_D_r=spatial_r(density,rate),
                  extrema=peaks, at_extrema=detail(fields,peaks))
    return fields, record


def main():
    selftest()
    centres,sites = regions()
    reference = read("expansion.json")
    assert reference["centres"] == centres
    anchors = dict(centres)
    history = read("region_history.json")
    history["step621"] = read("report.json")
    coverage = read("coverage.json")
    epochs = {}
    initial = {}
    for stage,l,q in [("seed",None,None)]+[line.split() for line in
                                           Path("snapshots.txt").read_text().splitlines()]:
        maps, records = {}, {}
        for m,path in (("l",l),("q",q)):
            if path=="q_only":
                assert stage=="step621" and m=="l"
                continue
            if stage=="seed":
                a,data,dx,hubble = initial_grid(m,sites)
            else:
                a,data,dx,hubble = evolved_grid(Path(path),m,coverage[stage][m],
                                                history[stage]["models"][m])
            ref = reference["epochs"][stage][m]
            assert a == ref["aexp"]
            maps[m],records[m] = analyse(data,dx,hubble,ref,anchors,sites)
            del data
            if stage=="seed":
                initial[m] = maps[m]
                for key,xyz in records[m]["extrema"].items():
                    anchors["seed_"+m+"_"+key] = xyz
            else:
                records[m]["initial_D_r"] = spatial_r(initial[m][1],maps[m][1])
                records[m]["initial_density_r"] = spatial_r(initial[m][0],maps[m][0])
            print(stage,m,records[m]["D"],records[m]["contracting"],flush=True)
        assert stage not in epochs and set(maps)==set(reference["epochs"][stage])
        for m, pair in maps.items():
            records[m]["anchors"] = detail(pair,anchors)
        if set(maps)=={"q","l"}:
            np.testing.assert_allclose(records["q"]["redshift"],records["l"]["redshift"],
                                       atol=1.e-9,rtol=0)
            records["paired"] = compare(maps["l"],maps["q"])
        epochs[stage] = records
    assert list(epochs)==["seed","epoch","resume","extend","step621"]
    output = dict(radius=RADIUS, cells=COUNT, centres=int(np.prod(SHAPE)),
                  anchor_xyz=anchors,epochs=epochs)
    Path("census.json").write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
