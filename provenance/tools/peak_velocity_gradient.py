"""Resolve velocity increments into a constant gradient and spatial fluctuations."""
import numpy as np


def split(v, step):
    size = v.shape[1]
    assert v.shape == (3, size, size, size) and 0 < 2*step < size
    means = np.zeros((3,3))
    total = residual = curvature = 0.
    for axis in range(3):
        u = np.moveaxis(v, axis+1, 1)
        delta = u[:,step:] - u[:,:-step]
        means[:,axis] = delta.mean(axis=(1,2,3))
        total += np.sum(delta**2)
        curvature += np.sum((delta[:,step:] - delta[:,:-step])**2)
        delta -= means[:,axis,None,None,None]
        residual += np.sum(delta**2)
    count = 3*(size-step)*size**2
    total /= count
    residual /= count
    curvature /= 3*(size-2*step)*size**2
    trace = np.trace(means)/3
    shear = (means+means.T)/2 - trace*np.eye(3)
    rotation = (means-means.T)/2
    parts = dict(isotropic=trace**2, shear=np.sum(shear**2)/3,
                 rotation=np.sum(rotation**2)/3, varying=residual)
    np.testing.assert_allclose(sum(parts.values()),total,rtol=2e-12,atol=0)
    assert total > 0
    return dict(pairs=count, rms=np.sqrt(total), residual_rms=np.sqrt(residual),
                second_difference_rms=np.sqrt(curvature), signed_isotropic=trace,
                fractions={k:x/total for k,x in parts.items()})


def check():
    x,y,z = np.indices((16,)*3, dtype=float)
    for key,v in (("isotropic", [x,y,z]), ("shear",[y,x,z*0]), ("rotation",[-y,x,z*0])):
        r = split(3+np.array(v),2)
        assert r["fractions"][key] == 1 and r["second_difference_rms"] == 0
    quadratic = np.array([x*x,y*y,z*z])
    for step in (1,3):
        r = split(quadratic,step)
        np.testing.assert_allclose(r["second_difference_rms"],2*step**2)
        np.testing.assert_allclose(r["residual_rms"], 2*step*np.std(np.arange(16-step)))


def analyse(q,n,report):
    check()
    rows = {}
    for width in (64,128):
        start = (128-width)//2
        region = (slice(None),)+(slice(start,start+width),)*3
        a,b = q[region],n[region]
        rows[width] = {}
        for step in (1,4,16):
            fields = {key:split(v,step) for key,v in (("q",a),("n",b),("difference",a-b))}
            if width == 128:
                orig = report["evolved"][str(step)]
                diff = report["differential"][str(step)]
                for name,x in zip(("q","n","difference"),(orig["q_rms"],orig["reference_rms"],diff["q_rms"])):
                    np.testing.assert_allclose(fields[name]["rms"],x,rtol=1e-11,atol=0)
                    assert fields[name]["pairs"] == orig["pairs"]
            rows[width][step] = fields
    return rows
