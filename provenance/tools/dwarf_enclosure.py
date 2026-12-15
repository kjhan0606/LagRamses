"""Ellipsoid covering the padded corners of all traced parent cells."""
from itertools import product
import numpy as np
from scipy.spatial import ConvexHull


def corners(cells, pad, n=256, level=12):
    offsets = np.array(list(product((-1,1),repeat=3)))
    return ((cells[:,None,:]+.5+offsets*(.5+pad*n/2**level))/n).reshape(-1,3)


def enclose(cells, pad, n=256, level=12):
    pts = corners(cells,pad,n,level)
    hull = pts[ConvexHull(pts).vertices]
    q = np.column_stack((hull,np.ones(len(hull))))
    weights = np.ones(len(q))/len(q)
    for _ in range(5000):
        score = np.sum((q @ np.linalg.inv((q.T*weights)@q))*q,axis=1)
        j = score.argmax()
        s = score[j]
        if s<=4.004:
            break
        step = (s-4)/(4*(s-1))
        weights *= 1-step
        weights[j] += step
    center = weights@hull
    x = hull-center
    matrix = np.linalg.inv((x.T*weights)@x)/3
    delta = pts-center
    matrix /= np.max(np.sum((delta@matrix)*delta,axis=1))*1.00001
    assert np.linalg.eigvalsh(matrix).min()>0
    return center%1,matrix


def covered(cells, pad, center, matrix, n=256, level=12):
    d = corners(cells,pad,n,level)-center
    d -= np.rint(d)
    return np.max(np.sum((d@matrix)*d,axis=1).reshape(-1,8),axis=1)<=1
