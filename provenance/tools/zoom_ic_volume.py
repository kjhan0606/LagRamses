"""Initial CDM deformation on lattice cubes wholly inside a traced zoom region."""
from hashlib import sha256
from itertools import permutations, product
from pathlib import Path
import re
import struct
import sys

import numpy as np

from lcdm_g434_trace_density import grid
from rar_dwarf_rank import write


CORNERS = np.array(list(product(range(2), repeat=3)))


def edge_index(axis, corner):
    # The two coordinates perpendicular to the directed edge label it.
    j, k = [a for a in range(3) if a != axis]
    return 2*corner[j]+corner[k]


def triplet(edges):
    return 16*edges[0]+4*edges[1]+edges[2]


def tetrahedra():
    # Each of the four body diagonals admits six coordinate paths.
    for first in CORNERS[:4]:
        for order in permutations(range(3)):
            corner = first.copy()
            edges = [None]*3
            for axis in order:
                edges[axis] = edge_index(axis, corner)
                corner[axis] ^= 1
            yield triplet(edges)


TETS = list(tetrahedra())
VERTICES = [triplet([edge_index(i, c) for i in range(3)]) for c in CORNERS]


def determinants(delta):
    """Input is (8,3,N) in xyz corner order, in finest-cell units."""
    edges = []
    for i, bit in enumerate((4,2,1)):
        idx = np.flatnonzero(CORNERS[:,i]==0)
        v = delta[idx+bit]-delta[idx]
        v[:,i] += 1
        edges.append(v)
    a, b, c = edges
    # Each trilinear derivative is a convex average of its four parallel
    # directed edges. A determinant lies in the hull of all 64 triples.
    normal = np.cross(b[:,None], c[None,:], axis=2)
    return np.einsum('ain,bcin->abcn', a, normal).reshape(64,-1)


def regression():
    assert len(set(TETS))==24 and len(set(VERTICES))==8
    q = CORNERS.astype(float)
    for transform in (np.eye(3), np.diag([-1.,2.,3.]), np.diag([0.,2.,1.]),
                      np.array([[1.,.6,-2.],[.1,2.,3.],[.75,.4,1.]])):
        delta = q@transform.T-q+[14.,-8.,3.]
        np.testing.assert_allclose(determinants(delta[:,:,None]), np.linalg.det(transform), atol=1.e-13)
    # Independent volume ratios from vertex differences, including reflected paths.
    delta = np.random.default_rng(434).normal(size=(8,3,9))
    values = determinants(delta)
    t = 0
    for first in CORNERS[:4]:
        for order in permutations(range(3)):
            path = np.vstack([first,first+np.cumsum((1-2*first)*np.eye(3,dtype=int)[list(order)],axis=0)])
            v = path@[4,2,1]
            x = q[v,:,None] + delta[v]
            actual = np.linalg.det(np.moveaxis(x[1:]-x[0],-1,0))/np.linalg.det(path[1:]-path[0])
            np.testing.assert_allclose(values[TETS[t]],actual,rtol=1.e-12,atol=1.e-12)
            t += 1
    print('Translation, reflection, collapse and shear verified. All 24 tetrahedra match direct volumes.')


def measure(root, group, z, level):
    text = (root/'music.log').read_text()
    found, = re.findall(r'Domain will be shifted by \(\s*(-?\d+),\s*(-?\d+),\s*(-?\d+)\)', text)
    shift = np.array(found, dtype=int)
    points = np.loadtxt(root/('g434/points.txt' if group==434 else 'points.txt'))
    nblocks = {434:2196, 973:989, 1059:810}[group]
    assert points.shape==(nblocks,3) and ((points>=0)&(points<1)).all()
    cells = (points*256).astype(int)
    np.testing.assert_array_equal(points,(cells+.5)/256)
    assert len(np.unique(cells,axis=0))==len(cells)
    side, width = 2**level, 2**(level-8)
    base = root/'ics/level_008/ic_deltab'
    with base.open('rb') as stream:
        header = struct.unpack('<i3i9fi',stream.read(56))
    box = 256*header[4]*(header[11]/100.)
    np.testing.assert_allclose(box,25.,rtol=1.e-6)
    folder = root/f'ics/level_{level:03d}'
    mask, origin = grid(folder/'ic_refmap', z, level)
    fields = []
    for axis in 'xyz':
        raw, offset = grid(folder/('ic_posc'+axis), z, level)
        np.testing.assert_array_equal(origin,offset)
        assert raw.shape==mask.shape
        fields.append(raw)
    start = ((cells+shift)%256)*width-origin
    assert (start>=0).all() and (start+width<=mask.shape[::-1]).all()
    # Crop to the traced region. Include cubes crossing parent block boundaries.
    lo, hi = start.min(0), start.max(0)+width
    trace = np.zeros(tuple((hi-lo)[::-1]),dtype=bool)
    for pos in start:
        trace[tuple(slice(i,i+width) for i in (pos-lo)[::-1])] = True
    assert trace.sum()==nblocks*width**3
    crop = tuple(slice(a,b) for a,b in zip(lo[::-1],hi[::-1]))
    assert np.all(mask[crop][trace]==1)
    interior = np.ones(np.array(trace.shape)-1,dtype=bool)
    for corner in CORNERS:
        interior &= trace[tuple(slice(i,i+s) for i,s in zip(corner[::-1],interior.shape))]
    count = int(interior.sum())
    assert nblocks*(width-1)**3 <= count < nblocks*width**3
    digest = sha256(np.asarray([*shift,*origin,*lo,*hi,level], dtype='<i8').tobytes())
    digest.update(np.packbits(interior).tobytes())
    minima = np.empty(count)
    tet_min, vertex_min, maximum = np.inf, np.inf, -np.inf
    uncertain = negative = zero = inverted = vertex_nonpositive = 0
    index = 0
    for slab in range(0,len(interior),8):
        zyx = np.array(np.nonzero(interior[slab:slab+8]))
        zyx[0] += slab
        for j in range(0,zyx.shape[1],32768):
            coords = zyx[::-1,j:j+32768]+lo[:,None]
            # Use the slab reader's binary32 normalized displacement. Differences
            # use the local unwrapped coordinates, including near a periodic edge.
            lookup = tuple((coords[None,:,:]+CORNERS[:,:,None]).transpose(1,0,2)[::-1])
            delta = np.stack([(v[lookup].astype(float)/box).astype(np.float32) for v in fields],axis=1)
            values = determinants(delta.astype(float)*side)
            assert np.isfinite(values).all()
            bound = values.min(axis=0)
            tets, vertices = values[TETS], values[VERTICES]
            minima[index:index+len(bound)] = bound
            index += len(bound)
            maximum = max(maximum,values.max())
            tet_min = min(tet_min,tets.min())
            vertex_min = min(vertex_min,vertices.min())
            uncertain += int((bound<=0).sum())
            negative += int((tets<0).sum())
            zero += int((tets==0).sum())
            inverted += int((tets.min(0)<0).sum())
            vertex_nonpositive += int((vertices.min(0)<=0).sum())
    assert index==count and max(inverted,vertex_nonpositive)<=uncertain
    return dict(group=group,z=z,level=level,blocks=nblocks,cubes=count,
                simplexes=24*count,negative_simplexes=negative,zero_simplexes=zero,
                cubes_with_inversion=inverted,cubes_nonpositive_vertex=vertex_nonpositive,
                cubes_nonpositive_lower_bound=uncertain,min_simplex=tet_min,min_vertex=vertex_min,
                min_bound=minima.min(),q01_bound=np.quantile(minima,.01),
                median_bound=np.median(minima),max_bound=maximum,
                registered_domain_sha256=digest.hexdigest())


if __name__=='__main__':
    regression()
    group = int(sys.argv[1])
    epochs = {434:[49,99],973:[99],1059:[99]}[group]
    rows = [measure(Path(root),group,z,11 if group==1059 else 12)
            for root,z in zip(sys.argv[2:],epochs,strict=True)]
    assert len({row['registered_domain_sha256'] for row in rows})==1
    write(Path('products/volume.csv'),rows)
    for row in rows:
        print(row)
