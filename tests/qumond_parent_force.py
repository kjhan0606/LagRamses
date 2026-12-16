"""Compare first AMR accelerations with periodic finite-volume FFT solutions."""
import numpy as np
from scipy.fft import rfftn, irfftn


def uniform(density,p,a0):
    """Zero external field. Input is z,y,x. Return acceleration components x,y,z."""
    n = len(density)
    if (density.shape!=(n,n,n) or n%2 or not np.isfinite(density).all() or density.min()<=0
            or not np.isfinite([p,a0]).all() or p<=0 or a0<0):
        raise ValueError("Invalid periodic source")
    eig = -4*n*n*np.sin(np.pi*np.arange(n)/n)**2
    lap = eig[:,None,None]+eig[None,:,None]+eig[None,None,:n//2+1]
    lap[0,0,0] = 1.
    def solve(rhs):
        f = rfftn(rhs,workers=1)/lap
        f[0,0,0] = 0.
        return irfftn(f,workers=1)
    def grad(phi):
        return [(np.roll(phi,-1,i)-np.roll(phi,1,i))*(n/2) for i in range(3)]
    rhs = p*(density-density.mean())
    phi = solve(rhs)
    slopes = grad(phi)
    extra = np.zeros_like(phi)
    for i in range(3):
        normal = n*(np.roll(phi,-1,i)-phi)
        mag2 = normal**2
        for j in range(3):
            if i!=j:
                mag2 += (.5*(slopes[j]+np.roll(slopes[j],-1,i)))**2
        mag = np.sqrt(mag2)
        ratio = np.divide(a0,mag,out=np.zeros_like(mag),where=mag>0)
        flux = normal*2*ratio/(1+np.sqrt(1+4*ratio))
        extra += n*(flux-np.roll(flux,1,i))
    if abs(extra.sum())>1.e-12*np.abs(extra).sum():
        raise ValueError("Nonconservative face flux")
    return -np.stack(slopes[::-1],axis=-1),-np.stack(grad(solve(rhs+extra))[::-1],axis=-1)


def blocks(cube,m):
    n = len(cube)
    if n%m:
        raise ValueError("Unaligned grids")
    return cube.reshape(m,n//m,m,n//m,m,n//m,*cube.shape[3:]).mean(axis=(1,3,5))


def spectral_newtonian(source,p,cutoff=7,*,extra_sizes=()):
    """Continuum force of a band-limited density specified by cubic cell averages."""
    n = len(source)
    if (source.shape!=(n,n,n) or n%32 or not 0<cutoff<8 or not np.isfinite(p) or p<=0
            or not np.isfinite(source).all() or source.min()<=0):
        raise ValueError("Invalid band-limited density")
    # All retained modes fit strictly below Nyquist on the 16-cubed base.
    # A 32-cubed intermediate preserves the centre phase and cell integral.
    base = blocks(source,32)
    rho = rfftn(base-base.mean(),norm="forward",workers=1)
    k = np.arange(-cutoff,cutoff+1)
    z,y,x = np.meshgrid(k,k,k[cutoff:],indexing="ij")
    keep = (z*z+y*y+x*x<=cutoff**2)&(z*z+y*y+x*x>0)
    vectors = np.array([z[keep],y[keep],x[keep]])
    k2 = (vectors**2).sum(axis=0)
    def window(m):
        return np.prod(np.sinc(vectors/m),axis=0)*np.exp(1j*np.pi*vectors.sum(axis=0)/m)
    coeff = rho[tuple(vectors)]/window(32)

    def reconstruct(m,values):
        f = np.zeros((m,m,m//2+1),dtype=complex)
        f[tuple(vectors)] = values
        return irfftn(f,norm="forward",workers=1)

    np.testing.assert_allclose(reconstruct(32,coeff*window(32)),base-base.mean(),atol=2.e-14,rtol=1.e-11)
    # Check the full sampling grid too. Block averaging alone can hide aliases.
    np.testing.assert_allclose(reconstruct(n,coeff*window(n)),source-source.mean(),atol=2.e-14,rtol=1.e-11)
    result = {}
    for m in (16,32,*extra_sizes):
        if m not in (16,32,64,128,256):
            raise ValueError("Unsupported spectral sampling")
        phase = np.exp(1j*np.pi*vectors.sum(axis=0)/m)
        def vector(factor):
            return np.stack([reconstruct(m,1j*p*ki*coeff*factor/(2*np.pi*k2))
                             for ki in vectors[::-1]],axis=-1)
        result[m] = dict(center=vector(phase),average=vector(window(m)))
    np.testing.assert_allclose(blocks(result[32]["average"],16),result[16]["average"],
                               atol=2.e-15,rtol=1.e-11)
    return result


def longitudinal(vector):
    """Periodic Fourier projection, removing the mean and all Nyquist planes."""
    n = len(vector)
    if vector.shape!=(n,n,n,3) or n%2 or not np.isfinite(vector).all():
        raise ValueError("Invalid sampled vector")
    k = np.rint(np.fft.fftfreq(n)*n)
    modes = (k[None,None,:n//2+1],k[None,:,None],k[:,None,None])
    k2 = sum(u*u for u in modes)
    omit = (k2==0)
    for u in modes:
        omit |= abs(u)==n//2
    k2[omit] = 1.
    dot = sum(rfftn(vector[...,i],workers=1)*u for i,u in enumerate(modes))
    dot[omit] = 0.
    dot /= k2
    return np.stack([irfftn(dot*u,workers=1) for u in modes],axis=-1)


def spectral_gap(newton,a0):
    """Signed QUMOND minus Newtonian field with zero flux at zero force."""
    if not np.isfinite(a0) or a0<0:
        raise ValueError("Invalid MOND scale")
    mag = np.linalg.norm(newton,axis=-1)
    # Evaluate the extra magnitude with a rationalized root, avoiding a0/g.
    root = np.sqrt(mag*(mag/4+a0))+mag/2
    factor = np.divide(a0,root,out=np.zeros_like(root),where=root>0)
    return longitudinal(newton*factor[...,None])


def spectral_leaves(fields,leaves):
    samples = {key:np.empty((len(leaves),3)) for key in ("center","average")}
    if set(leaves[:,1])!={4,5}:
        raise ValueError("Unexpected leaf levels")
    for m in (16,32):
        take = leaves[:,1]==int(np.log2(m))
        xyz = leaves[take,2:5]*m
        idx = np.floor(xyz).astype(int)
        if idx.min()<0 or idx.max()>=m:
            raise ValueError("Invalid leaf coordinates")
        np.testing.assert_array_equal(xyz,idx+.5)
        for key in samples:
            samples[key][take] = fields[m][key][tuple(idx[:,::-1].T)]
    return samples


def sample(cube,leaves):
    result = np.empty((len(leaves),3))
    for level in (4,5):
        take = leaves[:,1]==level
        idx = (leaves[take,4:1:-1]*2**level).astype(int)
        result[take] = blocks(cube,2**level)[tuple(idx.T)]
    return result


def regions(leaves):
    # Rasterize widths independently of the solver's face numbering.
    level = leaves[:,1]
    if set(level)!={4,5}:
        raise ValueError("Expected two levels")
    fine = level==5
    raster = np.zeros((32,)*3,bool)
    raster[tuple((leaves[fine,2:5]*32).astype(int).T)] = True
    boundary = np.zeros_like(raster)
    for i in range(3):
        for shift in (-1,1):
            boundary |= raster!=np.roll(raster,shift,i)
    hit = np.zeros(len(level),bool)
    for m in (16,32):
        take = leaves[:,5]==1/m
        hit[take] = blocks(boundary,m)[tuple((leaves[take,2:5]*m).astype(int).T)]>0
    return dict(all=np.ones(len(level),bool),fine_face=fine&hit,coarse_face=~fine&hit,
                fine_interior=fine&~hit,coarse_interior=~fine&~hit)


def interface_faces(leaves):
    """Return coarse and fine row indices and coarse-to-fine normals in XYZ."""
    owner = np.full((32,)*3,-1,int)
    for level in (4,5):
        ids = np.flatnonzero(leaves[:,1]==level)
        xyz = leaves[ids,2:5]*2**level
        base = np.floor(xyz).astype(int)
        if (not len(ids) or base.min()<0 or base.max()>=2**level or
                not np.array_equal(xyz,base+.5) or np.any(leaves[ids,5]!=2.**-level)):
            raise ValueError("Invalid two-level cell geometry")
        width = 32//2**level
        for offset in np.ndindex((width,)*3):
            owner[tuple((width*base+offset).T)] = ids
    if np.any(owner<0) or not np.array_equal(np.bincount(owner.ravel()),(32*leaves[:,5])**3):
        raise ValueError("Incomplete or overlapping AMR cover")
    groups = []
    fine = leaves[owner,1]==5
    for axis in range(3):
        for sign in (-1,1):
            # At a fine voxel, look back along the oriented normal.
            neighbour = np.roll(owner,sign,axis)
            hit = fine & (leaves[neighbour,1]==4)
            groups.append(np.column_stack((neighbour[hit],owner[hit],
                                           np.tile(sign*np.eye(3,dtype=int)[axis],(hit.sum(),1)))))
    faces = np.vstack(groups)
    return faces[:,0],faces[:,1],faces[:,2:]


def interface_residual(faces, value, reference):
    """Compare cell-average changes across equally sized fine subfaces."""
    coarse,fine,normal = faces
    residual = value-reference
    jump = residual[fine]-residual[coarse]
    signed = (jump*normal).sum(axis=1)
    tangent = jump-signed[:,None]*normal
    def rms(v):
        return float(np.sqrt(np.mean(np.sum(v*v,axis=1))))
    scale = rms(np.vstack((reference[fine],reference[coarse])))
    return dict(subfaces=len(fine),reference_rms=scale,normal_mean=float(signed.mean()),
                normal_rms=float(np.sqrt(np.mean(signed**2))),tangent_rms=rms(tangent),
                jump_rms=rms(jump),relative_jump_rms=rms(jump)/scale if scale else None,
                maximum_jump=float(np.max(np.linalg.norm(jump,axis=1))))


def measure(value,ref,volume):
    def dot(x,y):
        return float(volume@np.sum(x*y,axis=1)/volume.sum())
    a,b = dot(value,value),dot(ref,ref)
    d = dot(value-ref,value-ref)
    return dict(reference_rms=b**.5,residual_rms=d**.5,relative_rms=(d/b)**.5 if b else None,
                cosine=dot(value,ref)/(a*b)**.5 if a*b else None)


def compare(leaves,other,source,p,a0):
    np.testing.assert_array_equal(leaves[:,:8],other[:,:8])
    if len(source)!=256 or a0<=0:
        raise ValueError("Missing initial density or MOND scale")
    def fields(n,q):
        return dict(newtonian=n,qumond=q,gap=q-n)
    native = fields(leaves[:,10:13],other[:,10:13])
    masks = regions(leaves)
    faces = interface_faces(leaves)
    analytic = spectral_newtonian(source,p,extra_sizes=(64,128))
    continuum = spectral_leaves(analytic,leaves)
    prior_spectral = None
    report = {}
    previous = None
    for m in (32,64,128):
        ref = fields(*(sample(c,leaves) for c in uniform(blocks(source,m),p,a0)))
        gap = sample(spectral_gap(analytic[m]["center"],a0),leaves)
        spectral = fields(continuum["average"],continuum["average"]+gap)
        rows = {}
        for label,take in masks.items():
            if not take.any():
                raise ValueError("Empty region "+label)
            v = leaves[take,5]**3
            def scores(data):
                return {name:measure(data[name][take],field[take],v) for name,field in ref.items()}
            rows[label] = dict(volume=float(v.sum()),count=int(take.sum()),native_vs_uniform=scores(native),
                               previous_uniform_vs_uniform=None if previous is None else scores(previous))
            def vs_spectral(data):
                return {key:measure(data[key][take],spectral[key][take],v) for key in ("qumond","gap")}
            rows[label]["spectral_projection"] = dict(native=vs_spectral(native),
                uniform=vs_spectral(ref),previous=None if prior_spectral is None else vs_spectral(prior_spectral))
            avg = continuum["average"][take]
            ctr = continuum["center"][take]
            rows[label]["newtonian_continuum"] = dict(
                uniform_vs_average=measure(ref["newtonian"][take],avg,v))
            if previous is None:
                rows[label]["newtonian_continuum"].update(
                    native_vs_center=measure(native["newtonian"][take],ctr,v),
                    native_vs_average=measure(native["newtonian"][take],avg,v),
                    center_vs_average=measure(ctr,avg,v))
        rows["all"]["interface_residual"] = {
            label:{name:interface_residual(faces,data[name],spectral[name]) for name in spectral}
            for label,data in (("native",native),("uniform",ref),("previous_spectral",prior_spectral))
            if data is not None}
        report[str(m)] = rows
        previous = ref
        prior_spectral = spectral
    return report
