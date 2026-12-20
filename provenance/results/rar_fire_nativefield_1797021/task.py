"""Full-volume periodic gravity and native rotation in two external FIRE-2 zooms."""
import csv
import sys
import numpy as np
from scipy import fft
from scipy.ndimage import map_coordinates
sys.path.insert(0,".")
from reference import discrete_reference
from stencil import force_on_slab

G = 4.30091727003628e-6  # kpc (km/s)^2 / Msun
SI = 1.e6/3.0856775814913673e19
A0 = 1.2e-10/SI
workers = 4

def poisson(rhs,dx,width=0.):
    n = len(rhs)
    z = fft.rfftn(rhs,workers=workers)
    k = 2*np.pi*fft.fftfreq(n)
    lam = -4*np.sin(k/2)**2/dx**2
    yz = lam[:,None]+lam[None,:n//2+1]
    k2 = k*k/dx**2
    p2 = k2[:,None]+k2[None,:n//2+1]
    z[0,0,0] = 0.
    for j in range(0,n,8):
        sel = slice(j,j+8)
        den = lam[sel,None,None]+yz
        if j==0:
            den[0,0,0] = 1.
        if width:
            z[sel] *= np.exp(-.5*width**2*(k2[sel,None,None]+p2))
        z[sel] /= den
    return fft.irfftn(z,workers=workers,overwrite_x=True)

def phantom(phi,dx):
    n = len(phi)
    rhs = np.zeros_like(phi)
    yz = np.arange(-3,n+3)%n
    for j in range(0,n,8):
        u = np.arange(j-3,j+11)%n
        tile = phi[np.ix_(u,yz,yz)]
        g = [force_on_slab(tile,k,dx=dx) for k in range(3)]
        mag = np.sqrt(sum(v*v for v in g))
        excess = .5*(np.sqrt(1.+4./np.maximum(mag/A0,1.e-30))-1.)
        for k,a in enumerate(g):
            a *= excess
            m = [slice(1,-1)]*3
            p = m.copy()
            m[k],p[k] = slice(None,-2),slice(2,None)
            rhs[j:j+8] += (a[tuple(m)]-a[tuple(p)])/(2*dx)
    assert abs(rhs.sum())<1.e-11*np.abs(rhs).sum()
    return rhs

def field_at(phi,dx,pos):
    grid = (len(phi)-1)/2.+pos.T/dx
    field = []
    for axis in np.eye(3):
        def sample(offset):
            return map_coordinates(phi,grid+offset*axis[:,None],order=1,mode="grid-wrap")
        field.append((8*(sample(-1)-sample(1))-sample(-2)+sample(2))/(12*dx))
    return np.stack(field,axis=1)

def check():
    n,dx = 32,.25
    rng = np.random.default_rng(8675309)
    rho = rng.random((n,n,n))*1.e3
    phi = poisson(4*np.pi*rho,dx)
    qphi = phi+poisson(phantom(phi,dx),dx)
    # Compare the slab divergence, periodic boundary and field interpolation
    # with the separately implemented full-volume lagRamses reference.
    pos = (np.indices(rho.shape).reshape(3,-1).T-(n-1)/2)*dx
    old = discrete_reference(rho,dx,A0)
    for f,r in zip((phi,qphi),old,strict=True):
        error = np.linalg.norm(field_at(f,dx,pos)-r.reshape(3,-1).T)/np.linalg.norm(r)
        assert error<1.e-11,error
        print("independent relative force error",error,flush=True)

def assign(parts,n,dx):
    mesh = np.zeros(n**3)
    for z in parts:
        grid = z[:,:3]/dx+(n-1)/2
        lower = np.floor(grid).astype(int)
        frac = grid-lower
        assert lower.min()>=0 and lower.max()+1<n
        for b in np.ndindex(2,2,2):
            mult = np.where(np.array(b),frac,1-frac).prod(axis=1)
            cell = (lower+b)@np.array([n*n,n,1])
            np.add.at(mesh,cell,z[:,3]*mult)
    np.testing.assert_allclose(mesh.sum(),sum(z[:,3].sum() for z in parts),rtol=1.e-11)
    mesh *= 4*np.pi*G/dx**3
    return mesh.reshape((n,n,n))

def unit(v):
    return v/np.linalg.norm(v,axis=-1,keepdims=True)

def frame(gas,cut):
    sel = np.linalg.norm(gas[:,:3],axis=1)<cut
    z = gas[sel]
    L = np.cross(z[:,:3],z[:,4:7])
    return unit((z[:,3]*z[:,7])@L)

def write(name,rows):
    with open(name+".csv","x",newline="") as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

def analyze(label,n,L,width):
    print(label,n,L,width,flush=True)
    src = np.load(label+"_native.npz",allow_pickle=False)
    gas,star,dm = [src[k] for k in ("gas","star","dm")]
    normal = frame(gas,10.)
    angle = lambda m: np.rad2deg(np.arccos(np.clip(normal@m,-1,1)))
    e1 = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
    e2 = np.cross(normal,e1)
    # One disc frame, fixed for all radii and meshes of each simulation.
    z = gas[:,:3]@normal
    radial = gas[:,:3]-z[:,None]*normal
    R = np.linalg.norm(radial,axis=1)
    ok = (R>=.5)&(R<10.5)&(abs(z)<1.)&(gas[:,7]>0)
    r = R[ok]
    data = gas[ok]
    axes = unit(radial[ok])
    az = np.cross(normal,axes)
    vphi = (data[:,4:7]*az).sum(axis=1)
    vr = (data[:,4:7]*axes).sum(axis=1)
    wt = data[:,3]*data[:,7]
    centers = np.arange(.75,10.5,.5)
    theta = np.arange(256)*(2*np.pi/256)
    directions = np.cos(theta[:,None])*e1+np.sin(theta[:,None])*e2
    rings = (centers[:,None,None]*directions).reshape(-1,3)
    pos = np.vstack([rings,data[:,:3]])
    u = np.vstack([np.tile(directions,(len(centers),1)),axes])
    dx = L/n
    def evaluate(phi):
        f = -(field_at(phi,dx,pos)*u).sum(axis=1)
        assert np.isfinite(f).all()
        return f[:len(rings)].reshape(len(centers),-1),f[len(rings):]
    bar = poisson(assign([gas,star],n,dx),dx,width)
    newton = evaluate(bar)
    extra = poisson(phantom(bar,dx),dx)
    qumond = evaluate(bar+extra)
    del extra
    dark = poisson(assign([dm],n,dx),dx,width)
    total = evaluate(bar+dark)
    del dark,bar
    for j,r0 in enumerate(centers):
        b = (r>=r0-.25)&(r<r0+.25)
        if not b.any():
            continue
        w = wt[b]
        def avg(v):
            return np.average(v[b],weights=w)
        v = avg(vphi)
        row = dict(halo=label,n=n,L_kpc=L,dx=dx,filter_kpc=width,R_kpc=r0,
            tilt5_deg=angle(frame(gas,5.)),tilt15_deg=angle(frame(gas,15.)),
            count=b.sum(),neff=w.sum()**2/(w@w),weight=w.sum(),
            vphi=v,vr=avg(vr),sigma_phi=np.sqrt(avg((vphi-v)**2)),g_rot=v*abs(v)/r0*SI)
        for key,(plane,local) in zip(("bar","total","Q"),(newton,total,qumond),strict=True):
            row["g_"+key] = plane[j].mean()*SI
            row["az_std_"+key] = plane[j].std()*SI
            row["gas_g_"+key] = avg(local)*SI
        results.append(row)

if __name__=="__main__":
    check()
    results = []
    for label in ("m11i","m11e"):
        for n,L in ((128,64.),(256,64.),(384,96.),(512,64.)):
            analyze(label,n,L,.25)
        analyze(label,256,64.,0.)
    write("rings",results)
    print("FIRE_NATIVE_FIELD_VERIFIED")
