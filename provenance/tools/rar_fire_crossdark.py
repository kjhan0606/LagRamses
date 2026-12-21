"""Transfer a donor halo to the actual stars of each host, without using their kinematics."""
import sys
import numpy as np

sys.path.insert(0,".")
from native import assign, check, field_at, frame, poisson, unit, write
from window import read, taper

names = ("m11b","m11c","m11d","m11e","m11h","m11i","m11q","m11v")
donor = sys.argv[1]
assert donor in names
grids = ((256,64.), (384,96.), (512,64.))
radii = np.arange(4.25,10.5,.5)
heights = (2.,3.,4.)
nr,nz = 145,65


def axes(gas):
    normal = frame(gas,10.)
    e = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
    return np.column_stack([e,np.cross(normal,e),normal])


def tabulate(phi, dx, basis):
    # Use the same points for all four quadrature variants.
    t = np.arange(128)*2*np.pi/128
    rays = np.column_stack([np.cos(t),np.sin(t),np.zeros(len(t))])@basis.T
    R = 2.75+np.arange(nr)/16
    Z = np.arange(nz)/16
    table = np.zeros((2,2,nr,nz))
    for i in range(0,nr,8):
        r = R[i:i+8]
        for side in (-1,1):
            xyz = r[:,None,None,None]*rays+side*Z[None,:,None,None]*basis[:,2]
            vec = field_at(phi,dx,xyz.reshape(-1,3)).reshape(xyz.shape)
            acc = np.stack([(vec*rays).sum(axis=3),side*(vec@basis[:,2])])
            for q in (0,1):
                table[q,:,i:i+len(r)] += .5*acc[:,:,:,q::2].mean(axis=3)
    np.testing.assert_allclose(table[:,1,:,0],0.,atol=1.e-10)
    return table


def sample(table, r, z, stride):
    # Bilinear interpolation at each stellar position.
    x,y = (r-2.75)*16/stride, abs(z)*16/stride
    i,j = x.astype(int),y.astype(int)
    a,b = x-i,y-j
    t = table[:,::stride,::stride]
    f = ((1-a)*((1-b)*t[:,i,j]+b*t[:,i,j+1])
         +a*((1-b)*t[:,i+1,j]+b*t[:,i+1,j+1]))
    f[1] *= np.sign(z)
    return f


def task():
    check()
    with np.load(donor+".npz",allow_pickle=False) as src:
        basis = axes(src["gas"])
        dm = src["dm"].astype(float)
    test = read("native_moments")
    assert len(test)==117
    with np.load(donor+".npz",allow_pickle=False) as src:
        xp = src["star"][:,:3].astype(float)
    p = xp@basis
    sel = (np.hypot(*p[:,:2].T)>2.75)&(np.hypot(*p[:,:2].T)<11.75)&(abs(p[:,2])<4)
    raw, tables = {}, {}
    for n,L in grids:
        dx = L/n
        phi = poisson(assign([dm],n,dx),dx,.25)
        raw[n] = field_at(phi,dx,xp[sel])@basis
        tab = tabulate(phi,dx,basis)
        del phi
        tables[n] = tab
        print("potential checked",n,flush=True)
    del dm
    rows = []
    for host in names:
        with np.load(host+".npz",allow_pickle=False) as f:
            local = axes(f["gas"])
            stars = f["star"][:,:4].astype(float)
        pos = stars[:,:3]@local
        r = np.hypot(pos[:,0],pos[:,1])
        use = (r>2.75)&(r<11.75)&(abs(pos[:,2])<4.)
        p,r,m = pos[use],r[use],stars[use,3]
        z = p[:,2]
        ez = p[:,:2]/r[:,None]
        # Constant circular speed in a spherical potential, up to normalization.
        values = {"sphere": -np.stack([r,z])/(r**2+z**2)}
        for n,t in tables.items():
            values["grid"+str(n)] = sample(t.mean(axis=0),r,z,1)
        values["half_angles"] = sample(tables[512][0],r,z,1)
        values["half_nodes"] = sample(tables[512].mean(axis=0),r,z,2)
        for r0 in radii:
            chosen = abs(r-r0)<1.5
            for h in heights:
                w = chosen&(abs(z)<h)
                mb = m[w]*taper((r[w]-r0)/1.5)[0]*taper(z[w]/h)[0]
                norm = mb/mb.sum()
                C = norm@p[w]
                F = norm[:,None]*(p[w]-C)
                np.testing.assert_allclose(F.sum(axis=0),0.,atol=2.e-12)
                wr = -np.sum(F[:,:2]*ez[w],axis=1)
                wz = -F[:,2]
                if host==donor:
                    np.testing.assert_array_equal(sel,use)
                    for n,_ in grids:
                        v = -(F*raw[n][w]).sum(axis=0)
                        row, = [a for a in test if int(a["n"])==n and float(a["r"])==r0 and float(a["h"])==h]
                        np.testing.assert_allclose([v[0]+v[1],v[2]],[float(row[k]) for k in ("dr","dz")],
                                                   rtol=1.e-9,atol=1.e-8)
                out = dict(host=host,donor=donor,r=r0,h=h,neff=1./(norm@norm))
                for label,acc in values.items():
                    dr,dz = wr@acc[0,w],wz@acc[1,w]
                    assert np.isfinite([dr,dz]).all() and dr!=0
                    out[label+"_r"] = dr
                    out[label+"_z"] = dz
                    out[label] = dz/dr
                    if label=="sphere":
                        v = (F*(p[w]/np.sum(p[w]**2,axis=1)[:,None])).sum(axis=0)
                        np.testing.assert_allclose([dr,dz],[v[0]+v[1],v[2]],rtol=1.e-10)
                rows.append(out)
        print("moments",host,flush=True)
    assert len(rows)==8*39
    write("ratios",rows)
    print("CROSS_DARK_VERIFIED")


if __name__=="__main__":
    task()
