"""Compare the three initial acceleration vectors where physical cell centres coincide."""
import numpy as np

from paired_base_source import audit, poisson


def fine_poisson(phi,rho,a,background):
    """Measure the native LCDM multigrid equation away from interpolated faces."""
    dx = 1/32
    rhs = 1.5*float(np.float32(.315))*a*(rho-background)
    results = {}
    for margin in (1,2):
        sl = slice(margin,-margin)
        target = rhs[sl,sl,sl]
        lap = np.zeros_like(target)
        flux = 0.
        for axis in range(3):
            line = np.moveaxis(phi,axis,0)[:,sl,sl]
            lap += np.moveaxis(np.diff(line[margin-1:9-margin],n=2,axis=0),0,axis)/dx**2
            flux += dx*np.sum((line[-margin]-line[-margin-1])-(line[margin]-line[margin-1]))
        norm = np.linalg.norm(target)
        if not np.isfinite(norm) or norm<=0:
            raise ValueError("Missing fine density contrast")
        residual = lap-target
        source = float(target.sum()*dx**3)
        results[str(target.size)] = dict(relative_l2=float(np.linalg.norm(residual)/norm),
            max_abs=float(np.max(abs(residual))),outward_phi_flux=float(flux),
            integrated_source=source,flux_minus_source=float(flux-source))
    return results


def native(folder,lev,a,unit):
    path = folder/f"paired_force_{lev}.tsv"
    with path.open() as stream:
        tag,epoch,scale,background = stream.readline().split()
        rows = np.loadtxt(stream)
    if tag!="#" or not np.isfinite(rows).all():
        raise ValueError("Invalid native gravity export")
    np.testing.assert_allclose([float(epoch),float(scale)],[a,unit],rtol=2.e-12,atol=0)
    background = float(background)
    if not np.isfinite(background) or background<=0:
        raise ValueError("Invalid global density")
    size,start = (16,0) if lev==4 else (8,12)
    if rows.shape!=(size**3,9):
        raise ValueError("Invalid AMR force extent")
    idx = rows[:,:3].astype(int)-start
    np.testing.assert_array_equal(rows[:,:3],idx+start)
    if np.any(idx<0) or np.any(idx>=size) or len(np.unique(idx,axis=0))!=len(idx):
        raise ValueError("Invalid AMR force addresses")
    grid = np.empty((size,size,size,6))
    grid[tuple(idx.T)] = rows[:,3:]
    leaf = np.ones(grid.shape[:3],bool)
    inside = leaf.copy()
    if lev==4:
        leaf[6:10,6:10,6:10] = False
    else:
        inside[:] = False
        inside[2:-2,2:-2,2:-2] = True
    np.testing.assert_array_equal(grid[...,0],leaf)
    phi = grid[...,1]
    def difference(axis):
        def shift(offset):
            return np.roll(phi,-offset,axis=axis)
        return (2**lev/12)*(8*(shift(-1)-shift(1))-(shift(-2)-shift(2)))
    expected = np.stack([difference(j) for j in range(3)],axis=-1)[inside]
    measured = grid[...,2:5][inside]
    norm = np.max(abs(expected))
    if norm<=0:
        raise ValueError("Missing initial force")
    error = float(np.max(abs(measured-expected))/norm)
    if error>1.e-10:
        raise ValueError("Force disagrees with potential gradient")
    check = dict(rho_tot=background,checked=int(inside.sum()),max_error_over_peak=error)
    if lev==4:
        check["poisson_relative_l2"] = poisson(phi,grid[...,5],a)
        check["rho_tot_minus_base_mean"] = float(background-grid[...,5].mean())
    else:
        check["poisson"] = fine_poisson(phi,grid[...,5],a,background)
    return grid[...,2:5],leaf,inside,check,grid[...,5]


def compare(folder,states,a,*,inputs):
    # Match the conversion used by RAMSES units(), including its Mpc constant.
    h0 = float(np.float32(67.36))
    box = float(np.float32(25/.6736))
    unit = box*h0**2*1.e8/(3.08e24*a**3)
    checks,parts = {},[]
    for lev in (4,5):
        field,leaf,inside,checks[lev],rho = native(folder,lev,a,unit)
        if lev==4:
            checks[lev]["source"] = audit(inputs,rho)
        vectors = [field[leaf]]
        for branch in ("newtonian","qumond"):
            rows = states[branch][0]
            rows = rows[rows[:,1]==lev]
            xyz = rows[:,2:5]*2**lev
            index = np.floor(xyz).astype(int)
            np.testing.assert_array_equal(xyz,index+.5)
            np.testing.assert_array_equal(rows[:,5],2.**(-lev))
            index -= 12 if lev==5 else 0
            order = np.lexsort(index.T[::-1])
            np.testing.assert_array_equal(index[order],np.argwhere(leaf))
            vectors.append(rows[order,10:13])
        labels = np.where(inside[leaf],0 if lev==4 else 1,2)
        parts.append((labels,np.stack(vectors,axis=1)*unit,np.full(len(labels),2.**(-3*lev))))
    labels,values,volumes = [np.concatenate(v) for v in zip(*parts,strict=True)]
    np.testing.assert_allclose(volumes.sum(),1.)
    regions = {}
    for j,name in enumerate(("base","fine_interior","fine_boundary","all")):
        sel = labels==j if j<3 else np.ones(len(labels),bool)
        weights = volumes[sel]
        def dot(x,y):
            return float(np.average(np.sum(x*y,axis=1),weights=weights))
        lcdm,newton,q = values[sel].transpose(1,0,2)
        def pair(x,y):
            xx,yy = dot(x,x),dot(y,y)
            if min(xx,yy)<=0 or not np.isfinite([xx,yy]).all():
                raise ValueError("Invalid force amplitudes")
            return dict(rms_ratio=float(np.sqrt(xx/yy)),alignment=dot(x,y)/np.sqrt(xx*yy),
                        gap_rms_m_s2=float(np.sqrt(dot(x-y,x-y))))
        regions[name] = dict(leaves=len(weights),volume=float(weights.sum()),
                             rms_m_s2={key:float(np.sqrt(dot(x,x))) for key,x in
                                       zip(("lcdm","newtonian","qumond"),(lcdm,newton,q))},
                             qumond_over_lcdm=pair(q,lcdm),qumond_over_newtonian=pair(q,newton))
    return dict(epoch=a,unit_m_s2=unit,native_gradient=checks,regions=regions,
                scope="Initial peculiar accelerations. LCDM changes the sources, background and discretization.")
