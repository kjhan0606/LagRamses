"""Reconstruct the periodic AMR operator from leaf centres, independent of face IDs."""
import numpy as np


def topology(rows):
    width = rows[:,5]
    size = int(round(1/width.min()))
    span = np.rint(size*width).astype(int)
    np.testing.assert_array_equal(span,size*width)
    origin = size*(rows[:,2:5]-width[:,None]/2)
    np.testing.assert_array_equal(origin,origin.astype(int))
    owner = np.full((size,)*3,-1)
    for i,(x,y,z) in enumerate(origin.astype(int)):
        h = span[i]
        owner[x:x+h,y:y+h,z:z+h] = i
    np.testing.assert_array_equal(np.bincount(owner.ravel()),span**3)
    # Merge the unit tiles of each shared face, preserving its positive normal.
    faces = []
    for axis in range(3):
        other = np.roll(owner,-1,axis)
        use = owner!=other
        pairs,counts = np.unique(np.stack((owner[use],other[use])),axis=1,return_counts=True)
        faces.append((*pairs,np.full(len(counts),axis),counts))
    l,r,axis,count = [np.concatenate(parts) for parts in zip(*faces,strict=True)]
    np.testing.assert_array_equal(count,np.minimum(span[l],span[r])**2)
    return l,r,axis,count/size**2


def audit(rows,coeff,a0):
    """Preserve the zero-external-field report used by paired_first_step."""
    return reconstruct(rows,coeff,a0,np.zeros(3))[0]


def reconstruct(rows,coeff,a0,external):
    """Return the operator audit, both internal accelerations and the Newtonian residual."""
    external = np.asarray(external,dtype=float)
    if (not np.isfinite(rows).all() or not np.isfinite([coeff,a0]).all() or coeff<=0 or a0<0
            or external.shape!=(3,) or not np.isfinite(external).all()):
        raise ValueError("Invalid gas field")
    width = rows[:,5]
    volume = width**3
    l,r,axis,area = topology(rows)
    normal = np.arange(len(l)),axis
    offset = rows[r,2:5]-rows[l,2:5]
    offset -= np.rint(offset)
    dist = (width[l]+width[r])/2
    np.testing.assert_array_equal(offset[normal],dist)
    tangent = offset.copy()
    tangent[normal] = 0
    def both(value):
        out = np.zeros((len(rows),)+value.shape[1:])
        for side in (l,r):
            np.add.at(out,side,value)
        return out
    weighted = offset*(area/dist)[:,None]
    matrix = both(weighted[:,:,None]*offset[:,None,:])
    def field(phi):
        jump = phi[r]-phi[l]
        rhs = both(weighted*jump[:,None])
        grad = np.linalg.solve(matrix,rhs[...,None])[...,0]
        face = .5*(grad[l]+grad[r])
        coarse = np.where((width[l]>width[r])[:,None],grad[l],grad[r])
        face[normal] = (jump-np.sum(coarse*tangent,axis=1))/dist
        return grad,face
    def div(flux):
        return (np.bincount(l,area*flux,minlength=len(rows))-
                np.bincount(r,area*flux,minlength=len(rows)))/volume

    gn,fn = field(rows[:,7])
    gradient,fq = field(rows[:,8])
    # fn is grad(phi_N). The imposed acceleration enters the nonlinear
    # face flux only. Neither of the two internal accelerations includes it.
    effective = fn-external
    mag = np.linalg.norm(effective,axis=1)
    boost = np.zeros_like(mag)
    active = mag>0
    boost[active] = 2*a0/(np.sqrt(mag[active]**2+4*a0*mag[active])+mag[active])
    phantom = div(boost*effective[normal])/coeff
    baryon = rows[:,6]-np.average(rows[:,6],weights=volume)
    rhs = coeff*(baryon+phantom)
    differences = dict(newton=div(fn[normal])-coeff*baryon,phantom=phantom-rows[:,9],
                       total=div(fq[normal])-rhs,force=np.linalg.norm(gradient+rows[:,10:13],axis=1))
    targets = dict(newton=coeff*baryon,phantom=phantom,total=rhs,force=np.linalg.norm(gradient,axis=1))
    relative = {}
    for key,value in differences.items():
        norm = np.linalg.norm(np.sqrt(volume)*targets[key])
        error = np.linalg.norm(np.sqrt(volume)*value)
        if not norm and key=="phantom" and not a0 and not error:
            continue
        limit = 1.1e-9 if key in ("newton","total") else 1.e-11
        if not np.isfinite([norm,error]).all() or norm<=0 or error>limit*norm:
            raise ValueError(f"Composite {key} mismatch, error={error}, norm={norm}")
        relative[key] = float(error/norm)
    mixed = width[l]!=width[r]
    edge = np.zeros(len(rows),bool)
    edge[l[mixed]] = edge[r[mixed]] = True
    regions = {}
    for level in np.unique(rows[:,1]):
        for boundary in (True,False):
            use = (rows[:,1]==level)&(edge==boundary)
            if not use.any():
                continue
            w = volume[use]
            def rms(x):
                return float(np.sqrt(np.average(x[use]**2,weights=w)))
            regions[f"level{int(level)}_"+("interface" if boundary else "interior")] = dict(
                leaves=int(use.sum()),volume=float(w.sum()),phantom_rms=rms(phantom),
                signed_phantom_mass=float(w@phantom[use]),
                residual_rms={key:rms(value) for key,value in differences.items()})
    report = dict(interface_faces=int(mixed.sum()),relative_l2=relative,regions=regions)
    return report,-gn,-gradient,differences["newton"]
