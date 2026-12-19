"""Cell volume fractions for a sphere centred on a mesh vertex."""
import numpy as np


def weights(r,n,steps):
    # Integrate exactly in z at each x,y midpoint. Reflect the positive octant.
    out=np.zeros((n,n,n))
    u=np.arange(n)
    for i in range(steps):
        x2=(u+(i+.5)/steps)**2
        for j in range(steps):
            y2=(u+(j+.5)/steps)**2
            z=np.sqrt(np.maximum(0,r*r-x2[:,None]-y2[None,:]))
            # All cells below the surface are full. Accumulate using z differences.
            k=np.floor(z).astype(int)
            frac=z-k
            assert k.max()<n
            a,b=np.indices(k.shape)
            out[:,:,0]+=1
            out[a,b,k]-=1-frac
            sel=k+1<n
            out[a[sel],b[sel],k[sel]+1]-=frac[sel]
    octant=out.cumsum(axis=2)/steps**2
    assert octant.min()>-1e-10 and octant.max()<1+1e-10
    octant=np.clip(octant,0,1)
    nearest=u[:,None,None]**2+u[None,:,None]**2+u[None,None,:]**2
    octant[nearest>=r*r]=0
    volume=octant.sum()*8
    for axis in range(3):
        octant=np.concatenate((np.flip(octant,axis),octant),axis=axis)
    return octant/volume,volume/(4*np.pi*r**3/3)-1
