"""Linear BIMOND chart to two periodic vertex lattices for CIC consistency tests."""
import numpy as np

from chart_cells import divergence


def vertex_fields(fields):
    """Invert the four-corner mean on each upper face in ZYX storage."""
    data = np.asarray(fields,float)
    if (data.ndim!=5 or data.shape!=(len(data),)*3+(2,10) or len(data)<4
            or not np.isfinite(data).all()):
        raise ValueError("Expected a finite two-sector chart cube")
    n = len(data)
    for sector in range(2):
        count = data[...,sector,0]
        expected = -divergence(data[...,sector,1:4])
        np.testing.assert_allclose(count,expected,rtol=0.,atol=1.e-11*max(1.,abs(count).max()))
    face = data[...,1:].reshape(n,n,n,2,3,3)
    vertex = np.empty_like(face)
    # Vertex (x,y,z) is at (x,y,z)/n. The upper face at i+1 uses
    # corners i and i+1 along the two transverse axes.
    phase = np.exp(2j*np.pi*np.fft.fftfreq(n))
    for j in range(3):
        a = 2-j
        other = [axis for axis in range(3) if axis!=a]
        coeff = np.fft.fftn(np.roll(face[...,j],1,axis=a),axes=(0,1,2))
        if n%2==0:
            scale = np.max(abs(coeff),axis=(0,1,2))
            for axis in range(3):
                high = np.take(coeff,n//2,axis=axis)
                if np.any(abs(high)>1.e-11*scale):
                    raise ValueError("Nyquist component outside the chart basis")
                sl = [slice(None)]*3
                sl[axis] = n//2
                coeff[tuple(sl)] = 0.
        for axis in other:
            response = (1+phase)/2
            if n%2==0:
                response[n//2] = 1.
            dims = [1]*5
            dims[axis] = n
            coeff /= response.reshape(dims)
        vertex[...,j] = np.fft.ifftn(coeff,axes=(0,1,2)).real
        recovered = np.roll(vertex[...,j],-1,axis=a)
        for axis in other:
            recovered = .5*(recovered+np.roll(recovered,-1,axis=axis))
        scale = abs(face[...,j]).max(axis=(0,1,2))
        if np.any(abs(recovered-face[...,j])>1.e-10*scale):
            raise ArithmeticError("Face average changed during CIC conversion")
    return np.moveaxis(vertex.reshape(n**3,2,3,3),1,0)


def particles(vertex,amplitude):
    """Return positions, coordinate drift and acceleration, never canonical momenta."""
    v = np.asarray(vertex,float)
    if v.ndim!=4 or not np.isfinite(v).all() or not np.isfinite(amplitude):
        raise ValueError("Invalid lattice")
    n = round(v.shape[1]**(1/3))
    if n<4 or v.shape!=(2,n**3,3,3):
        raise ValueError("Invalid lattice dimensions")
    d,u,f = np.moveaxis(v*amplitude,2,0)
    if np.max(abs(d))*n>=.5 or not np.isfinite([d,u,f]).all():
        raise ValueError("Displacement reaches a CIC stencil boundary")
    base = np.indices((n,n,n))[::-1].reshape(3,-1).T/n
    return np.remainder(base+d,1.)%1.,u,f


def cic_tangent(vector):
    """Exact derivative of the cell-centred CIC deposit at the vertex lattice."""
    v = np.asarray(vector,float)
    n = round(len(v)**(1/3))
    if n<4 or v.shape!=(n**3,3) or not np.isfinite(v).all():
        raise ValueError("Invalid single sector vector")
    cube = v.reshape(n,n,n,3)
    total = np.zeros((n,n,n))
    for corner in np.ndindex(2,2,2):
        # A displacement towards the cell centre increases its weight.
        direction = 1.-2*np.array(corner[::-1])
        total += n*.25*(np.roll(cube,tuple(-i for i in corner),axis=(0,1,2))@direction)
    return total
