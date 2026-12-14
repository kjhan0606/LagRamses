"""Fixed-statistic sensitivity to bounded m=1 streaming in the disc plane."""
import numpy as np

from ngc1744_beam_null import RADII, ANGLE, contrast_weights

SCALES = (32., 96., 160.)


def basis(points):
    """Columns per band: tangential cos/sin, radial cos/sin, projected in LOS."""
    x,y = points.T
    r2 = x*x+y*y
    # Smooth positive bands whose sum is R^2/(R^2+32^2) <= 1.
    rises = r2[:,None]/(r2[:,None]+np.square(SCALES))
    bands = rises-np.column_stack((rises[:,1:],np.zeros(len(x))))
    angular = np.column_stack((x*x,x*y,x*y,y*y))
    np.divide(angular,r2[:,None],out=angular,where=r2[:,None]>0)
    return np.sin(np.deg2rad(62))*bands[:,:,None]*angular[:,None,:]


def response(points,weights,triplets):
    """Apply the same differential beam and opposite-sector sums as the models."""
    projected = weights@basis(points).reshape(len(points),-1)
    summed = projected.reshape(2,len(RADII),len(ANGLE),-1).sum(axis=0).mean(axis=1)
    idx,w = contrast_weights(np.log10(RADII),2)
    use = np.isin(RADII[idx[:,1]],triplets[:,1])
    if not np.array_equal(RADII[idx[use]],triplets):
        raise ValueError("Unregistered velocity triplets")
    matrix = np.einsum("ij,ijk->ik",w[use],summed[idx[use]])
    return matrix.reshape(len(triplets),len(SCALES),2,2)


def sensitivity(weights, matrix, margin):
    """Worst loss per km/s, independent phases for each model and component."""
    vector = np.tensordot(weights,matrix,axes=1)
    loss = float(2*np.linalg.norm(vector,axis=-1).sum())
    critical = None if margin<=0 or loss==0 else float(margin/loss)
    return dict(m1_loss_per_kms=loss,m1_zero_margin_kms=critical)
