"""Match the robust restoring beam to the natural beam before masking."""
import numpy as np
from scipy.signal import fftconvolve


def sky_covariance(beam):
    """Gaussian covariance in east, north (degrees). BPA is east of north."""
    major, minor, angle = beam
    if not np.isfinite(beam).all() or not major >= minor > 0:
        raise ValueError("Invalid restoring beam")
    s, c = np.sin(np.deg2rad(angle)), np.cos(np.deg2rad(angle))
    axes = np.array([[s, c], [c, -s]])
    return (axes * np.square([major, minor])) @ axes.T / (8*np.log(2))


def matching_kernel(source, target, pixel_matrix):
    inverse = np.linalg.inv(pixel_matrix)
    cov = inverse @ (sky_covariance(target)-sky_covariance(source)) @ inverse.T
    eigen = np.linalg.eigvalsh(cov)
    if not np.isfinite(eigen).all() or eigen[0] <= 0 or eigen[1] > 100:
        raise ValueError("Cannot broaden to target on AW605 grid")
    radius = int(np.ceil(7*np.sqrt(eigen[1])))
    y, x = np.mgrid[-radius:radius+1, -radius:radius+1]
    coords = np.stack([x, y], axis=-1)
    kernel = np.exp(-.5*np.sum((coords @ np.linalg.inv(cov))*coords, axis=-1))
    kernel /= kernel.sum()
    realized = coords.reshape(-1, 2).T @ (coords*kernel[..., None]).reshape(-1, 2)
    np.testing.assert_allclose(realized, cov, atol=1e-7, rtol=1e-7)
    area_ratio = np.prod(target[:2])/np.prod(source[:2])
    return kernel*area_ratio, dict(source_deg=source, target_deg=target,
                                   kernel_cov_xy_pixels2=cov.tolist(), radius_pixels=radius,
                                   jy_per_beam_factor=float(area_ratio))


def extract(cube, mask, kernel):
    """Filter each plane on the full support of all retained pixels."""
    y, x = np.nonzero(mask)
    radius = kernel.shape[0]//2
    if (cube.shape[1:] != mask.shape or not len(x) or
            y.min() < radius or x.min() < radius or
            y.max()+radius >= mask.shape[0] or x.max()+radius >= mask.shape[1]):
        raise ValueError("Incomplete kernel support")
    crop = np.s_[y.min()-radius:y.max()+radius+1, x.min()-radius:x.max()+radius+1]
    keep = mask[crop]
    result = np.empty((len(cube), len(x)))
    for i, plane in enumerate(cube):
        pixels = np.asarray(plane[crop], dtype=float)
        if not np.isfinite(pixels).all():
            raise ValueError("Nonfinite voxel in beam support")
        result[i] = fftconvolve(pixels, kernel, mode="same")[keep]
    return result
