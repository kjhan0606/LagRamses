"""Signed, uncalibrated stellar flux samples in the fixed NGC 1744 disc geometry."""
import numpy as np

from ngc1744_disc import disc_offsets


def withheld_sectors(angle, design, flux):
    """Refit each estimator after removing a 45 degree wedge of observed pixels."""
    sector = np.floor(np.mod(angle, 2*np.pi)*4/np.pi).astype(int) % 8
    for k in range(8):
        test = sector == k
        train = ~test
        row = dict(sector=k, train_pixels=int(train.sum()), test_pixels=int(test.sum()),
                   status="empty", condition_number=None, measured_mJy=None,
                   harmonic_bias_mJy=None, mean_bias_mJy=None,
                   harmonic_mae_mJy_per_pixel=None, mean_mae_mJy_per_pixel=None)
        if test.any():
            row["measured_mJy"] = float(flux[test].sum())
            coeff, _, rank, singular = np.linalg.lstsq(design[train],flux[train],rcond=None)
            if rank != design.shape[1]:
                row["status"] = "rank_deficient"
            else:
                row.update(status="paired", condition_number=float(singular[0]/singular[-1]))
                for name, pred in (("harmonic",design[test] @ coeff),("mean",flux[train].mean())):
                    residual = pred-flux[test]
                    row[name+"_bias_mJy"] = float(residual.sum())
                    row[name+"_mae_mJy_per_pixel"] = float(np.abs(residual).mean())
        yield row


def light_maps(image, mask, centre, matrix, sky, edges, *, return_pixels=False, validation=None):
    """Return pixel fluxes in mJy, keeping a common radial profile within each pair."""
    edges = np.asarray(edges, dtype=float)
    if (image.shape != mask.shape or edges[0] != 0 or not np.all(np.diff(edges) > 0)
            or not np.isfinite(sky)):
        raise ValueError("Invalid mask, sky or shell boundaries")
    y, x = np.ogrid[:image.shape[0], :image.shape[1]]
    x, y = x-centre[0], y-centre[1]
    east = matrix[0,0]*x + matrix[0,1]*y
    north = matrix[1,0]*x + matrix[1,1]*y
    major, minor = disc_offsets(east, north)
    r = np.hypot(major, minor)
    if min(r[0].min(), r[-1].min(), r[:,0].min(), r[:,-1].min()) <= edges[-1]:
        raise ValueError("Incomplete mosaic at outer edge")
    inside = r < edges[-1]
    r = r[inside]
    phi = np.arctan2(minor[inside], major[inside])
    raw = image[inside].astype(float)
    valid = (mask[inside] == 0) & np.isfinite(raw) & (raw != 0)
    conversion = 1e9 * abs(np.linalg.det(matrix)) * np.deg2rad(1/3600)**2
    flux = (raw-sky)*conversion
    maps = dict(major_arcsec=major[inside], minor_arcsec=minor[inside], observed=valid)
    for name in ("harmonic", "mean"):
        maps[name] = np.empty_like(flux)
        maps[name+"_circular"] = np.empty_like(flux)
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        shell = (r >= lo) & (r < hi)
        use = valid[shell]
        angle = phi[shell]
        design = np.column_stack((np.ones(angle.size), (r[shell]-lo)/(hi-lo)-.5,
                                  np.cos(angle), np.sin(angle), np.cos(2*angle), np.sin(2*angle)))
        observed = flux[shell][use]
        coeff, _, rank, singular = np.linalg.lstsq(design[use], observed, rcond=None)
        if rank != design.shape[1]:
            raise ValueError(f"Unconstrained stellar harmonics at {lo} arcsec")
        row = dict(inner_arcsec=float(lo), outer_arcsec=float(hi), pixels=use.size,
                   observed_pixels=int(use.sum()), condition_number=float(singular[0]/singular[-1]),
                   sky_response_mJy_per_MJy_sr=use.size*conversion,
                   observed_mJy=float(observed.sum()))
        for name, missing in (("harmonic", design[~use] @ coeff), ("mean", observed.mean())):
            restored = flux[shell].copy()
            restored[~use] = missing
            maps[name][shell] = restored
            maps[name+"_circular"][shell] = restored.mean()
            row[name+"_mJy"] = float(restored.sum())
            row[name+"_negative_mJy"] = float(-restored[restored < 0].sum())
        if validation is not None:
            for check in withheld_sectors(angle[use],design[use],observed):
                validation.append(dict(inner_arcsec=float(lo), outer_arcsec=float(hi), **check))
        rows.append(row)
    if return_pixels:
        return maps, rows, np.stack(np.nonzero(inside)[::-1])
    return maps, rows
