"""Cold DDO 52 major-axis comparison after spatial averaging of signed velocities."""
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

from ddo52_fixed_field import M_PER_KPC, PRIMARY, REDUCTIONS, RESULTS, sha256
from ddo52_hi_common_beam import beam_covariance
from ddo52_vector_grid import axis_fit
from ngc1744_beam_null import beam_weights
from ngc1744_forward_halo import bracket


def experiment(angles, radii, b, q, geometry, beam, factor, asymmetry=0.):
    """Interpolate accelerations on the existing polar grid, without new force solves."""
    if (factor not in (1, 2, 4, 8) or b.shape != (len(angles),64) or q.shape != b.shape
            or not np.isfinite([b, q]).all() or abs(asymmetry) >= 1):
        raise ValueError("Invalid polar fields or tracer")
    np.testing.assert_allclose(angles, 4.5*np.arange(1,len(angles)+1))
    np.testing.assert_allclose(radii, angles*radii[0]/angles[0])
    selected = np.isin(angles, PRIMARY)
    np.testing.assert_array_equal(angles[selected], PRIMARY)
    inc, pa = np.deg2rad([geometry["inclination_deg"], geometry["pa_deg"]])
    # Sky offsets in (east,north). The projected minor axis is foreshortened.
    axes = np.array([[np.sin(pa), np.cos(pa)], [np.cos(pa), -np.sin(pa)]])
    cov = beam_covariance(beam)
    # Exclude any aperture whose five-sigma support could cross a radial edge.
    reach = 5*np.sqrt(np.linalg.eigvalsh(cov).max())/np.cos(inc)
    inward = 5*np.sqrt(axes[:,0]@cov@axes[:,0])
    if min(PRIMARY)-inward <= angles[0] or max(PRIMARY)+reach >= angles[-1]:
        raise ValueError("Beam may reach outside the archived force grid")
    i = np.arange((len(angles)-1)*factor+1)/factor
    j = np.arange(64*factor)/factor
    theta = np.pi*j/32
    a = (i+1)*angles[0]
    xy = (a[:,None,None]*np.column_stack([np.cos(theta),np.sin(theta)])).reshape(-1,2)
    sky = (xy*[1.,np.cos(inc)])@axes.T
    targets = np.outer(np.repeat(PRIMARY,2)*np.tile([1,-1],3),axes[:,0])
    flux = (a[:,None]/(1.2+np.exp(a[:,None]/77))*(1+asymmetry*np.cos(theta))).ravel()
    w, good = beam_weights(sky, flux, targets, cov)
    if not good.all():
        raise ValueError("Missing axial aperture")
    use = np.unique(w.indices)
    w = w[:,use]
    ri, aj = np.unravel_index(use,(len(i),len(j)))
    def sample(field):
        return map_coordinates(np.column_stack([field,field[:,0]]),
                               [i[ri],j[aj]], order=1, mode="nearest")
    g, h = sample(b), sample(q)
    r = a[ri]*(radii[0]/angles[0])
    p = np.sin(inc)*np.cos(theta[aj])
    result = dict(factor=factor, asymmetry=asymmetry)
    if np.any(h<=0):
        return dict(result, status="nonpositive_qumond", count=int(np.sum(h<=0)))
    cold = axis_fit(radii[selected], geometry["inclination_deg"],
                    b[selected][:,[0,32]], q[selected][:,[0,32]])
    result.update(cold_lower_kms=float(cold["lower_kms"]), cold_attained=cold["attained"])
    los = p*np.sqrt(r*M_PER_KPC*h)/1000
    target = w@los
    fit = bracket(w,xy[use],g,los,target,geometry=(r,p))
    if fit["status"] != "bracket":
        raise ValueError("Incomplete halo comparison")
    # A known constant-acceleration spherical halo must admit zero error after mixing.
    control = p*np.sqrt(r*M_PER_KPC*(g+max(1.e-11,-g.min()+1.e-12)))/1000
    null = bracket(w,xy[use],g,control,w@control+17.,geometry=(r,p))
    if null["upper_kms"] > 1.e-6:
        raise ValueError("Spherical control failed")
    return dict(result, **fit, centroids_kms=target.tolist(), control_upper_kms=null["upper_kms"])


def main():
    files = [RESULTS/"ddo52_outer_1746240/products/forces.npz",
             RESULTS/"ddo52_disc_map_20261203/sources.json",
             RESULTS/"ddo52_hi_refit_1746289/products/cube_input.json"]
    if list(map(sha256,files)) != [
            "56b4f10707359d82dd2486e389eedad18c9c1498ea203ef31d093d6024af595d",
            "4448b21eb6ec6d64d303de2665a2becd2cfad578ce4f4dd77ef47059bb566857",
            "5e6ba8ce43d50ec5607224577f9da1230ec4849c4000560f5066183828a1d86b"]:
        raise ValueError("Unexpected forces, geometry or beam")
    geometry = json.loads(files[1].read_text())["geometry"]
    beam = json.loads(files[2].read_text())
    rows = []
    with np.load(files[0]) as data:
        np.testing.assert_allclose(data["azimuth_rad"], np.arange(64)*np.pi/32)
        for w in REDUCTIONS:
            for n in (1,2,4,8):
                for asym in (0.,-.2,.2):
                    row = experiment(data["angle_arcsec"], data["radius_kpc"],
                                     data[w+"_newtonian_inward_m_s2"],data[w+"_qumond_inward_m_s2"],
                                     geometry,beam,n,asym)
                    rows.append(dict(weighting=w, **row))
    with Path("axis_beam.json").open("x") as f:
        json.dump(rows,f,indent=2,allow_nan=False)


if __name__ == "__main__":
    main()
