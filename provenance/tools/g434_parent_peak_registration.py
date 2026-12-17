"""Register early QUMOND parent peaks across smoothing scales and epochs.

Positions and enclosed masses describe Eulerian gas overdensities.
The union of geometric buffers is a refinement cost proxy.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import cKDTree

from g434_matched_density import grafic_density, snapshot_density
from g434_matched_thermal import refmap

G_MPC = 4.30091727003628e-9  # Mpc (km/s)^2 / solar mass
WIDTHS = (1, 2, 4)
RADII = (2, 4, 8)
LEVELS = (12, 13, 14)


def sphere_indices(center, radius, n):
    offsets = np.arange(-radius, radius+1)
    x, y, z = np.meshgrid(offsets, offsets, offsets, indexing="ij")
    inside = x*x+y*y+z*z <= radius*radius
    coords = (np.column_stack((x[inside],y[inside],z[inside]))+center)%n
    return np.ravel_multi_index(coords.T, (n,n,n))


def nearest(positions, query, n):
    distance, index = cKDTree(positions,boxsize=n).query(query)
    return float(distance), int(index)


def check_geometry():
    n = 16
    a, b = np.array([0,8,8]), np.array([15,8,8])
    distance,index = nearest(np.array([b,[8,8,8]]),a,n)
    assert distance == 1. and index == 0
    first,second = sphere_indices(a,2,n),sphere_indices(b,2,n)
    assert len(first)==len(second)==33
    assert len(np.union1d(first,second))==46
    assert np.ravel_multi_index(b,(n,n,n)) in first


def inspect(initial, final, mask, registered, header):
    n = len(initial)
    if initial.shape != final.shape or initial.shape != mask.shape or initial.shape != (n,)*3:
        raise ValueError("Inconsistent parent grid registration")
    if min(initial.min(),final.min()) < -1. or not np.isfinite(initial+final).all():
        raise ValueError("Invalid parent density")
    mass_cell = 3.*header["h0"]**2*header["omega_b"]*header["cell_mpc"]**3/(8.*np.pi*G_MPC)
    scale_data = {}
    for width in WIDTHS:
        entry = next(r for r in registered if r["gaussian_sigma_parent_cells"]==width)
        pos = np.array([r["cell_index_xyz"] for r in entry["candidates"]],dtype=int)
        initial_smoothed = gaussian_filter(initial,width,mode="wrap")
        final_smoothed = gaussian_filter(final,width,mode="wrap")
        peaks = initial_smoothed==maximum_filter(initial_smoothed,size=2*width+1,mode="wrap")
        initial_pos = np.argwhere(peaks)
        initial_values = initial_smoothed[peaks]
        ranks = np.empty(len(initial_pos),dtype=int)
        ranks[np.argsort(-initial_values,kind="stable")] = np.arange(1,len(ranks)+1)
        np.testing.assert_allclose(final_smoothed[tuple(pos.T)],
                                   [r["final_contrast"] for r in entry["candidates"]],
                                   rtol=1.e-12,atol=1.e-12)
        initial_tree = cKDTree(initial_pos,boxsize=n)
        scale_data[width] = (pos,initial_pos,initial_values,ranks,initial_tree,
                             initial_smoothed[tuple(pos.T)],final_smoothed[tuple(pos.T)])
    rows = []
    for width,(pos,old,values,ranks,tree,at_initial,at_final) in scale_data.items():
        for rank,center in enumerate(pos,1):
            i = rank-1
            distance,j = tree.query(center)
            origin = old[j]
            matches = []
            for other in WIDTHS:
                if other==width:
                    continue
                d,k = nearest(scale_data[other][0],center,n)
                matches.append(dict(sigma=other,rank=k+1,distance_cells=d,
                                    within_larger_sigma=bool(d<=max(width,other))))
            apertures = []
            for radius in RADII:
                cells = sphere_indices(center,radius,n)
                old_cells = sphere_indices(origin,radius,n)
                union = np.union1d(cells,old_cells)
                apertures.append(dict(radius_cells=radius,
                                      radius_comoving_mpc=radius*header["cell_mpc"],
                                      parent_cells=len(cells),
                                      final_gas_mass_msun=float(mass_cell*(1.+final.ravel()[cells]).sum()),
                                      initial_gas_mass_at_peak_msun=float(mass_cell*(1.+initial.ravel()[old_cells]).sum()),
                                      final_excess_mass_msun=float(mass_cell*final.ravel()[cells].sum()),
                                      original_mask_fraction=float(mask.ravel()[cells].mean()),
                                      buffer_union_parent_cells=len(union),
                                      buffer_initial_gas_mass_msun=float(mass_cell*(1.+initial.ravel()[union]).sum()),
                                      full_uniform_fine_cells={str(lev):int(len(union)*8**(lev-int(np.log2(n)))) for lev in LEVELS}))
            rows.append(dict(sigma=width,final_rank=rank,final_cell=center.tolist(),
                             initial_smoothed_contrast_at_final=float(at_initial[i]),
                             final_smoothed_contrast=float(at_final[i]),
                             nearest_initial_peak=origin.tolist(),nearest_initial_rank=int(ranks[j]),
                             nearest_initial_contrast=float(values[j]),
                             separation_cells=float(distance),
                             inside_original_mask=bool(mask[tuple(center)]),
                             matches=matches,apertures=apertures))
    return dict(parent_cell_msun=mass_cell,initial_redshift=1./header["aexp"]-1.,
                cell_comoving_mpc=header["cell_mpc"],grid=n,
                fine_mean_cell_msun={str(lev):mass_cell/8**(lev-int(np.log2(n))) for lev in LEVELS},
                candidates=rows)


def main():
    check_geometry()
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("summary","initial","snapshot","mask","output"):
        p.add_argument(name,type=Path)
    args = p.parse_args()
    summary = json.loads(args.summary.read_text())
    initial,header = grafic_density(args.initial)
    final,saved = snapshot_density(args.snapshot)
    mask,_ = refmap(args.mask)
    np.testing.assert_allclose(summary["aexp"],saved["aexp"],rtol=1.e-10)
    for key in ("omega_b","omega_m","h0"):
        np.testing.assert_allclose(header[key],saved[key],rtol=2.e-6)
    result = inspect(initial,final,mask.astype(bool),summary["density_peaks"],header)
    result["final_redshift"] = 1./saved["aexp"]-1.
    with args.output.open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
