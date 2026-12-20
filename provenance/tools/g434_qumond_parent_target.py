"""Audit the full-volume QUMOND parent and nominate density peaks for zoom selection."""

import argparse
import json
from pathlib import Path
import re

import numpy as np
from scipy.ndimage import gaussian_filter, maximum_filter

from check_qumond_cosmo_step import records
from g434_matched_density import grafic_density, snapshot_density
from g434_matched_thermal import N, refmap


def audit(log, mode):
    text = log.read_text()
    if "Run completed" not in text or re.search(
        r"ERROR:|FATAL:|failed to converge|did not converge|NaN/Inf detected|MPI_ABORT",text,re.I
    ):
        raise ValueError("Unsuccessful parent evolution")
    for marker in ("IC/namelist omega_b consistent:", "RAR_EMPTY_PIC_GRAFIC_V1", "RAR_COMPOSITE_MODEL_V1"):
        if marker not in text:
            raise ValueError(f"No validated startup marker {marker}")
    fields = records(text,"RAR_QUMOND_PUBLICATION_V1",10)
    ends = records(text,"RAR_QUMOND_EVOLVE_END_V1",5)
    inventory = re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*","RAR_GLOBAL_INVENTORY_V1",text)
    endpoint = records(inventory,"RAR_GLOBAL_INVENTORY_V1after_native_birth",33)
    epochs=np.arange(len(ends))
    if (len(ends)==0 or len(fields)<2*len(ends)+1 or len(endpoint)!=len(ends)
            or not all(np.isfinite(a).all() for a in (fields,ends,endpoint))):
        raise ValueError("Incomplete or invalid evolution audits")
    for record in (ends,endpoint):
        np.testing.assert_array_equal(record[:,0],epochs)
    np.testing.assert_array_equal(np.unique(fields[:,0]),epochs)
    np.testing.assert_array_equal(fields[:,2],np.full(len(fields),N**3))
    np.testing.assert_array_equal(endpoint[:,21],np.full(len(ends),N**3))
    np.testing.assert_array_equal(endpoint[:,22],np.zeros(len(ends)))
    if np.max(abs(fields[:,5:7]))>1e-9 or np.max(abs(fields[:,7]))>1e-12:
        raise ValueError("Gravity residual or source integral exceeds tolerance")
    if np.any(ends[:,3]<=0) or np.any(ends[:,3]>.085+1e-12):
        raise ValueError("Outside registered time step limit")
    if np.any(endpoint[:,3]<=0) or np.any(endpoint[:,7]<=0) or np.any(np.diff(endpoint[:,1])<=0):
        raise ValueError("Invalid gas mass, energy or epoch")
    if mode in ("gate","gate_half"):
        if mode=="gate_half":
            np.testing.assert_allclose(ends[:,3],.02125,rtol=1.e-12,atol=0)
        if len(ends)!=2 or np.any(endpoint[:,24]):
            raise ValueError("Unexpected reader gate step or source inventory")
        np.testing.assert_allclose(endpoint[:,3],1.,rtol=3e-6,atol=0)
    elif mode=="matched_pair":
        if len(ends)!=72 or np.any(endpoint[:,24]):
            raise ValueError("Unexpected step count or stellar sources")
        np.testing.assert_allclose(endpoint[[23,71],1], [.01046884562391525,.01151114804179476],
                                   rtol=1e-11,atol=0)
        np.testing.assert_allclose(endpoint[:,3],1.,rtol=3e-6,atol=0)
    elif mode in ("parent9","parent9_half"):
        factor = 2 if mode=="parent9_half" else 1
        if len(ends)!=1448*factor or not endpoint[-2,1] < .1 <= endpoint[-1,1]:
            raise ValueError("Expected the first crossing of a=0.1 at the specified endpoint")
        np.testing.assert_allclose(endpoint[np.array([621,1172,1448])*factor-1,1],
                                   [.02000715729523397,.05006953549842184,.10003091600664463],
                                   rtol=1.e-10,atol=0)
        np.testing.assert_allclose(ends[:,3],.0425/factor,rtol=1.e-12,atol=0)
        np.testing.assert_allclose(endpoint[:,3],1.,rtol=3e-6,atol=0)
        if np.any(endpoint[:,24]):
            raise ValueError("Parent survey assumes no stellar sources")
    elif not np.r_[.01,endpoint[:,1]][-2] < .020 <= endpoint[-1,1]:
        raise ValueError("Parent snapshot is outside the requested z=49 crossing")
    return dict(mode=mode,steps=len(ends),aexp=float(endpoint[-1,1]),leaves=N**3,
                time_start=float(ends[0,1]),time_final=float(ends[-1,2]),
                min_dt=float(ends[:,3].min()),maximum_relative_residual=float(np.max(abs(fields[:,5:7]))),
                final_rms_force=float(fields[-1,-1]),gas_mass_code=float(endpoint[-1,3]),
                energy_code=float(endpoint[-1,7]),stars=int(endpoint[-1,24]),sinks=0)


def peaks(initial, final, marker):
    registered=[]
    for width in (1,2,4):
        a,b=(gaussian_filter(x,width,mode="wrap") for x in (initial,final))
        # Report local maxima without reselecting the original LCDM mask.
        maxima=b==maximum_filter(b,size=2*width+1,mode="wrap")
        coordinates=np.argwhere(maxima)
        indices=np.argsort(b[maxima])[-20:][::-1]
        candidates=coordinates[indices]
        entries=[]
        for pos in candidates:
            coord=tuple(pos)
            entries.append(dict(cell_index_xyz=pos.tolist(),box_fraction_xyz=((pos+.5)/N).tolist(),
                                initial_contrast=float(a[coord]),final_contrast=float(b[coord]),
                                inside_original_zoom=bool(marker[coord])))
        registered.append(dict(gaussian_sigma_parent_cells=width,original_mask_peak=float(b[marker].max()),
                               box_peak=float(b.max()),candidates=entries))
    return registered


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("gate","target"))
    parser.add_argument("log",type=Path)
    parser.add_argument("--initial",type=Path)
    parser.add_argument("--mask",type=Path)
    parser.add_argument("--snapshot",type=Path)
    args=parser.parse_args()
    result=audit(args.log,args.mode)
    if args.mode=="target":
        initial,header=grafic_density(args.initial)
        final,outheader=snapshot_density(args.snapshot)
        for name in ("omega_m","omega_b","h0"):
            np.testing.assert_allclose(header[name],outheader[name],rtol=2e-6)
        np.testing.assert_allclose(result["aexp"],outheader["aexp"],rtol=1e-10)
        marker,_=refmap(args.mask)
        result["density_peaks"]=peaks(initial,final,marker.astype(bool))
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
