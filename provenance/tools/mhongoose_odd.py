"""Archive accelerations along fixed rays and at gas emitters, before velocity access."""
from pathlib import Path
import csv
import json
import sys

import numpy as np
from scipy.ndimage import map_coordinates

from eso_pair_sources import CONFIGS, RADII, RAYS
from eso_pair_forces import solve
from ngc1744_forces import midplane
from mhongoose_frames import FOLDERS, input_fields, RESULTS
from ddo52_fixed_field import write_csv


OBJECTS = ("NGC7424","ESO300-014","ESO302-014")
CASES = tuple((gal,origin) for origin in ("p3","kin") for gal in OBJECTS)
NORMS = (.5,.7)
MESHES = (256,512)


def radial(plane,xy,box):
    n = plane.shape[1]
    if plane.shape!=(2,n,n) or xy.shape[0]!=2:
        raise ValueError("Need two planar force components")
    ix = xy.reshape(2,-1)*n/box+(n-1)/2
    r = np.linalg.norm(xy,axis=0)
    if np.min(r)<=0 or not np.isfinite(r).all() or ix.min()<0 or ix.max()>n-1:
        raise ValueError("Ambiguous or out-of-grid sightline")
    field = np.array([map_coordinates(q,ix,order=1) for q in plane]).reshape(xy.shape)
    if not np.isfinite(field).all():
        raise ValueError("Missing force")
    return -np.sum(field*xy,axis=0)/r


def path_to(root,gal):
    if gal=="NGC7424":
        return root/"mhongoose_ngc7424_1752108/products/source"
    return root/"eso_pair_sources_1751832/products"


def check_contrasts(rows,gal,cfg,origin):
    ref = ("mhongoose_ngc7424_1752108/products/force" if gal=="NGC7424"
           else "eso_pair_forces_1751856/products")
    with (RESULTS/ref/"contrasts.csv").open() as handle:
        old = [r for r in csv.DictReader(handle) if (r["galaxy"],r["map"],r["origin"])==(gal,cfg,origin)]
    if len(old)!=18:
        raise ValueError("Missing combined-source benchmark")
    for prev,(frame,rec) in zip(old,rows,strict=True):
        if (prev["frame"]!=frame or int(prev["middle_arcsec"])!=rec["middle_arcsec"]
                or prev["coverage"]!=str(rec["coverage"])):
            raise AssertionError("Different spatial samples")
        np.testing.assert_allclose(float(prev["qumond_minus_nfw_ms2"]),rec["qumond_minus_nfw_ms2"],
                                   atol=1e-23,rtol=1e-10)


def process(root,out,index):
    out.mkdir()
    gal,origin = CASES[index]
    src = path_to(root,gal)
    meta = json.loads((src/"sources.json").read_text())[gal]
    radii = RADII*meta["kpc_arcsec"]
    a = RAYS*2*np.pi/64
    xy = radii[:,None,None]*np.stack([np.cos(a),np.sin(a)])[:,None,:,:]
    archive = dict(radii_kpc=radii,galaxy=gal,origin=origin)
    audit = []
    for i,cfg in enumerate(CONFIGS):
        path = src/f"{gal}_{cfg}_{origin}.npz"
        with np.load(path) as z:
            points = z["gas_xy"]
            paired = z["paired"]
            star0 = z["stars_msun"].sum()
            gas = z["gas_msun"].sum()
        archive[cfg+"_paired"] = paired
        for k,mesh in enumerate(MESHES):
            if origin=="p3":
                gf,sf,ok = input_fields(gal,FOLDERS[gal][k])
                np.testing.assert_array_equal(paired,ok[i])
            for ml in NORMS:
                name = f"{cfg}_{mesh}_{ml:.1f}_"
                def capture(geometry,newton,qumond,baryons,prediction,cn,cq):
                    for field,full,sample,centre in (("g",newton,baryons,cn),("q",qumond,prediction,cq)):
                        plane = midplane(full,geometry)
                        rays = sample[0][:,RAYS]
                        np.testing.assert_allclose(radial(plane,xy,64.),rays,atol=1.e-23,rtol=1.e-10)
                        archive[name+field+"_rays"] = rays
                        archive[name+field+"_emit"] = radial(plane,points,64.)
                        archive[name+field+"_centre"] = centre
                rows = []
                for frame,p,_,records in solve(path,radii,mesh,1,ml=ml,capture=capture):
                    rows.extend((frame,r) for r in records)
                if mesh==256 and ml==.5:
                    check_contrasts(rows,gal,cfg,origin)
                if origin=="p3":
                    np.testing.assert_allclose(archive[name+"g_rays"],gf[i]+(ml/.5)*sf[i],
                                               rtol=1.e-9,atol=1.e-23)
                np.testing.assert_allclose([p["stellar_msun"],p["gas_msun"]],[star0*ml/.5,gas],rtol=1.e-10)
                audit.append(dict(galaxy=gal,origin=origin,map=cfg,mesh=mesh,ml=ml,emitters=len(points.T),**p))
                print(gal,origin,cfg,mesh,ml,flush=True)
    write_csv(out/"mass.csv",audit)
    np.savez_compressed(out/"samples.npz",**archive)


if __name__=="__main__":
    process(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
