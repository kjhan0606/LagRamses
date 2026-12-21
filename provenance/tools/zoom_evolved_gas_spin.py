"""Compare angular momentum in a fixed initial region and in all advected marked gas."""
import json
import sys
from pathlib import Path

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import M_PER_KPC, physical_units
from zoom_tag_spin import GasMoment, angle


def measure(root, model, base_cells, recorded, reference):
    slot = 18 if model == "l" else 19
    mask = np.zeros((256,)*3, dtype=bool)
    mask[tuple(base_cells.T)] = True
    centre = (base_cells.mean(axis=0)+.5)/256
    assert np.max(np.ptp(base_cells,axis=0)) < 128
    region, marked = GasMoment(), GasMoment()
    outer_mass = inner_tag = signed_tag_mass = 0.
    with h5py.File(root,"r") as f:
        h=f["header"].attrs
        a,box,om,ob,h0=(np.asarray(h[k]).item() for k in ("aexp","boxlen_ini","omega_m","omega_b","h0"))
        np.testing.assert_allclose([a,box,om,ob],[reference["aexp"],256*reference["parent_cell_cmpc_h"],
                                   .315 if model=="l" else .0493017,.0493017],rtol=2.e-6)
        units=physical_units(root,a,box,h0,om)
        speed_unit=units.box_kpc*M_PER_KPC/(1000*units.time_seconds)
        for level in range(8,int(np.asarray(h["nlevelmax"]).item())+1):
            key=f"level_{level}"
            if key not in f["amr"]:
                continue
            mesh,gas=f["amr"][key],f["hydro"][key]
            for first in range(0,len(mesh["xg_1"]),32768):
                section=slice(first*8,(first+32768)*8)
                parents=grid_parent_coordinates(np.column_stack([
                    mesh[f"xg_{axis}"][first:first+32768] for axis in (1,2,3)]),level)
                leaves=np.flatnonzero(mesh["son_flag"][section]==0)
                if not len(leaves):
                    continue
                xyz=2*parents[leaves//8]+CHILD_BITS[leaves%8]
                inside=mask[tuple((xyz>>(level-8)).T)]
                tag=gas[f"uold_{slot}"][section][leaves]
                assert np.isfinite(tag).all()
                signed_tag_mass+=tag.sum(dtype=float)*8.**-level
                use=inside|(tag!=0)
                if not use.any():
                    continue
                ids=leaves[use]
                rho=gas["uold_1"][section][ids]
                tag,inside=tag[use],inside[use]
                assert np.all(rho>0) and np.all((tag/rho>=-1.e-7)&(tag/rho<=1+1.e-7))
                v=np.column_stack([gas[f"uold_{i}"][section][ids] for i in (2,3,4)]) / rho[:,None]*speed_unit
                dp=((xyz[use]+.5)*2.**-level-centre+.5)%1.-.5
                pos=dp*units.box_kpc
                volume=8.**-level
                region.add(rho[inside]*volume,pos[inside],v[inside])
                positive=tag>0
                marked.add(tag[positive]*volume,pos[positive],v[positive])
                outer_mass+=np.maximum(tag[np.max(abs(dp),axis=1)>.45],0.).sum(dtype=float)*volume
                inner_tag+=tag[inside].sum(dtype=float)*volume
    np.testing.assert_allclose(region.mass,(ob/om)*recorded[f"{model}_final"].sum()/256**3,rtol=1.e-9)
    np.testing.assert_allclose(inner_tag,(ob/om)*recorded[f"{model}_final_tagged"].sum()/256**3,rtol=1.e-9)
    np.testing.assert_allclose(signed_tag_mass,marked.mass,rtol=1.e-9)
    # A large mass close to the unwrap boundary would make the global spin ambiguous.
    assert outer_mass/marked.mass < 1.e-9
    if (root.parents[1]/"summary.json").is_file():
        summary=json.loads((root.parents[1]/"summary.json").read_text())
        if "tagged_mass_box" in summary:
            np.testing.assert_allclose(signed_tag_mass,summary["tagged_mass_box"],rtol=1.e-9)
    jt,jr=marked.specific(),region.specific()
    return dict(region_j_xyz=jr.tolist(), tag_j_xyz=jt.tolist(), units="proper kpc km/s",
                region_norm=float(np.linalg.norm(jr)), tag_norm=float(np.linalg.norm(jt)),
                angle_deg=angle(jt,jr),tag_inside_fraction=inner_tag/signed_tag_mass,
                region_tag_fraction=inner_tag/region.mass, unwrap_edge_mass_fraction=outer_mass/marked.mass,
                signed_tag_mass_box=signed_tag_mass)


if __name__=="__main__":
    growth=Path(sys.argv[1])
    ref=json.loads((growth/"growth.json").read_text())
    samples=np.genfromtxt(growth/"cells.csv",delimiter=",",names=True)
    cells=np.column_stack([samples[k] for k in ("ix","iy","iz")]).astype(int)
    assert len(np.unique(cells,axis=0))==len(cells)==ref["cells"]
    result=dict(sample=ref["sample"],aexp=ref["aexp"],redshift=ref["redshift"])
    for m in ("l","q"):
        digest,rel=(growth/f"{m}-snapshot.sha256").read_text().split()
        result[m]=measure((growth/m/rel).resolve(),m,cells,samples,ref)
    print(json.dumps(result,indent=2,allow_nan=False))
