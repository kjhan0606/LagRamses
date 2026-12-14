"""Opposite-ray baryon matching and local scalar RAR control, without measured velocities."""
import numpy as np

from ngc1744_rar import RADII, PHI, contrast_weights, empirical_rar
from ddo52_fixed_field import write_csv
from ddo52_local_response import scalar_simple
from ddo52_vector_response import local_projection

KEYS = ("morphology","frame","inner_kpc","middle_kpc","outer_kpc")
TERMS = ("empirical_minus_newton","qumond_minus_empirical","qumond_minus_nfw",
         "simple_minus_empirical","vector_minus_simple","origin_order","qumond_minus_local")


def contrasts(fields):
    triplets, weights = contrast_weights(np.log10(RADII), 2)
    rays = (np.array([0,32])[:,None] + np.arange(-5,6)) % 64
    for morph in ("resolved","circular"):
        for frame, suffix in (("raw",""),("origin_subtracted","_relative")):
            def pairs(model):
                radial = fields[morph+"_"+model+suffix][0]
                if radial.shape != (len(RADII),64) or not np.isfinite(radial).all():
                    raise ValueError("Invalid ring samples")
                return radial[:,rays]

            baryons = pairs("newton")
            q = pairs("qumond")
            halo = pairs("nfw")
            # Stored local fields apply nu before the origin subtraction.
            stored = pairs("local")
            tangent = fields[morph+"_newton"+suffix][1][:,rays]
            projected = local_projection(baryons,tangent)
            if not suffix:
                np.testing.assert_allclose(projected,stored,rtol=1e-12,atol=1e-24)
            for idx,w in zip(triplets,weights,strict=True):
                def bend(values):
                    return float(w @ (values[:,0,:]-values[:,1,:]).mean(axis=1))

                g = baryons[idx]
                valid = np.all(g > 0)
                mismatch = leakage = residual = None
                law = geometry = None
                order = bend(stored[idx]-projected[idx])
                field = bend(q[idx]-stored[idx])
                gap = bend(q[idx]-halo[idx])
                if valid:
                    mismatch = float(np.max(np.abs(np.log10(g[:,0,:])-np.log10(g[:,1,:]))))
                    local = empirical_rar(g)
                    leakage = bend(local-g)
                    residual = bend(q[idx]-local)
                    simple = scalar_simple(g)
                    law = bend(simple-local)
                    geometry = bend(projected[idx]-simple)
                    np.testing.assert_allclose(residual+leakage,gap,rtol=1e-10,atol=1e-23)
                    np.testing.assert_allclose(law+geometry+order+field,residual,rtol=1e-10,atol=1e-23)
                yield (morph,frame,*RADII[idx]), (mismatch,leakage,residual,gap,law,geometry,order,field)


def summarize(tables):
    if not tables:
        raise ValueError("No scenarios")
    for group in zip(*tables.values(),strict=True):
        key = group[0][0]
        if any(k != key for k,_ in group):
            raise ValueError("Different apertures")
        valid = [v for _,v in group if v[0] is not None]
        complete = len(valid)==len(group)
        worst = max(v[0] for v in valid) if complete else None
        row = dict(zip(KEYS,key,strict=True))
        row.update(scenarios=len(group),valid=len(valid),max_ray_mismatch_dex=worst,
                   worst_scenario=list(tables)[np.argmax([v[0] for v in valid])] if complete else None)
        for tag,tolerance in (("003",.03),("005",.05)):
            row["matched_"+tag] = sum(v[0] <= tolerance for v in valid)
            row["all_matched_"+tag] = complete and worst <= tolerance
        for j,name in enumerate(TERMS,1):
            values = [v[j] for _,v in group]
            ready = None not in values
            row[name+"_min_m_s2"] = min(values) if ready else None
            row[name+"_max_m_s2"] = max(values) if ready else None
            row[name+"_same_sign"] = (min(values)>0 or max(values)<0) if ready else None
        yield row


def match_report(roots,cases,output):
    tables = {}
    for label,root in roots.items():
        for case in cases:
            with np.load(root/case/"fields/fields.npz") as fields:
                np.testing.assert_array_equal(fields["radius_kpc"],RADII)
                np.testing.assert_array_equal(fields["phi_rad"],PHI)
                tables[label+"_"+case] = list(contrasts(fields))
    # Keep signed terms paired. Extrema over settings need not occur together.
    details = []
    for scenario,rows in tables.items():
        for key,(mismatch,*values) in rows:
            row = dict(zip(KEYS,key,strict=True))
            row.update(scenario=scenario,max_ray_mismatch_dex=mismatch)
            row.update({name+"_m_s2":v for name,v in zip(TERMS,values,strict=True)})
            details.append(row)
    write_csv(output/"ray_terms.csv",details)
    write_csv(output/"ray_matching.csv",list(summarize(tables)))
