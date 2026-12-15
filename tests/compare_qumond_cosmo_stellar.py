"""Separate the force law and the evolving baryon distribution at common epochs."""
import json
from pathlib import Path
import sys

import numpy as np

from check_qumond_cosmo_step import BOX_MPC, H0, OMEGA, read_epoch, records

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"provenance/tools"))
from paired_composite import reconstruct

TERMS = ("total","fixed_qumond_baryons","newtonian_redistribution")


def birth_cells(step,leaves,ledgers):
    """Pair the mass formed in physical donor cells, independent of particle numbering."""
    masses = []
    for rows,events in zip(leaves,ledgers,strict=True):
        index = {cell:i for i,cell in enumerate(rows[:,0])}
        formed = np.zeros(len(rows))
        for event in events[events[:,0]==step]:
            j = index[event[2]]
            if event[1]!=rows[j,1] or formed[j] or event[6]<=0:
                raise ValueError("Invalid or duplicate birth on paired grid")
            formed[j] = event[6]
        masses.append(formed)
    return masses


def birth_overlap(step,leaves,ledgers):
    n,q = birth_cells(step,leaves,ledgers)
    return dict(common_cells=int(np.count_nonzero((n>0)&(q>0))),
                newtonian_only_cells=int(np.count_nonzero((n>0)&(q==0))),
                qumond_only_cells=int(np.count_nonzero((n==0)&(q>0))),
                shared_mass_code=float(np.minimum(n,q).sum()),
                qumond_minus_newtonian_mass_code=float((q-n).sum()),
                absolute_cell_mass_difference_code=float(abs(q-n).sum()))


def external_birth_overlap(step,leaves,ledgers):
    """Compare the two stellar histories with and without the imposed field."""
    n,e,z = birth_cells(step,leaves,ledgers)
    common = np.minimum(e,z)
    excess = e-common
    lost = z-common
    return dict(three_way_shared_mass_code=float(np.minimum(n,common).sum()),
                shared_mass_code=float(common.sum()),
                imposed_only_cells=int(np.count_nonzero((e>0)&(z==0))),
                zero_only_cells=int(np.count_nonzero((e==0)&(z>0))),
                imposed_excess_mass_code=float(excess.sum()),
                zero_excess_mass_code=float(lost.sum()),
                imposed_minus_zero_mass_code=float((e-z).sum()),
                absolute_cell_mass_difference_code=float(abs(e-z).sum()))


def decompose(n, q, coeff, a0, external, unit):
    """Use the Newtonian solve on Q's own gas and stellar mass as the intermediate field."""
    np.testing.assert_array_equal(n[:,1:6],q[:,1:6])
    np.testing.assert_array_equal(n[:,7],n[:,8])
    if np.any(n[:,9]) or a0<=0 or not np.isfinite(unit) or unit<=0:
        raise ValueError("Unexpected gravity branch or acceleration unit")
    nr,nn,_,rn = reconstruct(n,coeff,0.,np.zeros(3))
    qr,nq,qq,rq,ext = reconstruct(q,coeff,a0,external,split_external=True)
    volume = q[:,5]**3
    np.testing.assert_allclose(volume.sum(),1.,atol=1.e-13,rtol=0.)
    fixed = (qq-nq)*unit
    moved = (nq-nn)*unit
    gap = (q[:,10:13]-n[:,10:13])*unit
    def rms(x):
        return float(np.sqrt(volume @ np.sum(x.reshape(len(volume),-1)**2,axis=1)))
    closure = rms(gap-fixed-moved)
    if closure>1.1e-11*unit*(rms(qq)+rms(nn)):
        raise ValueError("Reconstructed terms disagree with the exported acceleration gap")
    # A small difference between converged Newtonian solves may still be
    # dominated by their residuals. Compare in Poisson source space only.
    density = q[:,6]-n[:,6]
    signal = coeff*rms(density-volume@density)
    residual = rms(rq-rn)
    cross = float(volume @ np.sum(fixed*moved,axis=1))
    report = dict(rms_cm_s2=dict(total=rms(gap),fixed_qumond_baryons=rms(fixed),
                                 newtonian_redistribution=rms(moved),closure=closure),
                  signed_inner_product_cm2_s4=cross,
                  density_difference_rms_code=rms(density),
                  poisson_difference=dict(source_rms_code=signal,residual_rms_code=residual,
                                          residual_over_source=residual/signal if signal else None),
                  relative_operator_errors=dict(newtonian=nr["relative_l2"],qumond=qr["relative_l2"]))
    imposed = ext*unit
    isolated = fixed-imposed
    report["fixed_mass_external_split"] = dict(
        zero_field_minus_newtonian_rms_cm_s2=rms(isolated),
        imposed_minus_zero_field_rms_cm_s2=rms(imposed),
        signed_inner_product_cm2_s4=float(volume @ np.sum(isolated*imposed,axis=1)),
        poisson_relative_residual=qr["external_source_relative_residual"])
    return report,(gap,fixed,moved)


def history_split(q,z,coeff,a0,external,unit,initial):
    """Both QUMOND histories at the same epoch. Use imposed-run mass as bridge."""
    np.testing.assert_array_equal(q[:,1:6],z[:,1:6])
    if initial:
        np.testing.assert_array_equal(q[:,6:8],z[:,6:8])
    reconstruct(z,coeff,a0,np.zeros(3))
    _,_,_,_,instant = reconstruct(q,coeff,a0,external,split_external=True)
    volume = q[:,5]**3
    total = (q[:,10:13]-z[:,10:13])*unit
    instant *= unit
    history = total-instant
    def rms(field):
        return float(np.sqrt(volume@np.sum(field**2,axis=1)))
    return dict(imposed_minus_zero_rms_cm_s2=rms(total),
                instantaneous_rms_cm_s2=rms(instant),
                redistribution_at_zero_field_rms_cm_s2=rms(history),
                signed_inner_product_cm2_s4=float(volume@np.sum(history*instant,axis=1)),
                density_difference_rms_code=rms(q[:,6:7]-z[:,6:7]))


def compare(root,steps,*,zero=False):
    """Run after both per-case audits. Never interpolate across unequal stellar epochs."""
    modes = [root/name for name in ("newtonian","qumond")]
    nml, qml = [(case/"effective.nml").read_text() for case in modes]
    if nml.count("use_mond=.false.")!=1 or nml.replace("use_mond=.false.","use_mond=.true.")!=qml:
        raise ValueError("Paired inputs differ outside the gravity switch")
    if zero:
        from prepare_qumond_cosmo_stellar import without_external
        modes.append(root/"qumond_zero")
        if (modes[-1]/"effective.nml").read_text()!=without_external(qml):
            raise ValueError("Zero-field inputs differ outside the external vector")
    logs = [(case/"run.log").read_text() for case in modes]
    clocks = [records(log,"RAR_QUMOND_SSP_CLOCK_V1",6) for log in logs]
    births = [records(log,"RAR_STELLAR_BIRTH_V1",13) for log in logs]
    for clock in clocks:
        np.testing.assert_array_equal(clock[:,0],np.arange(steps))
    out = dict(control="Newtonian baryons",external_field="0.5 a0 along +y in QUMOND only",
               common_epochs=[],first_unmatched_step=None,models=[p.name for p in modes],
               expected_epochs=2*steps+1)
    h = float(np.float32(H0))
    for i in range(2*steps+1):
        k = (i-1)//2
        n,q,*control = [read_epoch(case/f"composite_epoch_{i:05d}_leaf.tsv") for case in modes]
        a,t,const,_ = q
        if (any(case[:2]!=(a,t) for case in [n,*control]) or
                (i and any(not np.array_equal(clocks[0][k],clock[k]) for clock in clocks[1:]))):
            if not i:
                raise ValueError("Different starting epochs")
            out["first_unmatched_step"] = k
            out["unmatched_epoch"] = dict(index=i, by_model={
                path.name:dict(aexp=float(case[0]),time=float(case[1]),clock=clock[k].tolist())
                for path,case,clock in zip(modes,[n,q,*control],clocks,strict=True)})
            break
        unit = a*BOX_MPC*3.08e24/(a*a*3.08e24/(h*1.e5))**2
        coeff = 1.5*float(np.float32(OMEGA))*a
        a0 = 1.2e-8/unit
        np.testing.assert_allclose(n[2],[coeff,0.,0.,0.,0.],rtol=2.e-12,atol=0.)
        np.testing.assert_allclose(const,[coeff,a0,0.,.5*a0,0.],rtol=2.e-12,atol=0.)
        # Storage IDs can differ across processes. Match physical leaves.
        left,right = [rows[np.lexsort(rows[:,1:5].T)] for rows in (n[3],q[3])]
        if not i:
            np.testing.assert_array_equal(left[:,1:8],right[:,1:8])
            geometry = left[:,1:6]
        np.testing.assert_array_equal(left[:,1:6],geometry)
        row,fields = decompose(left,right,coeff,const[1],const[2:],unit)
        if zero:
            _,_,zc,zrows = control[0]
            np.testing.assert_allclose(zc,[coeff,a0,0.,0.,0.],rtol=2.e-12,atol=0.)
            z = zrows[np.lexsort(zrows[:,1:5].T)]
            row["external_history"] = history_split(right,z,coeff,const[1],const[2:],unit,i==0)
            row["zero_minus_newtonian_rms_cm_s2"] = float(np.sqrt(
                (left[:,5]**3)@np.sum(((z[:,10:13]-left[:,10:13])*unit)**2,axis=1)))
        phase = "initial" if not i else ("before_sources" if i%2 else "after_sources")
        row.update(step=k if i else None,phase=phase,aexp=a,
                   elapsed_myr=1000*float(clocks[0][:k+1,5].sum()))
        if i%2:
            before = fields
        elif i:
            row["birth_overlap"] = birth_overlap(k,(left,right),births[:2])
            if zero:
                row["external_birth_overlap"] = external_birth_overlap(k,(left,right,z),births)
            row["source_update_rms_change_cm_s2"] = {
                key:float(np.sqrt((left[:,5]**3) @ np.sum((post-pre)**2,axis=1)))
                for key,post,pre in zip(TERMS,fields,before,strict=True)}
        out["common_epochs"].append(row)
    out["complete"] = len(out["common_epochs"])==out["expected_epochs"]
    return out


if __name__=="__main__":
    import argparse
    cli = argparse.ArgumentParser()
    cli.add_argument("root",type=Path)
    cli.add_argument("steps",type=int)
    cli.add_argument("--zero-field",action="store_true")
    args = cli.parse_args()
    report = compare(args.root,args.steps,zero=args.zero_field)
    print(json.dumps(report,indent=2,allow_nan=False))
    if not report["complete"]:
        raise SystemExit("Stellar clocks diverged. Only partial paired results are available.")
