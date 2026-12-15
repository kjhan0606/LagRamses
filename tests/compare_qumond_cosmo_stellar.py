"""Separate the force law and the evolving baryon distribution at common epochs."""
import json
from pathlib import Path
import sys

import numpy as np

from check_qumond_cosmo_step import BOX_MPC, H0, OMEGA, read_epoch, records

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"provenance/tools"))
from paired_composite import reconstruct

TERMS = ("total","fixed_qumond_baryons","newtonian_redistribution")


def birth_overlap(step,leaves,ledgers):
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
    n,q = masses
    return dict(common_cells=int(np.count_nonzero((n>0)&(q>0))),
                newtonian_only_cells=int(np.count_nonzero((n>0)&(q==0))),
                qumond_only_cells=int(np.count_nonzero((n==0)&(q>0))),
                shared_mass_code=float(np.minimum(n,q).sum()),
                qumond_minus_newtonian_mass_code=float((q-n).sum()),
                absolute_cell_mass_difference_code=float(abs(q-n).sum()))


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


def compare(root,steps):
    """Run after both per-case audits. Never interpolate across unequal stellar epochs."""
    modes = [root/name for name in ("newtonian","qumond")]
    nml, qml = [(case/"effective.nml").read_text() for case in modes]
    if nml.count("use_mond=.false.")!=1 or nml.replace("use_mond=.false.","use_mond=.true.")!=qml:
        raise ValueError("Paired inputs differ outside the gravity switch")
    logs = [(case/"run.log").read_text() for case in modes]
    clocks = [records(log,"RAR_QUMOND_SSP_CLOCK_V1",6) for log in logs]
    births = [records(log,"RAR_STELLAR_BIRTH_V1",13) for log in logs]
    for clock in clocks:
        np.testing.assert_array_equal(clock[:,0],np.arange(steps))
    out = dict(control="Newtonian baryons",external_field="0.5 a0 along +y in QUMOND only",
               common_epochs=[],first_unmatched_step=None)
    h = float(np.float32(H0))
    for i in range(2*steps+1):
        k = (i-1)//2
        n,q = [read_epoch(case/f"composite_epoch_{i:05d}_leaf.tsv") for case in modes]
        a,t,const,_ = q
        if n[:2]!=(a,t) or (i and not np.array_equal(clocks[0][k],clocks[1][k])):
            if not i:
                raise ValueError("Different starting epochs")
            out["first_unmatched_step"] = k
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
        phase = "initial" if not i else ("before_sources" if i%2 else "after_sources")
        row.update(step=k if i else None,phase=phase,aexp=a,
                   elapsed_myr=1000*float(clocks[0][:k+1,5].sum()))
        if i%2:
            before = fields
        elif i:
            row["birth_overlap"] = birth_overlap(k,(left,right),births)
            row["source_update_rms_change_cm_s2"] = {
                key:float(np.sqrt((left[:,5]**3) @ np.sum((post-pre)**2,axis=1)))
                for key,post,pre in zip(TERMS,fields,before,strict=True)}
        out["common_epochs"].append(row)
    return out


if __name__=="__main__":
    print(json.dumps(compare(Path(sys.argv[1]),int(sys.argv[2])),indent=2,allow_nan=False))
