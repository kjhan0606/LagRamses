"""Split simultaneous mesh changes into Newtonian and extra vector fields."""
import numpy as np
from paired_composite import reconstruct
from rar_amr_remap_inventory import integrate_on_common_cells


def stage_change(paths, expected, reference):
    fields, checks = [], []
    for path in paths:
        with path.open() as stream:
            header = [next(stream).split() for _ in range(3)]
            if [line[:2] for line in header] != [["#","constants"],["#","source_aexp"],["#","epoch"]]:
                raise ValueError("Unknown composite epoch format")
            coeff, a0, *external = map(float,header[0][2:])
            np.testing.assert_allclose([*map(float,header[2][2:]),float(header[1][2])],expected,
                                       rtol=1e-13,atol=1.e-14)
            if fields and header!=previous:
                raise ValueError("Epoch or physical constants changed across remap")
            previous = header
            rows = np.loadtxt(stream)
        report, gn, gq, _ = reconstruct(rows,coeff,a0,external)
        checks.append(report["relative_l2"])
        h = rows[:,5]
        keys = list(zip(rows[:,1].astype(int),*np.floor(rows[:,2:5]/h[:,None]).astype(int).T))
        fields.append(dict(zip(keys,np.column_stack((gn,gq,rows[:,6],rows[:,9]))*h[:,None]**3)))
    before,after = (integrate_on_common_cells(*order) for order in (fields,fields[::-1]))
    keys = sorted(before)
    if before.keys()!=after.keys():
        raise ValueError("Common partition mismatch")
    volume = np.exp2(-3.*np.array([key[0] for key in keys]))
    np.testing.assert_allclose(volume.sum(),1.,atol=1e-14,rtol=0.)
    x,y = (np.stack([f[key] for key in keys])/volume[:,None] for f in (before,after))
    def dot(a,b):
        return float(volume@np.sum(a*b,axis=1))
    def norm(a):
        return dot(a,a)**.5
    n,q = x[:,:3],x[:,3:6]
    dn,dq = y[:,:3]-n,y[:,3:6]-q
    extra = dq-dn
    power = dot(dq,dq)
    if min(norm(n),norm(q),norm(q-n),norm(extra),norm(dn),power)<=0.:
        raise ValueError("Degenerate change")
    terms = [dot(dn,dn)/power,dot(extra,extra)/power,2*dot(dn,extra)/power]
    np.testing.assert_allclose(sum(terms),1.,rtol=1e-13,atol=0.)
    np.testing.assert_allclose(norm(dq)/norm(q),reference,rtol=1e-11,atol=0.)
    return dict(newton_relative=norm(dn)/norm(n),extra_relative=norm(extra)/norm(q-n),
                total_relative=norm(dq)/norm(q),cosine=dot(dn,extra)/(norm(dn)*norm(extra)),
                squared_change_fractions=dict(newton=terms[0],extra=terms[1],cross=terms[2]),
                baryonic_mass_L1=float(volume@abs(y[:,6]-x[:,6])),
                phantom_mass_L1=float(volume@abs(y[:,7]-x[:,7])),
                operator_residuals=checks)
