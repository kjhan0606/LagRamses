"""Shared native errors for log acceleration contrasts on the DDO 154 pilot."""
import numpy as np


def log_bounds(q,n,mass,pressure,w,rows):
    """Enclose the unweighted NFW minus QUMOND bend loss and retain feasible witnesses."""
    q,n,mass,pressure,w = [np.asarray(x,float) for x in (q,n,mass,pressure,w)]
    vr,er,vd,ed = rows[:,[2,3,8,9]].T
    if (q.ndim!=1 or q.shape!=n.shape or mass.shape!=pressure.shape or mass.shape!=(len(q),len(vr))
            or w.ndim!=2 or w.shape[1]!=len(q) or not len(w) or np.any(mass<0)
            or not all(np.isfinite(x).all() for x in (q,n,mass,pressure,w,vr,er,vd,ed))
            or min(er)<0 or min(ed)<0 or min(vr-er)<0 or min(vd-ed)<0):
        raise ValueError("Invalid native error domain")
    # Freeze dispersion in the equilibrium closure, including in stored witnesses.
    if not pressure.any():
        ed = np.zeros_like(ed)
    y = mass@vr**2
    # In squared-speed coordinates the box is affine around its midpoint.
    a,b = -pressure@(ed**2),mass@(er**2)
    p,r = -pressure*(2*vd*ed),mass*(2*vr*er)
    Q,N,Y = q+a,n+a,y+b
    dp,dr = abs(p).sum(axis=1),abs(r).sum(axis=1)
    if min(np.min(np.minimum(Q,N)-dp),np.min(Y-dr))<=0:
        return dict(status="nonpositive_in_box")
    def score(x,z,o):
        return float((w@np.log10(z/x))@(w@(np.log10(z/o)+np.log10(x/o))))
    d = w@np.log10(N/Q)
    s = w@(np.log10(N/Y)+np.log10(Q/Y))
    ln = np.log(10.)
    # D and S are the difference and sum of model residual vectors.
    D = w@((1/N-1/Q)[:,None]*p)/ln
    S = w@((1/N+1/Q)[:,None]*p)/ln
    T = -2*w@((1/Y)[:,None]*r)/ln
    gp,gr = s@D+d@S,d@T

    def remainder(x,h):
        u = np.array([-h,h])/x
        return (np.log1p(u)-u)/ln

    # Difference of two log remainders is monotone on each side of zero
    # because both models receive the same absolute pressure change.
    eq,en,ey = remainder(Q,dp),remainder(N,dp),remainder(Y,dr)
    ediff = abs(w)@abs(en-eq).max(axis=0)
    esum = abs(w)@(abs(en+eq).max(axis=0)+2*abs(ey).max(axis=0))
    rd = abs(D).sum(axis=1)+ediff
    rs = abs(S).sum(axis=1)+abs(T).sum(axis=1)+esum
    err = abs(s)@ediff+abs(d)@esum+rd@rs
    radius = abs(gp).sum()+abs(gr).sum()+err
    center = float(d@s)
    nominal = score(q,n,y)
    trials = []
    for sign in (-1,1):
        u,v = sign*np.sign(gp),sign*np.sign(gr)
        dispersion = np.sqrt(vd**2+ed**2+2*vd*ed*u)
        rotation = np.sqrt(vr**2+er**2+2*vr*er*v)
        shift = -pressure@(dispersion**2-vd**2)
        loss = score(q+shift,n+shift,mass@rotation**2)
        trials.append(dict(rotation_kms=rotation.tolist(),dispersion_kms=dispersion.tolist(),loss_dex2=loss))
    values = [nominal,center]+[t["loss_dex2"] for t in trials]
    if not np.isfinite([*values,radius]).all():
        raise ValueError("Nonfinite log comparison")
    pad = 1.e-12*max(1.,abs(center)+radius)
    lo,hi = center-radius-pad,center+radius+pad
    if min(values)<lo or max(values)>hi:
        raise ArithmeticError("Feasible point outside log enclosure")
    status = ("qumond" if lo>0 else "nfw" if hi<0 else
              "reversal" if min(values)<-pad and max(values)>pad else "undetermined")
    return dict(status=status,nominal_dex2=nominal,midpoint_dex2=center,outer_dex2=[lo,hi],
                nonlinear_bound_dex2=float(err),trials=trials)
