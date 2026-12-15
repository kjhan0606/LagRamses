"""Separate local, longitudinal and finite-difference contributions on fixed periodic cutouts."""
import numpy as np

from analyze_qumond_spherical_reference import A0_CGS, central_divergence, simple_nu_excess_factor


def project_in_place(excess, dx):
    """Orthogonal projection onto the range of the centred gradient on a uniform torus."""
    n = excess.shape[-1]
    if excess.shape!=(3,n,n,n) or n<4 or n%2 or excess.dtype!=np.float64 or not 0<dx<np.inf:
        raise ValueError("Expected an even cubic double-precision vector grid")
    # D2.D2 has symbol -sum(sin(k_i dx)^2)/dx^2. Remove all eight
    # constant/checkerboard modes explicitly, including the Nyquist planes'
    # intersections where rounding sin(pi) would cause a spurious inverse.
    k2 = (np.sin(2*np.pi*np.fft.fftfreq(n))/dx)**2
    k2[[0,n//2]] = 0.
    eigen = k2[:,None,None]+k2[None,:,None]+k2[None,None,:n//2+1]
    potential = np.fft.rfftn(central_divergence(excess,dx))
    potential[eigen==0] = 0.
    np.divide(potential,-eigen,out=potential,where=eigen!=0)
    del eigen
    scalar = np.fft.irfftn(potential,s=(n,n,n),axes=(0,1,2))
    del potential
    for axis in range(3):
        excess[axis] = (np.roll(scalar,-1,axis)-np.roll(scalar,1,axis))/(2*dx)


def sample_controls(newton, dx, a0, sample):
    """Reuse the baryon cube after sampling the Newtonian and QUMOND solutions."""
    g = np.sqrt(np.sum(newton**2,axis=0))
    newton *= simple_nu_excess_factor(g,a0)[None,...]
    del g
    local = sample(newton)
    # The centred derivative vanishes on the entire parity subspace.
    # Its projection is the mean on each of the eight parity classes.
    # Isolate these modes before identifying a transverse contribution.
    for i,j,k in np.ndindex(2,2,2):
        block = newton[:,i::2,j::2,k::2]
        block -= block.mean(axis=(1,2,3),keepdims=True)
    filtered = sample(newton)
    project_in_place(newton,dx)
    return dict(local_vector=local,without_null=filtered,longitudinal=sample(newton))


def ring_controls(baryons, sampled):
    """Centre subtraction and radial projection precede the median for every vector field."""
    gbar = np.median(baryons,axis=1)
    scalar = [float(g*(1+simple_nu_excess_factor(g,A0_CGS/100.))) if g>0 else None for g in gbar]
    out = dict(scalar=scalar)
    for key in ("local_vector","without_null","longitudinal"):
        excess = sampled[key]
        if excess.shape!=baryons.shape or not np.isfinite(excess).all():
            raise ValueError("Unmatched midplane force samples")
        out[key] = np.median(baryons+excess,axis=1).tolist()
    return dict(median_m_s2=out,projection="periodic centred gradient, zero null modes")


def bend_split(cases, control, radii, row, idx):
    """Project a fixed six-ring design without conditioning selection on any intermediate."""
    from rar_zoom_equal_gbar import design
    if not any("field_split" in case for case in cases.values()):
        return None
    weights = design(radii,[row],balance=True)[0,idx]
    stages = ("baryon","scalar","local_vector","without_null","longitudinal","qumond",control)
    result = {}
    for name,case in cases.items():
        if "field_split" not in case or not np.array_equal(case["radii_kpc"],radii):
            raise ValueError("Incomplete or misaligned field split")
        fields = case["fields"]
        extra = case["field_split"]["median_m_s2"]
        values = {}
        for stage in stages:
            g = np.asarray(fields[stage]["median_m_s2"] if stage in fields else extra[stage],float)
            if g.shape!=radii.shape or np.isinf(g).any():
                raise ValueError("Malformed field split")
            values[stage] = g[idx]
        unsupported = [key for key,g in values.items() if not np.all(g>0)]
        if unsupported:
            result[name] = dict(status="undefined_log",unsupported=unsupported)
            continue
        logs = {key:np.log10(g) for key,g in values.items()}
        def difference(left,right):
            return float(weights @ (logs[left]-logs[right]))
        terms = dict(scalar_enhancement=difference("scalar","baryon"),
                     vector_minus_scalar=difference("local_vector","scalar"),
                     null_removal=difference("without_null","local_vector"),
                     transverse_removal=difference("longitudinal","without_null"),
                     solver_minus_longitudinal=difference("qumond","longitudinal"),
                     baryon_minus_control=difference("baryon",control))
        gap = difference("qumond",control)
        np.testing.assert_allclose(sum(terms.values()),gap,rtol=1.e-12,atol=1.e-13)
        result[name] = dict(status="measured",terms_dex=terms,qumond_minus_control_dex=gap)
    return dict(control=control,weights=weights.tolist(),cases=result)
