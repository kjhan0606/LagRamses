"""G451 phases and the regular common and relative BIMOND responses.

This is a linear transfer test on a shared matter background. The relative
solution is normalized at the END, separately for each shell. Its enormous
growth would otherwise drive a generic initial condition out of linear theory.
"""
import json
from pathlib import Path
import sys
import time

import mpmath as mp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from music_modes import read_periodic, decompose
from test_chart_fft import bind
from bimond_shared_dust import SharedDust
from bimond_dust_growth import RegularMatterMode

START = ".01"
END = ".011699877790578905"


def units():
    h0 = mp.mpf("67.36")
    return 25/(h0/100), 3*(h0/mp.mpf("299792.458"))**2*mp.mpf(".0493017")


def axis_check(noise, modes, planes, radius):
    """Compare to independent MUSIC full-box plane sums before GRAFIC rounding."""
    n = len(noise)
    if planes.shape != (n,4) or not np.array_equal(planes[:,0],np.arange(n)):
        raise ValueError("Invalid archived plane table")
    gas = np.fft.rfft(planes[:,1:],axis=0)[1:radius+1]/n**3
    raw = np.array([np.fft.rfft(noise.mean(axis=tuple(d for d in range(3) if d!=j)),
                               norm="forward")[1:radius+1] for j in range(3)]).T
    lookup = dict(zip(map(tuple,modes.xyz),modes.coefficient,strict=True))
    cache = np.array([[lookup[tuple(k*axis)] for axis in np.eye(3,dtype=int)]
                      for k in range(1,radius+1)])
    # Restore the sample-centre phase. Fit one signed real gain per k.
    cache *= np.exp(1j*np.pi*np.arange(1,radius+1)[:,None]/n)
    np.testing.assert_allclose(cache,raw,atol=1.e-12*np.max(abs(raw)),rtol=1.e-12)
    gain = np.sum((gas*cache.conj()).real,axis=1)/np.sum(abs(cache)**2,axis=1)
    residual = np.linalg.norm(gas-gain[:,None]*cache,axis=1)/np.linalg.norm(gas,axis=1)
    return dict(relative_residual=residual.tolist(), signed_gain=gain.tolist())


def basis(shell, relative):
    """Independent analytic endpoints and face amplitudes, in Mpc with c=1."""
    box, mass = units()
    a0, a1 = mp.mpf(START), mp.mpf(END)
    k = 2*mp.pi*mp.sqrt(int(shell))/box
    model = SharedDust(mass,0,k)
    first = RegularMatterMode.at(model,a0)
    final = RegularMatterMode.at(model,a1)
    # Per unit of the discrete white noise, an arbitrary small endpoint count.
    # For the common solution count = -2 k^2 a Psi / mass.
    target = mp.mpf("1e-14")
    psi = 0 if relative else -target*mass/(2*k**2*a1)

    def state(a):
        wave = RegularMatterMode.at(model,a)
        d = target*mp.exp(wave.log_gain_from(final)) if relative else 0
        return wave.state(psi,d)

    endpoint = model.ordinary_volume_chart(a1,[state(a1)])
    amp = []
    for sector in ("ordinary","twin"):
        def drift(a):
            rows = model.ordinary_volume_chart(a,[state(a)])
            return a*a*rows[sector+"_dz_dtau"][0]/box
        acc = a1**3*final.h*mp.diff(drift,a1)
        amp.append([-endpoint[sector+"_count"][0]/(k*box),drift(a1),acc])
    initial = np.array(state(a0),float)
    if relative and np.any(abs(initial[2:]) < np.finfo(float).tiny):
        raise FloatingPointError("Relative initial mode is outside the normal float64 range")
    return initial, np.array(state(a1),float), np.array(amp,float), float(final.log_gain_from(first)/mp.log(10))


def check_grid(modes, mesh, relative, steps):
    box, mass = units()
    _, advance, _, direct = bind()
    shells, take = np.unique(modes.shell,return_inverse=True)
    tables = {int(s):basis(s,relative) for s in shells}
    xyz,phase,initial = modes.attach({s:t[0] for s,t in tables.items()})
    scale = 2*abs(modes.coefficient)
    exact = np.stack([tables[s][1] for s in shells])[take]*scale[:,None]
    amp = np.stack([tables[s][2] for s in shells])[take]*scale[:,None,None]
    indices = np.random.default_rng(451).integers(0,mesh,size=(37,3),dtype=np.int32)
    reference = np.empty((len(indices),2,10))
    assert direct(mesh,len(indices),len(xyz),indices,xyz,phase,amp,reference)==0
    active = slice(2,4) if relative else slice(0,2)
    quiet = slice(0,2) if relative else slice(2,4)
    grid = np.empty((mesh,mesh,mesh,2,10))
    results = []
    for count in steps:
        state = initial.copy()
        t = time.perf_counter()
        status = advance(float(START),float(END),float(mass),0.,float(box),mesh,
                         len(xyz),xyz,phase,count,state,grid)
        assert status==0, (status, relative, count)
        elapsed = time.perf_counter()-t
        np.testing.assert_array_equal(state[:,quiet],0.)
        assert np.all(exact[:,active]!=0)
        errors = np.max(abs(state[:,active]/exact[:,active]-1),axis=1)
        samples = grid[tuple(indices[:,::-1].T)]
        refmax = np.max(abs(reference),axis=0)
        assert np.all(refmax>0)
        field_error = np.max(abs(samples-reference),axis=0)/refmax
        # Independent check of all resolved count coefficients, including
        # the phase from the shift between input and output cell centres.
        measured = np.fft.fftn(grid[...,0],axes=(0,1,2),norm="forward")[tuple(xyz[:,::-1].T)]
        window = np.prod(np.sinc(xyz/mesh),axis=1)
        predicted = (-np.pi*np.sqrt(modes.shell)*window
                     *np.exp(1j*(phase+np.pi*xyz.sum(axis=1)/mesh)))[:,None]*amp[:,:,0]
        field_l2 = np.linalg.norm(measured-predicted,axis=0)/np.linalg.norm(predicted,axis=0)
        if not relative:
            np.testing.assert_array_equal(grid[...,0,:],grid[...,1,:])
        results.append(dict(steps=count,seconds=elapsed,max_mode_error=float(errors.max()),
                            worst_shell=int(modes.shell[errors.argmax()]),
                            count_fourier_relative_l2=field_l2.tolist(),
                            sampled_field_errors=field_error.tolist()))
    if relative:
        assert results[-1]["max_mode_error"]<results[0]["max_mode_error"]/10
    tol = 1.e-6 if relative else 1.e-9
    assert max(errors.max(),field_error.max(),field_l2.max())<tol,results
    return results, dict(xyz=xyz,phase=phase,initial=initial,final=state,analytic=exact,
                         shells=shells,log10_gain=np.array([tables[s][3] for s in shells]))


def main(ic,planes):
    mp.mp.dps = 45
    n, mesh, radius = 256,32,8
    left, right = (ic/name/"wnoise_0008.bin" for name in ("l","q"))
    assert left.samefile(right)
    noise = read_periodic(left,n)
    modes = decompose(noise,mesh,radius)
    assert len(modes.xyz)==1054
    axes = axis_check(noise,modes,np.loadtxt(planes),radius)
    Path("axis.json").write_text(json.dumps(axes,indent=2,allow_nan=False)+"\n")
    assert max(axes["relative_residual"])<1.e-5, axes
    origin = json.loads((ic/"phase_prefix.json").read_text())["8"]["candidate_origin"]
    assert origin==[110,-98,-56]
    result = dict(input_n=n,mesh=mesh,radius=radius,conjugate_pairs=len(modes.xyz),
                  origin_in_parent_cells=origin,frame="shifted MUSIC box",
                  common_and_relative_endpoint_response_per_unit_noise=1.e-14,
                  cosmological_normalization=False,vacuum=0,box_mpc=float(units()[0]),
                  mass_per_sector_mpc_minus2=float(units()[1]),start=float(START),end=float(END))
    for name,relative,steps in (("common",False,(4096,)),("relative",True,(16384,32768))):
        result[name],data = check_grid(modes,mesh,relative,steps)
        np.savez(name+".npz",**data)
    result["relative_log10_gain_range"] = [float(data["log10_gain"].min()),float(data["log10_gain"].max())]
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":
    assert __debug__
    main(*map(Path,sys.argv[1:]))
