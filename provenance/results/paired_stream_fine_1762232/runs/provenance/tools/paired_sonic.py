"""Postprocess the fixed 16/32 AMR adiabatic comparison. No snapshot input."""
from pathlib import Path
import csv
import json
import sys
import numpy as np
import paired_growth as growth


def ledger(log, n, limited, *, base=4):
    if base not in (4,5,6,7):
        raise ValueError("Unsupported AMR pair")
    levels = (base,base+1)
    factor = 8**(base-4)
    counts = {base:4032*factor,base+1:512*factor}
    records = {}
    hits = trials = 0
    for line in log.splitlines():
        if line.startswith("RAR_SONIC_SLOPE_V1 "):
            h, count = map(int, line.split()[1:])
            if not 0 <= h <= count or count <= 0 or count % 8:
                raise ValueError("Bad slope count")
            hits += h
            trials += count
        if line.startswith("RAR_SONIC_BUDGET "):
            tok = line.split()
            step, lev, phase, cells = map(int, tok[1:5])
            v = np.array(tok[5:], float)
            key = step, lev, phase
            if (key in records or lev not in levels or cells != counts[lev]
                    or v.shape != (9,) or not np.isfinite(v).all()
                    or min(v[0], v[4], v[5], v[6], v[7]) <= 0 or v[8] < v[7]):
                raise ValueError("Invalid phase or thermal sign")
            records[key] = v
    # At the terminal call both buffers are prepared, without a transport step.
    expected = {(s, l, p) for s in range(n+1) for l in levels
                for p in range(5 if s<n else 2)}
    if set(records) != expected or trials != (n*4608*factor if limited else 0):
        raise ValueError(f"Incomplete stages or counts {trials} for {n}")
    phases = np.array([[[records[s,l,p] for l in levels] for p in range(5)]
                       for s in range(n)])
    entry = np.array([[records[s,l,0] for l in levels] for s in range(n+1)])
    # Sum the two disjoint leaf sets before differencing the conserved fields.
    total = phases[..., :7].sum(2)
    begin = entry[:,:,:7].sum(1)
    changes = np.diff(np.concatenate((total,begin[1:,None]),axis=1),axis=1)
    flux = changes[:,1]
    scale = total[:,1]
    errs = [max(abs(flux[:,0])/scale[:,0]),
            max(np.sum(abs(flux[:,1:4]),axis=1)/scale[:,6]),
            max(abs(flux[:,4])/scale[:,4])]
    if max(errs)>1.e-10:
        raise ValueError(f"Nonconservative flux {errs}")
    other = changes[:,[0,2,3,4]]
    dE = begin[-1,4]-begin[0,4]
    np.testing.assert_allclose(np.sum(changes[:,:,4]),dE,rtol=0,atol=1.e-12*begin[0,4])
    thermal = begin[:,5]
    stat = dict(hits=hits,trials=trials,limited_fraction=hits/trials if trials else None,
                min_phase_thermal=min(v[7] for v in records.values()),
                mass_flux_error=errs[0],momentum_flux_error=errs[1],energy_flux_error=errs[2],
                relative_energy_change=dE/begin[0,4],
                relative_flux_energy=flux[:,4].sum()/begin[0,4],
                relative_nonflux_energy=other[:,:,4].sum()/begin[0,4],
                max_nonflux_thermal_change_over_initial=np.max(abs(other[:,:,5]))/thermal[0],
                final_to_initial_thermal=thermal[-1]/thermal[0])
    return stat, entry


def leaf_keys(lev,base=4):
    m = 2**lev
    keys = np.arange(m**3)
    central = np.logical_and.reduce([((keys//d)%m >= 3*m//8) &
                                     ((keys//d)%m < 5*m//8) for d in (1,m,m*m)])
    return keys[central if lev == base+1 else ~central]


def entropy(raw, n, entry, *, base=4, ordered=False):
    if raw.shape!=(9088*8**(base-4),5) or not np.isfinite(raw).all() or raw[:,3:].min()<=0:
        raise ValueError("Invalid entropy history")
    parts = []
    witness = []
    for j,lev in enumerate((base,base+1)):
        pair = []
        for s in (0,n):
            a = raw[(raw[:,0]==s)&(raw[:,1]==lev)]
            record=a
            a = a[np.argsort(a[:,2])]
            np.testing.assert_array_equal(a[:,2],leaf_keys(lev,base))
            rho, u = a[:,3:].T
            reference=entry[s,j,[0,5,7,8]].copy()
            if base==7 or ordered:
                # Fortran writes each leaf immediately after adding its mass
                # and internal energy. Replay in file order before sorting.
                from math import fsum
                for i,name in enumerate(("mass","thermal")):
                    terms=record[:,3+i]
                    serial=np.cumsum(terms,dtype=np.float64)[-1]/8**lev
                    precise=fsum(terms)/8**lev
                    logged=reference[i]
                    np.testing.assert_allclose(serial,logged,rtol=6.e-15,atol=0.)
                    nu=(len(terms)-1)*2.**-53
                    if abs(serial-precise)>precise*nu/(1.-nu):
                        raise ValueError("Serial sum outside floating point bound")
                    witness.append(dict(step=s,level=lev,field=name,count=len(terms),
                                        logged=logged,ordered=serial,compensated=precise,
                                        relative=abs(serial/precise-1.)))
                    reference[i]=precise
            np.testing.assert_allclose([rho.sum()/8**lev, u.sum()/8**lev, u.min(), u.max()],
                                       reference,rtol=2.e-12,atol=0.)
            pair.append(u/rho**(5./3.))
        parts.append(pair[1]/pair[0])
    # A coarse leaf covers eight finest lattice sites.
    ratio = np.r_[np.repeat(parts[0],8),parts[1]]
    quant = np.quantile(ratio,[0,.01,.5,.99,1])
    m = 2**base
    keys = leaf_keys(base,base)
    region = np.logical_and.reduce([(keys//s)%m//(m//16)==i
                                    for s,i in zip((1,m,m*m),(2,3,6))])
    if region.sum()!=8**(base-4):
        raise ValueError("Bad coverage of the original failed cell")
    return dict(K_ratio_min_p01_median_p99_max=quant.tolist(),
                K_ratio_failed_cell=np.mean(parts[0][region]),
                volume_fraction_K_outside_10pct=np.mean(abs(ratio-1)>.1),
                **({"ordered_sums":witness} if base==7 or ordered else {}))


def write_table(name, rows):
    with Path(name).open("x") as stream:
        out = csv.DictWriter(stream, fieldnames=list(rows[0]),lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def previous(folder, prev, control):
    x = np.fromfile(folder/"run/gas_base.bin", "<f8").reshape(-1,4105)
    y = np.fromfile(prev/"run/gas_base.bin", "<f8").reshape(-1,4105)
    if len(y)>len(x) or (control and len(x)!=len(y)):
        raise ValueError("Reference length")
    x = x[:len(y)]
    for lev in ((4,5) if control else ()):
        p = "run/paired_force_%d.tsv"%lev
        if (folder/p).read_bytes() != (prev/p).read_bytes():
            raise ValueError("Initial force changed")
    if control:
        np.testing.assert_allclose(x,y,rtol=1.e-9,atol=0.)
    np.testing.assert_array_equal(x[:,0:4],y[:,0:4])
    return dict(prefix_records=len(y),identical_prefix=x.tobytes()==y.tobytes(),
                peak_relative_density_difference=np.max(abs(x[:,9:]/y[:,9:]-1)))


def summarize(root, prior, matched):
    if (root/"COMPLETE").read_text().strip()!="SONIC_RUNS_FINISHED_REQUIRES_ANALYSIS":
        raise ValueError("Unfinished cases")
    cases = {}
    fields = {}
    clocks = {}
    rows = []
    phases = []
    controls = dict(baseline="lcdm",flat="lcdm_flat")
    for row in (root/"cases.txt").read_text().splitlines()[1:]:
        name, template, br, n, dt, slope = row.split()
        n = int(n)
        print(name, n, flush=True)
        folder = root/name
        run = folder/"run"
        if len([v for v in (root/"status.txt").read_text().splitlines() if v==name+" DONE"])!=1:
            raise ValueError("Case not approved by launcher")
        if name in cases or (name in controls) != (slope!="9"):
            raise ValueError("Unexpected case")
        stat, entry = ledger((run/"run.log").read_text(),n,slope=="9")
        stat.update(entropy(np.fromfile(run/"entropy.bin","<f8").reshape(-1,5),n,entry))
        if name in controls:
            stat.update(previous(folder,matched/controls[name],True))
        elif br!="lcdm":
            stat.update(previous(folder,prior/name,False))
        else:
            for lev in (4,5):
                path = "run/paired_force_%d.tsv"%lev
                if (folder/path).read_bytes()!=(matched/template/path).read_bytes():
                    raise ValueError("Changed LCDM initial forces")
        growth.TARGETS = (48.75,48.5,48.) if name in controls else (48.75,48.5,48.,47.)
        state, a, values = growth.load(folder,br,n,dt)
        stat.update(state)
        cases[name], clocks[name], fields[name] = stat, a, values
        raw = np.fromfile(run/"gas_base.bin","<f8").reshape(n+1,4105)
        np.testing.assert_allclose(entry[:,:,0].sum(1),raw[:,9:].mean(1),rtol=1.e-12)
        u = entry[:,:,5].sum(1)
        for i in range(n+1):
            phases.append(dict(case=name,step=i,a=a[i],thermal=u[i],
                               total_energy=entry[i,:,4].sum(),min_Tmu=raw[i,6]*raw[i,8],
                               max_Tmu=raw[i,7]*raw[i,8]))
        for z in (49.,*growth.TARGETS):
            if z==49.:
                j = 0
                urat = 1.
            else:
                uq,j,w = growth.at(a,u,1./(1.+z))
                urat = uq/u[0]
            for band,f in values[z].items():
                seed = values[49.][band]
                norm = growth.norm
                rows.append(dict(case=name,z=z,band=band,rms=norm(f),growth=norm(f)/norm(seed),
                       parallel=growth.projection(f,seed),change=norm(f-seed),
                       thermal_ratio=urat,min_Tmu_bracket=np.min((raw[:,6]*raw[:,8])[max(j-1,0):j+1])))
    if set(cases)!={"baseline","flat","lcdm","half","qumond","newtonian","qumond_half","newtonian_half"}:
        raise ValueError("Missing branch")
    for suffix in ("","_half"):
        np.testing.assert_array_equal(clocks["newtonian"+suffix],clocks["qumond"+suffix])
    comparisons=[]
    for z in (48.75,48.5,48.,47.):
        for band in fields["lcdm"][z]:
            f = {k:v[z][band] for k,v in fields.items() if z in v}
            seed = {k:v[49.][band] for k,v in fields.items()}
            for key,x in seed.items():
                np.testing.assert_array_equal(x,seed["lcdm" if key in ("lcdm","half","flat","baseline") else "qumond"])
            signal = f["qumond_half"]-f["newtonian_half"]
            coarse = f["qumond"]-f["newtonian"]
            comparisons.append(dict(z=z, band=band, Q_over_L_gas=norm(f["qumond_half"])/norm(f["half"]),
                Q_minus_N=norm(signal),relative_QN_timestep=norm(signal-coarse)/norm(signal),
                QN_aligned_fraction=(growth.projection(signal,seed["qumond"])*norm(seed["qumond"])/norm(signal))**2,
                relative_L_timestep=norm(f["half"]-f["lcdm"])/norm(f["half"]-seed["half"]),
                relative_L_flat=norm(f["half"]-f["flat"])/norm(f["half"]-seed["half"]) if "flat" in f else None,
                relative_L_minmod=norm(f["lcdm"]-f["baseline"])/norm(f["lcdm"]-seed["lcdm"]) if "baseline" in f else None))
    write_table("growth.csv",rows)
    write_table("history.csv",phases)
    write_table("differences.csv",comparisons)
    with Path("audit.json").open("x") as out:
        json.dump(cases,out,indent=2,allow_nan=False)
        out.write("\n")


if __name__=="__main__":
    summarize(*map(Path,sys.argv[1:]))
