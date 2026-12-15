"""Audit cold-start z=49 stellar transactions without full snapshots."""
import argparse
from scipy.integrate import quad
import json
import math
from pathlib import Path
import re
import sys

import numpy as np
from check_qumond_cosmo_step import H0, OMEGA, BOX_MPC, proper_clock, cooling_receipts, read_epoch, records

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"provenance/tools"))
from rar_native_particles import epoch


def exchanges(commits, elements, *, receiver_ulp=None):
    """Join by step, rank, level, particle slot, receiver and proper age."""
    expected = {tuple(r[:6]): r for r in commits}
    if not expected or len(expected)!=len(commits):
        raise ValueError("Missing or duplicate stellar commit")
    seen = set()
    for event in elements:
        key = tuple(event[:6])
        element, field, request, deposited = event[6:]
        if key not in expected or (key,element) in seen:
            raise ValueError("Unknown or duplicate stellar element event")
        if not 1<=element<=11 or int(element)!=element or field!=6+element:
            raise ValueError("Unexpected element layout for non-virial Euler fixture")
        seen.add((key,element))
        tol = 1.e-8*request
        if receiver_ulp is not None:
            # Positive additions cannot have coarser spacing than the final
            # extensive receiver field. Never accept a lost positive receipt.
            tol += .5*receiver_ulp[key[:3]+(key[4],)][int(field)-1]
        if request<0 or deposited<0 or (request>0 and deposited==0) or abs(request-deposited)>tol:
            raise ValueError("Unresolved or inconsistent stellar element return")
        np.testing.assert_allclose(deposited,expected[key][10+int(field)],atol=0.,rtol=1.e-12)
    if len(seen)!=11*len(commits):
        raise ValueError("Missing stellar element records")
    # Column 0 is the step assigned from the completed gravity interval.
    debit, gas, metals = commits[:,7], commits[:,11], commits[:,16]
    if np.any(debit<0) or np.any(gas<0) or np.any(metals<0):
        raise ValueError("Negative mass transfer")
    if receiver_ulp is None:
        np.testing.assert_allclose(gas,debit,atol=1.e-18,rtol=1.e-8)
    else:
        bounds = np.array([receiver_ulp[tuple(c[:3])+(c[4],)][0] for c in commits])
        if np.any((debit>0)&(gas==0)) or np.any(abs(gas-debit)>1.e-8*debit+.5*bounds):
            raise ValueError("Stellar debit outside receiver precision")
    traced = commits[:,19:28].sum(axis=1)  # C through Fe, excluding H and He
    if not np.any((debit>0)&(metals>0)&(traced>0)):
        raise ValueError("No positive stellar mass and metal return")
    if np.any(traced>metals*(1+1.e-8)) or np.any(metals>gas*(1+1.e-8)):
        raise ValueError("Element, total metal and gas returns inconsistent")
    return dict(commits=len(commits),stellar_debit_code=float(debit.sum()),
                total_metal_return_code=float(metals.sum()),tracked_metal_return_code=float(traced.sum()))


def check_motion(path, old, pre, post, dt, births, commits, born_at, now):
    """The old cohort completes KDK before the same-time birth/return update."""
    if any(len(set(p[:,0]))!=len(p) for p in (old,pre,post)):
        raise ValueError("Duplicate particle slot")
    if not np.array_equal(old[:,:4],pre[:,:4]):
        raise ValueError("Roster changed during stellar drift")
    data = path.read_text().splitlines()
    moved = np.loadtxt(path,ndmin=2) if any(s.strip() and not s.startswith("#") for s in data) else np.empty((0,26))
    if moved.shape!=(len(old),26) or not np.isfinite(moved).all():
        raise ValueError("Missing or invalid particle step")
    moved = moved[moved[:,1].argsort()]
    np.testing.assert_array_equal(moved[:,:4],old[:,:4])
    np.testing.assert_array_equal(moved[:,4],dt)
    vh = old[:,7:10]+.5*dt*old[:,10:13]
    end = np.mod(old[:,4:7]+dt*vh,1.)
    v1 = vh+.5*dt*pre[:,10:13]
    np.testing.assert_allclose(moved[:,5:],np.column_stack((old[:,4:13],vh,end,pre[:,10:13],v1)),
                               atol=1.e-13,rtol=0.)
    np.testing.assert_allclose(pre[:,4:10],np.column_stack((end,vh)),atol=1.e-13,rtol=0.)
    after = {p[1]:p for p in post}
    receipts = {r[3]:r for r in commits}
    if len(receipts)!=len(commits) or set(receipts)!=set(old[:,0]):
        raise ValueError("Expected one SSP update per surviving star in this fixture")
    if set(after)!=set(old[:,1])|set(births[:,3]) or set(old[:,1])&set(births[:,3]):
        raise ValueError("Invalid stellar identities")
    for p,x,v in zip(old,end,v1,strict=True):
        r, survivor = receipts[p[0]],after[p[1]]
        age = now-born_at[p[1]]
        if age<=0 or abs(r[5]-age)>2.e-15:
            raise ValueError("Return age disagrees with proper clock")
        np.testing.assert_allclose(survivor[4:10],np.r_[x,v],atol=1.e-13,rtol=0.)
        np.testing.assert_allclose(p[3]-survivor[3],r[7],atol=0.,rtol=1.e-10)
        np.testing.assert_allclose(r[12:15],r[7]*v,atol=1.e-17,rtol=1.e-8)
    for b in births:
        if b[4]!=now or b[6]<=0 or b[3] in born_at:
            raise ValueError("Invalid birth time, mass or identity")
        born_at[b[3]] = now
        np.testing.assert_array_equal(after[b[3]][[3,7,8,9]],b[[6,9,10,11]])


def gravity_exchange(path, ref, volume, densities, forces, dt, before):
    """Independently join gas-only impulses to the pre-return inventory."""
    data = np.loadtxt(path,ndmin=2)
    if data.shape!=(2*len(ref),17) or not np.isfinite(data).all():
        raise ValueError("Invalid gas kick ledger")
    phases = []
    for phase in (0,1):
        rows = data[data[:,0]==phase]
        rows = rows[rows[:,1].argsort()]
        np.testing.assert_array_equal(rows[:,1:3],ref[:,:2])
        np.testing.assert_allclose(rows[:,3],densities[phase],rtol=1.e-11,atol=2.e-14)
        np.testing.assert_allclose(rows[:,4],densities[1],rtol=1.e-11,atol=2.e-14)
        np.testing.assert_array_equal(rows[:,5],.5*dt)
        np.testing.assert_array_equal(rows[:,6:9],forces[phase])
        impulse = rows[:,3,None]*rows[:,6:9]*(.5*dt)
        initial,final = rows[:,9:12],rows[:,13:16]
        np.testing.assert_allclose(final,initial+impulse,rtol=1.e-13,atol=2.e-14)
        work = np.sum((final-initial)*(final+initial),axis=1)/(2*rows[:,4])
        np.testing.assert_allclose(rows[:,16],rows[:,12]+work,rtol=1.e-13,atol=2.e-14)
        if phase==0:
            first_end = rows[:,13:17]
        else:
            # In stellar PIC mode cooling follows the last gravity kick.
            np.testing.assert_allclose(rows[:,9:13],first_end,atol=2.e-14,rtol=1.e-13,
                                       err_msg="Gas state changed between gravity kicks")
        phases.append(dict(impulse_code=(volume@impulse).tolist(),work_code=float(volume@work)))
    np.testing.assert_allclose(volume@rows[:,13:17],before[1:5],rtol=1.e-11,atol=2.e-13,
                               err_msg="Last gas kick disagrees with pre-return inventory")
    return phases


def source_momentum(pre, post, dt, before, final):
    """Gas plus stars at one epoch, from the last gravity kick through birth."""
    v = pre[:,7:10]+.5*dt*pre[:,10:13]
    old = pre[:,3,None]*v
    new = post[:,3,None]*post[:,7:10]
    gas = final[1:4]-before[1:4]
    stellar = np.array([math.fsum(x) for x in np.vstack((new,-old)).T])
    residual = gas+stellar
    # Global gas inventories are accumulated over the entire leaf hierarchy.
    scale = abs(before[1:4])+abs(final[1:4])+abs(old).sum(axis=0)+abs(new).sum(axis=0)
    tolerance = 4.e-13+1.e-11*scale
    if not np.all(abs(residual)<=tolerance):
        raise ValueError("Gas and stellar source momentum mismatch")
    return dict(gas_change_code=gas.tolist(),stellar_change_code=stellar.tolist(),
                residual_code=residual.tolist(),tolerance_code=tolerance.tolist())


def source_energy(a, om, h, dt, pre, post, ret, new, thermal, gas0, gas1):
    """Fixed-epoch gas total plus stellar kinetic change across sources only.

    Thermal entries are extensive signed increments per cell. The return
    remainder includes all channels beyond comoving stellar bulk transfer.
    Neither binding energy nor gravitational work is in this interval.
    """
    length = a*BOX_MPC*3.08e24
    mass = om*1.88e-29*(h/100)**2/a**3 * length**3
    velocity = length/(a**2*3.08e24/(h*1.e5))
    unit = mass*velocity**2
    units = np.array([mass/1.98847e33, mass*velocity, unit])
    np.testing.assert_allclose(ret[:,8:11], np.broadcast_to(units,(len(ret),3)),
                               rtol=1.e-10, atol=0., err_msg="Stellar conversion at source epoch")
    # The pre-source particle file precedes the last gravity half-kick.
    v = pre[:,7:10] + .5*dt*pre[:,10:13]
    specific = .5*np.sum(v*v, axis=1)
    by_slot = dict(zip(pre[:,0], specific, strict=True))
    bulk = math.fsum(r[7]*by_slot[r[3]] for r in ret)
    returned = math.fsum(ret[:,15])
    remainder = returned-bulk
    heating = math.fsum(thermal[thermal>0])
    cooling = math.fsum(thermal[thermal<0])
    removed = new[:,6] @ new[:,12]
    initial = pre[:,3] @ specific
    final = .5*post[:,3] @ np.sum(post[:,7:10]**2, axis=1)
    measured = math.fsum([gas1,-gas0,final,-initial])
    expected = math.fsum([remainder,heating,cooling,-removed])
    scale = max(abs(gas0),abs(gas1),initial,final)
    tol = 256*math.ulp(scale)+1.e-10*math.fsum(map(abs,[returned,bulk,heating,cooling,removed]))
    np.testing.assert_allclose(measured,expected,rtol=0.,atol=tol,
                               err_msg="Gas and stellar source energy mismatch")
    terms = dict(return_total=returned,return_bulk=bulk,return_nonbulk=remainder,
                 heating=heating,cooling=cooling,birth_internal_removed=removed,
                 measured=measured,expected=expected,residual=measured-expected,tolerance=tol)
    return dict(aexp=a,erg_per_code_energy=unit,erg={k:x*unit for k,x in terms.items()})


def check_initial_chemistry(inventory,primordial=False):
    from prepare_qumond_cosmo_stellar import ABUNDANCE, PRIMORDIAL
    mixture=PRIMORDIAL if primordial else ABUNDANCE
    fractions = np.array([mixture.get(slot,0.) for slot in range(1,13)])
    np.testing.assert_allclose(inventory[5:17]/inventory[0],fractions,rtol=1.e-10,atol=1.e-16,
                               err_msg="GRAFIC passive composition before first stellar return")


def material_balance(inventories, commits, chemistry):
    """Fixed periodic gas with no sinks. Z overlaps the tracked heavy elements."""
    initial = inventories["before_native_return"][0,5:17]
    final = inventories["after_native_birth"][-1,5:17]
    drift = np.asarray(chemistry["between_updates_scalar_change_code"])
    birth = np.r_[chemistry["birth_metal_mass_code"], chemistry["donor_element_masses_code"]]
    returned = commits[:,16:28].sum(axis=0)
    # The step-local SSP and birth tests compare two separate global sums.
    # Carry their absolute tolerance across the three operator joins per step
    # and the intervening source-free intervals. Never cancel steps or species
    # in the transport test.
    nstep = len(inventories["before_native_return"])
    if drift.shape != (nstep-1,12) or not np.isfinite(drift).all():
        raise ValueError("Incomplete scalar transport inventory")
    np.testing.assert_allclose(drift, 0., atol=2.e-13, rtol=0.,
                               err_msg="Between-step scalar transport changed global gas inventory")
    error = final-initial-returned+birth
    limit = (4*nstep-1)*2.e-13 + 1.e-8*abs(returned) + 1.e-9*abs(birth)
    if not np.all(np.isfinite(error) & (abs(error)<=limit)):
        raise ValueError("Cumulative gas material budget failed")
    return dict(slots=list(range(6,18)), initial_code=initial.tolist(), final_code=final.tolist(),
                returned_code=returned.tolist(), birth_debit_code=birth.tolist(),
                residual_code=error.tolist(), tolerance_code=limit.tolist(),
                max_abs_transport_change_code=np.max(abs(drift),axis=0).tolist(),
                return_exceeds_budget_tolerance=(abs(returned)>limit).tolist())


def birth_chemistry(log, births, inventories):
    """Compare stellar birth Z and primitive donor fractions with gas scalar debits."""
    rows = records(log,"RAR_BIRTH_COMPOSITION_V1",17)
    lookup = {tuple(row[:4]):row[4:] for row in rows}
    keys = [tuple(b[:4]) for b in births]
    if len(lookup)!=len(rows) or len(set(keys))!=len(keys) or set(keys)!=set(lookup):
        raise ValueError("Missing, duplicate or unmatched birth composition")
    values = np.stack([lookup[key] for key in keys])
    zp, donor = values[:,0],values[:,1:]
    if (np.any(donor < -1.e-14) or np.any(donor>1.+1.e-12)
            or np.any(donor[:,3:].sum(axis=1)>donor[:,0]+1.e-10)):
        raise ValueError("Invalid donor composition or tracked metals exceed total Z")
    np.testing.assert_allclose(zp,donor[:,0],rtol=1.e-12,atol=1.e-16,
                               err_msg="Stellar birth Z differs from donor")
    before = inventories["before_native_birth"][:,5:17]
    after = inventories["after_native_birth"][:,5:17]
    debit = np.zeros_like(before)
    np.add.at(debit,births[:,0].astype(int),births[:,6,None]*donor)
    np.testing.assert_allclose(before-after,debit,rtol=1.e-9,atol=2.e-13,
                               err_msg="Birth scalar debit differs from donor inventory")
    # Transport spans the end of one source update to the next pre-return inventory.
    # Measure any mismatch independently of birth and feedback transactions.
    pre = inventories["before_native_return"][:,5:17]
    drift = pre[1:]-after[:-1]
    cohorts = {b[3]:(int(b[0]),fractions) for b,fractions in zip(births,donor,strict=True)}
    if len(cohorts)!=len(births):
        raise ValueError("Duplicate stellar birth identity")
    return cohorts, dict(birth_mass_code=float(births[:,6].sum()),
                birth_metal_mass_code=float(debit[:,0].sum()),
                donor_element_masses_code=debit[:,1:].sum(axis=0).tolist(),
                max_abs_birth_debit_error_code=float(np.max(abs(before-after-debit))),
                between_updates_scalar_change_code=drift.tolist())


def cohort_returns(cohorts, particles, commits, interval_gyr):
    """Compare accepted ejecta with a passive return at each star's birth composition."""
    groups = {}
    for k in range(1,len(interval_gyr)):
        pre = particles[2*k+1]
        identity = dict(zip(pre[:,0],pre[:,1],strict=True))
        for event in commits[commits[:,0]==k]:
            born, fractions = cohorts[identity[event[3]]]
            if not 0<=born<k:
                raise ValueError("Return before a positive stellar age")
            groups.setdefault((born,k),[]).append((event,fractions))
    rows = []
    for (born,k), block in sorted(groups.items()):
        events, fractions = map(np.asarray,zip(*block))
        # The SSP consumes the proper interval after birth, not the dynamical step.
        left = math.fsum(interval_gyr[born+1:k])*1000
        right = left+1000*interval_gyr[k]
        gross = events[:,16:28]
        passive = events[:,11,None]*fractions
        difference = gross-passive
        rows.append(dict(birth_step=born,return_step=k,age_interval_myr=[left,right],
                         stars=len(block),gas_code=math.fsum(events[:,11]),
                         gross_code=gross.sum(axis=0).tolist(),passive_code=passive.sum(axis=0).tolist(),
                         excess_code=difference.sum(axis=0).tolist(),
                         absolute_excess_code=np.abs(difference).sum(axis=0).tolist()))
    if sum(row["stars"] for row in rows)!=len(commits):
        raise ValueError("Unassigned return events")
    positive = [row for row in rows if row["gross_code"][0]>0]
    return dict(slots=list(range(6,18)),cohorts=rows,
                youngest_positive_metal_interval_myr=min(
                    (row["age_interval_myr"] for row in positive),key=lambda interval: interval[1],default=None))


def grafic_birth_sampling(log, initial, births):
    """Check the three-level cold start and the sampler's aggregated birth masses."""
    if log.count("IC/namelist omega_b consistent") != 3:
        raise ValueError("Expected a checked baryon header on each initial level")
    levels, counts = np.unique(initial[:,1], return_counts=True)
    np.testing.assert_array_equal(levels, [3,4,5])
    np.testing.assert_array_equal(counts, [448,504,64])
    np.testing.assert_array_equal(initial[:,5], 2.**(-initial[:,1]))
    # init_cosmo keeps omega_b from the double precision namelist but reads
    # omega_m as binary32. The last populated IC level sets mass_sph for ALL donors.
    fraction = OMEGA/float(np.float32(OMEGA))
    delta = (.12*np.cos(2*np.pi*initial[:,2])+.04*np.sin(2*np.pi*initial[:,3]))*np.sinc(initial[:,5])
    np.testing.assert_allclose(initial[:,6],(1+delta)*fraction,rtol=1.e-8,atol=0.)
    quantum = .1*fraction*2.**(-3*levels[-1])
    if len(set(map(tuple,births[:,[0,2]]))) != len(births):
        raise ValueError("Multiple stellar particles from one cell in one step")
    units = births[:,6]/quantum
    rounded = np.rint(units)
    if np.any(rounded<1) or not np.allclose(units,rounded,rtol=1.e-12,atol=0.):
        raise ValueError("Stellar birth mass is not a positive integer multiple of the GRAFIC quantum")
    if np.any(rounded > np.floor(.5*births[:,7]*births[:,5]/quantum)):
        raise ValueError("Stellar birth exceeds the donor mass cap")
    return dict(quantum_code=float(quantum), accepted_quanta=int(rounded.sum()),
                multiquantum_particles=int(np.count_nonzero(rounded>1)),
                particles_by_level={str(int(lev)):int(np.count_nonzero(births[:,1]==lev)) for lev in levels})


def audit(path, steps, mond, *, fixed_grafic=True, zero=False, primordial=False, integrated=False):
    log = (path/"run.log").read_text()
    if steps<2 or "Run completed" not in log or log.count("RAR_EMPTY_PIC_GRAFIC_V1")!=1:
        raise ValueError("Expected completed cold-start integration")
    if re.search(r"failed to converge|NaN/Inf detected|FATAL:|ERROR:",log,re.I):
        raise ValueError("Runtime failure")
    if list(path.glob("output_*")) or list(path.glob("backup_*")):
        raise ValueError("Unexpected snapshot or backup")
    ends = records(log,"RAR_QUMOND_EVOLVE_END_V1",5)
    np.testing.assert_array_equal(ends[:,0],np.arange(steps))
    dt = ends[:,3]
    times = np.r_[ends[0,1],ends[:,2]]
    if np.any(dt<=0):
        raise ValueError("Nonpositive dynamical timestep")
    np.testing.assert_array_equal(ends[:,1],times[:-1])
    np.testing.assert_allclose(times[:-1]+dt,times[1:],atol=2.e-13,rtol=0.)
    scales, particles, gas, forces = [], [], [], []
    om, ol, h = [float(np.float32(v)) for v in (OMEGA,1-OMEGA,H0)]
    for i in range(2*steps+1):
        idx = (i+1)//2
        a,t,constants,state = read_epoch(path/f"composite_epoch_{i:05d}_leaf.tsv")
        if i==0:
            ref = state
            volume = ref[:,5]**3
            np.testing.assert_allclose(volume.sum(),1.,atol=1.e-13,rtol=0.)
            np.testing.assert_allclose(a,float(np.float32(.02)),rtol=1.e-12)
        np.testing.assert_array_equal(state[:,:6],ref[:,:6])
        np.testing.assert_allclose(t,times[idx],atol=2.e-13,rtol=0.)
        if i==0 or i%2:
            scales.append(a)
        elif a!=scales[-1]:
            raise ValueError("Scale factor changed during source replacement")
        a0 = 1.2e-8*3.08e24*a**3/(1.e12*h*(BOX_MPC*h/100)) if mond else 0.
        np.testing.assert_allclose(constants,[1.5*om*a,a0,0.,0. if zero else a0/2,0.],rtol=2.e-12,atol=0.)
        if mond:
            if not np.any(state[:,9]):
                raise ValueError("Missing phantom density")
        elif np.any(state[:,9]) or np.any(state[:,7]!=state[:,8]):
            raise ValueError("Unexpected MOND field")
        part,deposited,_ = epoch(path/f"particles_epoch_{i:05d}.tsv",state,role="baryon")
        particles.append(part)
        forces.append(state[:,10:13].copy())
        gas.append(state[:,6]-deposited)
        if np.any(gas[-1]<=0):
            raise ValueError("Invalid reconstructed gas density")
        np.testing.assert_allclose(state[:,6]@volume,ref[:,6]@volume,rtol=1.e-11,atol=0.)
    if len(particles[0]) or np.any(np.diff(scales)<=0):
        raise ValueError("Initial stellar contamination or stalled expansion")
    # Verify both clocks against the same expansion history independently.
    predicted = [quad(lambda x: 1/(x**3*np.sqrt(om/x**3+(1-om-ol)/x**2+ol)),a,b)[0]
                 for a,b in zip(scales[:-1],scales[1:],strict=True)]
    np.testing.assert_allclose(dt,predicted,rtol=.02,atol=0.)
    clock = proper_clock(log,scales,om,ol,h)
    proper = records(log,"RAR_QUMOND_SSP_CLOCK_V1",6)[:,2]
    seconds = None
    if integrated:
        from qumond_thermal_clock import durations
        seconds, timing = durations(log,ref[:,1],times[1:],dt,scales,h,clock["frw_interval_gyr"])
    cooling = cooling_receipts(log,ref,steps,dt,times[1:],scales[1:],h,integrated_seconds=seconds)
    if integrated:
        cooling["statistics"]["clock"] = timing
    births = records(log,"RAR_STELLAR_BIRTH_V1",13)
    commits = records(log,"RAR_STELLAR_COMMIT_V1",28,True)
    elements = records(log,"RAR_STELLAR_ELEMENT_V1",9,True)
    for table in (births,commits,elements):
        if not len(table) or not np.isin(table[:,0],np.arange(steps)).all():
            raise ValueError("Missing or out-of-step stellar events")
    totals = exchanges(commits,elements)
    if fixed_grafic:
        totals["birth_sampling"] = grafic_birth_sampling(log,ref,births)
    inventories = {}
    labels = ("before_native_return","after_native_return","before_native_birth","after_native_birth")
    joined = re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*", "RAR_GLOBAL_INVENTORY_V1",log)
    for label in labels:
        batch = records(joined,"RAR_GLOBAL_INVENTORY_V1"+label,33)
        np.testing.assert_array_equal(batch[:,0],np.arange(steps))
        np.testing.assert_allclose(batch[:,1],scales[1:],rtol=1.e-13,atol=0.)
        if np.any(batch[:,2]!=18) or np.any(batch[:,21]!=len(ref)) or np.any(batch[:,[22,23,*range(26,33)]]):
            raise ValueError("Unexpected hydro layout, nonstellar particles or invalid lists")
        inventories[label] = batch[:,3:]
    check_initial_chemistry(inventories['before_native_return'][0],primordial)
    cohorts, chemistry = birth_chemistry(log,births,inventories)
    if primordial:
        pop = records(log,"RAR_POPIII_V1",12,True)
        lookup = {tuple(r[:6]):r for r in pop}
        if len(lookup)!=len(pop):
            raise ValueError("Duplicate primordial record")
        positive = []
        for k in range(1,steps):
            pre = particles[2*k+1]
            identity = dict(zip(pre[:,0],pre[:,1],strict=True))
            for c in commits[commits[:,0]==k]:
                z = cohorts[identity[c[3]]][1][0]
                r = lookup.pop(tuple(c[:6]),None)
                if (z==0)!=(r is not None) or (z!=0 and not 1.e-11<=z<=.03):
                    raise ValueError("Invalid SSP routing at birth Z="+str(z))
                if r is None:
                    continue
                if r[9]==0:
                    np.testing.assert_array_equal(c[11:16],np.zeros(5))
                    if r[10]!=0:
                        raise ValueError("Energy before mass return")
                    continue
                if min(c[11],r[9],r[10])<=0 or r[7]<.0027:
                    raise ValueError("Invalid or premature primordial feedback")
                thermal = c[15]-np.dot(c[12:15],c[12:15])/(2*c[11])
                np.testing.assert_allclose([c[11]*c[8],thermal*c[10]],r[9:11],rtol=1.e-7,atol=0.)
                positive.append(r[7])
        if lookup or not positive:
            raise ValueError("Unmatched primordial receipt or missing first return")
        zs = np.array([v[1][0] for v in cohorts.values()])
        totals["primordial"] = dict(records=len(pop),positive=len(positive),
            first_end_myr=1000*min(positive),zero_births=int(sum(zs==0)),
            unresolved_births=int(sum((zs>0)&(zs<1.e-11))))
    energies, impulses = [], []
    born_at = {}
    cells = {int(row[0]):j for j,row in enumerate(ref)}
    for k in range(steps):
        old,pre,post = particles[2*k:2*k+3]
        new = births[births[:,0]==k]
        ret = commits[commits[:,0]==k]
        check_motion(path/f"particle_step_{k:05d}.tsv",old,pre,post,dt[k],new,ret,born_at,proper[k])
        before,after,donors,final = (inventories[label][k] for label in labels)
        phases = gravity_exchange(path/f"gravity_kicks_{k:05d}.tsv",ref,volume,
                                  gas[2*k:2*k+2],forces[2*k:2*k+2],dt[k],before)
        impulses.append(dict(step=k,gravity=phases,sources=source_momentum(pre,post,dt[k],before,final)))
        for inv,part in ((before,pre),(final,post)):
            np.testing.assert_allclose(inv[21:23],[len(part),part[:,3].sum()],atol=1.e-15,rtol=1.e-12)
        for inv,g in ((before,gas[2*k+1]),(final,gas[2*k+2])):
            np.testing.assert_allclose(inv[0],g@volume,atol=1.e-12,rtol=0.)
        np.testing.assert_allclose(after[:18]-before[:18],ret[:,11:].sum(axis=0),atol=2.e-13,rtol=1.e-8)
        np.testing.assert_allclose(before[22]-after[22],ret[:,7].sum(),atol=2.e-15,rtol=1.e-8)
        np.testing.assert_allclose(donors[:18],after[:18]+np.eye(18)[4]*(cooling["accepted"][k]@volume),
                                   atol=2.e-13,rtol=1.e-10)
        np.testing.assert_allclose([donors[0]-final[0],final[22]-donors[22]],new[:,6].sum(),atol=2.e-13,rtol=1.e-10)
        expected = gas[2*k+1].copy()
        location = {p[0]:p[4:7] for p in pre}
        for receipt in ret:
            j = cells[int(receipt[4])]
            if receipt[1]!=1 or receipt[2]!=ref[j,1] or receipt[6]!=volume[j]:
                raise ValueError("Invalid stellar receiver cell")
            offset = location[receipt[3]] - ref[j,2:5]
            offset -= np.rint(offset)
            if np.any(offset < -.5*ref[j,5]) or np.any(offset >= .5*ref[j,5]):
                raise ValueError("Stellar receiver does not contain the star")
            expected[j] += receipt[11]/volume[j]
        for b in new:
            j = cells[int(b[2])]
            if b[1]!=ref[j,1] or b[5]!=volume[j] or b[8]<.5*b[7]-1.e-14:
                raise ValueError("Invalid stellar donor or depletion cap")
            np.testing.assert_allclose(b[7],expected[j],rtol=1.e-11,atol=1.e-14)
            expected[j] = b[8]
            np.testing.assert_allclose((b[7]-b[8])*b[5],b[6],rtol=1.e-10,atol=1.e-18)
            np.testing.assert_array_equal(post[post[:,1]==b[3],4:7].ravel(),ref[j,2:5])
        np.testing.assert_allclose(gas[2*k+2],expected,rtol=1.e-11,atol=1.e-14,
                                   err_msg="Cellwise return and birth ledger disagrees with republished gas")
        momentum = (new[:,6,None]*new[:,9:12]).sum(axis=0)
        energy = new[:,6]@(new[:,12]+.5*np.sum(new[:,9:12]**2,axis=1))
        np.testing.assert_allclose(donors[1:5]-final[1:5],np.r_[momentum,energy],atol=2.e-13,rtol=1.e-10)
        energies.append(source_energy(scales[k+1],om,h,dt[k],pre,post,ret,new,
                                      cooling["accepted"][k]*volume,before[4],final[4]))
    totals_erg = {key:math.fsum(e["erg"][key] for e in energies) for key in energies[0]["erg"]}
    return dict(momentum=impulses,source_energy=dict(epochs=energies,total_erg=totals_erg),
                steps=steps,births=len(births),birth_chemistry=chemistry,proper_clock=clock,supercomoving_dt=dt.tolist(),
                material_balance=material_balance(inventories,commits,chemistry),
                return_history=cohort_returns(cohorts,particles,commits,clock["interval_gyr"]),
                model="qumond_zero" if zero else "qumond" if mond else "newtonian_baryons",cooling=cooling["statistics"],**totals)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case",type=Path)
    parser.add_argument("--steps",type=int,required=True)
    parser.add_argument("--model",choices=("qumond","newtonian","qumond_zero"),required=True)
    parser.add_argument("--primordial",action="store_true")
    parser.add_argument("--integrated",action="store_true")
    args = parser.parse_args()
    print(json.dumps(audit(args.case,args.steps,args.model!="newtonian",zero=args.model=="qumond_zero",primordial=args.primordial,integrated=args.integrated),indent=2,allow_nan=False))
