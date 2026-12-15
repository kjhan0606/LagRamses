"""Fabricated two-clock transaction replay. No gravity or hydro integration."""
from functools import partial
from pathlib import Path
from struct import pack, unpack
import tempfile
import unittest

import numpy as np

from check_qumond_cosmo_stellar import (audit as audit_run, H0, OMEGA, records, source_energy,
                                        source_momentum, gravity_exchange, grafic_birth_sampling)

# The transaction replay below has eight level-1 cells and an arbitrary birth mass.
audit = partial(audit_run, fixed_grafic=False)


def fixture(root):
    lines = ["RAR_EMPTY_PIC_GRAFIC_V1"]
    def add(*args):
        lines.append(" ".join(map(str,args)))
    om, h = (float(np.float32(x)) for x in (OMEGA,H0))
    hubble = 3.08e24/(1.e5*h)
    scales = float(np.float32(.02))+np.arange(3)*1.e-5
    proper = [-.8]
    times = [-50.]
    for a,b in zip(scales[:-1],scales[1:]):
        mid = (b+a)/2
        interval = (b-a)/(mid*np.sqrt(om/mid**3+1-om))
        proper.append(proper[-1]+interval)
        times.append(times[-1]+interval/mid**2)
    pos = np.array(list(np.ndindex(2,2,2)))*.5+.25
    for i,mass in enumerate((0.,0.,.04,.04,.03)):
        k = (i+1)//2
        a,t = scales[k],times[k]
        leaf = np.column_stack((np.arange(1,9),np.ones(8),pos,np.full(8,.5),np.ones(8),np.zeros((8,6))))
        np.savetxt(root/f"composite_epoch_{i:05d}_leaf.tsv",leaf,
                   header=f"constants {1.5*om*a} 0 0 0 0\nsource_aexp {a}\nepoch {k} {t}")
        part = [[3,1,1,mass,*pos[0],*np.zeros(6)]] if mass else []
        np.savetxt(root/f"particles_epoch_{i:05d}.tsv",part,header="cloud_width 0.5 baryon")
    state = np.zeros(30)
    state[[0,4,18]] = [1.,2.,8.]
    state[[5,6,7,10]] = [1/512,.75,.25-1/512,1/512]
    for k in range(2):
        t,a = times[k+1],scales[k+1]
        dt = t-times[k]
        unit = hubble*a**2
        age = proper[k+1]-proper[k]
        add("RAR_QUMOND_SSP_CLOCK_V1",k,proper[k],proper[k+1],a,unit,age*hubble/(365.25*86400*1.e9))
        add("RAR_QUMOND_EVOLVE_END_V1",k,times[k],t,dt,state[0])
        moved = [[3,1,1,.04,dt,*pos[0],*np.zeros(9),*pos[0],*np.zeros(6)]] if k else []
        np.savetxt(root/f"particle_step_{k:05d}.tsv",moved,header="step")
        def inventory(label):
            add("RAR_GLOBAL_INVENTORY_V1",label,k,a,18,*state)
        rho = np.ones(8)
        if k:
            rho[0] -= .04/.125
        kicks = np.zeros((16,17))
        kicks[:,0] = np.repeat([0,1],8)
        kicks[:,1] = np.tile(np.arange(1,9),2)
        kicks[:,2] = 1
        kicks[:,3:5] = np.tile(rho,2)[:,None]
        kicks[:,5] = .5*dt
        kicks[:,[12,16]] = state[4]
        np.savetxt(root/f"gravity_kicks_{k:05d}.tsv",kicks)
        inventory("before_native_return")
        if k:
            delta = np.zeros(18)
            delta[[0,5,6,8]] = [.01,.002,.008,.002]
            delta[4] = .003
            m = om*1.88e-29*(h/100)**2*(16*3.08e24)**3
            v = 16*h*1.e5/a
            add("RAR_STELLAR_COMMIT_V1",1,1,3,1,age,.125,.01,m/1.98847e33,m*v,m*v*v,*delta)
            for j in range(1,12):
                add("RAR_STELLAR_ELEMENT_V1",1,1,3,1,age,j,6+j,delta[5+j],delta[5+j])
            state[:18] += delta
            state[22] -= .01
        inventory("after_native_return")
        add("RAR_GLOBAL_INVENTORY_V2 before_cooling",k,t,a,1,18,*state)
        for cell in range(1,9):
            add("RAR_COOLING_COMMIT_V2",1,1,cell,k,t,a,dt*unit,.125,-.001,-.001,1.)
        state[4] -= .008
        add("RAR_GLOBAL_INVENTORY_V2 after_cooling",k,t,a,1,18,*state)
        inventory("before_native_birth")
        if k==0:
            add("RAR_STELLAR_BIRTH_V1",0,1,1,1,proper[1],.125,.04,1.,.68,0.,0.,0.,1.)
            add("RAR_BIRTH_COMPOSITION_V1",0,1,1,1,state[5],*state[5:17])
            state[5:17] *= .96
            state[[0,4,21,22]] += [-.04,-.04,1.,.04]
        inventory("after_native_birth")
    add("Run completed")
    return "\n".join(lines)


class StellarAudit(unittest.TestCase):
    def test_grafic_quantum_across_levels(self):
        log = "IC/namelist omega_b consistent: 0.049302\n"*3
        fraction = .0493017/unpack("<f",pack("<f",.0493017))[0]
        quantum = .1*fraction/32**3
        initial = np.zeros((1016,7))
        initial[:,1] = np.repeat([3,4,5],[448,504,64])
        initial[:,5] = 2.**(-initial[:,1])
        initial[:,6] = (1+.12*np.sinc(initial[:,5]))*fraction
        births = np.zeros((2,13))
        births[:,1:3] = [[3,1],[5,1016]]
        births[:,5:8] = [[1/512,2*quantum,1.],[1/32768,quantum,1.]]
        report = grafic_birth_sampling(log,initial,births)
        self.assertEqual(report["accepted_quanta"],3)
        self.assertEqual(report["multiquantum_particles"],1)
        self.assertEqual(report["particles_by_level"],{"3":1,"4":0,"5":1})
        with self.assertRaisesRegex(ValueError,"baryon header"):
            grafic_birth_sampling("",initial,births)
        with self.assertRaisesRegex(ValueError,"one cell"):
            grafic_birth_sampling(log,initial,births[[0,0]])
        for mass in (0.,1.5*quantum,.1/32768):
            births[1,6] = mass
            with self.assertRaisesRegex(ValueError,"integer multiple"):
                grafic_birth_sampling(log,initial,births)
        births[1,6] = 6*quantum
        with self.assertRaisesRegex(ValueError,"mass cap"):
            grafic_birth_sampling(log,initial,births)

    def test_cold_start(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/"run.log").write_text(fixture(root))
            report = audit(root,2,False)
            self.assertEqual(report["births"],1)
            self.assertEqual(report["commits"],1)
            chem = report["birth_chemistry"]
            self.assertAlmostEqual(chem["birth_metal_mass_code"],.04/512)
            self.assertAlmostEqual(chem["donor_element_masses_code"][4],.04/512)
            np.testing.assert_array_equal(chem["between_updates_scalar_change_code"],np.zeros((1,12)))
            self.assertEqual(report["tracked_metal_return_code"],.002)
            self.assertEqual(report["cooling"]["records"],16)
            history = report["return_history"]
            row, = history["cohorts"]
            self.assertEqual(history["youngest_positive_metal_interval_myr"],
                             [0.,1000*report["proper_clock"]["interval_gyr"][1]])
            self.assertAlmostEqual(row["excess_code"][0],.002-.01/512)
            self.assertAlmostEqual(row["excess_code"][3],.002)
            self.assertAlmostEqual(row["excess_code"][5],-.01/512)
            energy = report["source_energy"]
            u,w = [e["erg_per_code_energy"] for e in energy["epochs"]]
            self.assertGreater(u,w)
            np.testing.assert_allclose(energy["total_erg"]["expected"],-.048*u-.005*w,rtol=1.e-14)
            np.testing.assert_allclose(energy["total_erg"]["measured"],-.048*u-.005*w,rtol=1.e-13)
            budget = report["material_balance"]
            self.assertEqual(budget["slots"],list(range(6,18)))
            np.testing.assert_allclose(budget["residual_code"],0.,atol=1.e-15)
            self.assertEqual(budget["returned_code"][:4],[.002,.008,0.,.002])
            self.assertEqual(budget["return_exceeds_budget_tolerance"][:4],[True,True,False,True])

    def test_birth_composition_follows_identity(self):
        from check_qumond_cosmo_stellar import cohort_returns
        cohorts = {j:(0,np.array([z]+[0.]*11)) for j,z in ((7,.01),(8,.03))}
        particles = [None]*7
        particles[3] = np.array([[1,7],[2,8]])
        particles[5] = np.array([[1,8],[2,7]])
        commits = np.zeros((4,29))
        commits[:,0] = [1,1,2,2]
        commits[:,3] = [1,2,1,2]
        commits[:,11] = [1,1,2,1]
        commits[:,16] = [.02,.02,.06,.01]
        first,last = cohort_returns(cohorts,particles,commits,[.01,.0001,.0002])["cohorts"]
        self.assertAlmostEqual(first["excess_code"][0],0.)
        self.assertAlmostEqual(first["absolute_excess_code"][0],.02)
        self.assertAlmostEqual(last["absolute_excess_code"][0],0.)
        np.testing.assert_allclose(last["age_interval_myr"],[.1,.3])
        commits[0,0] = 0
        with self.assertRaisesRegex(ValueError,"Unassigned"):
            cohort_returns(cohorts,particles,commits,[.01,.0001,.0002])

    def test_gas_impulses(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"kicks.tsv"
            ref = np.array([[1,3],[2,4]])
            volume = np.array([.125,.015625])
            densities = np.array([[1.,2.],[2.,1.]])
            forces = np.array([[[2.,0.,0.],[-1.,0.,0.]],[[1.,0.,0.],[0.,3.,0.]]])
            data = np.zeros((4,17))
            data[:,0] = [0,0,1,1]
            data[:,1:3] = np.tile(ref,(2,1))
            data[:,3] = densities.ravel()
            data[:,4] = np.tile(densities[1],2)
            data[:,5] = .5
            data[:,6:9] = forces.reshape(4,3)
            data[:,13:16] = data[:,3,None]*.5*data[:,6:9]
            data[:,16] = np.sum(data[:,13:16]**2,axis=1)/(2*data[:,4])
            data[2:,9:13] = data[:2,13:17]
            data[2:,13:16] += data[2:,9:12]
            data[2:,16] = np.sum(data[2:,13:16]**2,axis=1)/(2*data[2:,4])
            before = np.r_[1.,volume@data[2:,13:17]]
            def run():
                np.savetxt(path,data[::-1])
                return gravity_exchange(path,ref,volume,densities,forces,1.,before)
            first,last = run()
            self.assertEqual(first["impulse_code"],[.109375,0.,0.])
            self.assertEqual(last["impulse_code"],[.125,.0234375,0.])
            for column in (1,3,4,5,6,13,16):
                data[0,column] += .1
                with self.assertRaises(AssertionError):
                    run()
                data[0,column] -= .1
            data[2,[12,16]] += .01
            with self.assertRaisesRegex(AssertionError,"between gravity kicks"):
                run()
            data[2,[12,16]] -= .01
            before[1] += .001
            with self.assertRaisesRegex(AssertionError,"pre-return"):
                run()

    def test_moving_sources(self):
        pre,post = np.zeros((2,13)),np.zeros((3,13))
        pre[:,0],pre[:,3],pre[:,7],pre[:,10] = [2,5],1.,[1.,2.],[2.,-2.]
        post[:,3],post[:,7] = [.75,.5,.25],[2.,1.,4.]
        ret,new = np.zeros((2,29)),np.zeros((1,13))
        ret[:,3],ret[:,7],ret[:,15] = [5,2],[.5,.25],[.25,.625]
        m = OMEGA*1.88e-29*(H0/100)**2*(16*3.08e24)**3
        v = 16*H0*1.e5/.02
        ret[:,8:11] = [m/1.98847e33,m*v,m*v*v]
        new[0,[6,9,12]] = [.25,4.,.5]
        args = (.02,OMEGA,H0,1.,pre,post,ret,new,np.array([.5,-.25]),4.)
        result = source_energy(*args,3.)
        # Complete the old stars' second kick before evaluating birth and return.
        pre[:,10] = [2.,0.]
        post[1,7] = 2.
        before,final = np.zeros(5),np.zeros(5)
        final[1] = .5
        closure = source_momentum(pre,post,1.,before,final)
        self.assertEqual(closure["stellar_change_code"],[-.5,0.,0.])
        final[2] = .001
        with self.assertRaisesRegex(ValueError,"momentum mismatch"):
            source_momentum(pre,post,1.,before,final)
        pre[:,10],post[1,7] = [2.,-2.],1.
        for key,value in dict(return_bulk=.75,return_nonbulk=.125,heating=.5,
                              cooling=-.25,measured=.25,residual=0.).items():
            self.assertAlmostEqual(result["erg"][key]/result["erg_per_code_energy"],value)
        with self.assertRaisesRegex(AssertionError,"source energy mismatch"):
            source_energy(*args,3.001)

    def test_between_step_exchange_hidden_from_local_receipts(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            lines = fixture(root).splitlines()
            # Redistribute H into He after the first birth and preserve that
            # offset throughout step 1, including both cooling inventories.
            for i,line in enumerate(lines):
                fields = line.split()
                if fields[0] not in ("RAR_GLOBAL_INVENTORY_V1","RAR_GLOBAL_INVENTORY_V2") or fields[2]!="1":
                    continue
                j = 11 if fields[0].endswith("V1") else 13
                fields[j] = str(float(fields[j])-.001)
                fields[j+1] = str(float(fields[j+1])+.001)
                lines[i] = " ".join(fields)
            (root/"run.log").write_text("\n".join(lines))
            with self.assertRaisesRegex(AssertionError,"Between-step scalar transport"):
                audit(root,2,False)

    def test_corrupted_receipts(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            original = fixture(root)
            for tag, index, value in (("RAR_STELLAR_ELEMENT_V1",8,"0"),
                                      ("RAR_STELLAR_COMMIT_V1",16,"0"),
                                      ("RAR_STELLAR_COMMIT_V1",10,"1"),
                                      ("RAR_STELLAR_BIRTH_V1",5,"-50."),
                                      ("RAR_BIRTH_COMPOSITION_V1",4,"2"),
                                      ("RAR_BIRTH_COMPOSITION_V1",5,"0"),
                                      ("RAR_BIRTH_COMPOSITION_V1",7,"0.74"),
                                      ("RAR_BIRTH_COMPOSITION_V1",11,"0.1"),
                                      ("RAR_STELLAR_COMMIT_V1",5,"0.01"),
                                      ("RAR_GLOBAL_INVENTORY_V1",24,"1")):
                lines = original.splitlines()
                i = next(i for i,s in enumerate(lines) if s.startswith(tag))
                fields = lines[i].split()
                fields[index] = value
                lines[i] = " ".join(fields)
                (root/"run.log").write_text("\n".join(lines))
                with self.subTest(tag=tag),self.assertRaises((ValueError,AssertionError)):
                    audit(root,2,False)

    def test_wrong_receiver_same_total(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            original = fixture(root)
            log = original.replace("RAR_STELLAR_COMMIT_V1 1 1 3 1 ", "RAR_STELLAR_COMMIT_V1 1 1 3 2 ")
            log = log.replace("RAR_STELLAR_ELEMENT_V1 1 1 3 1 ", "RAR_STELLAR_ELEMENT_V1 1 1 3 2 ")
            (root/"run.log").write_text(log)
            with self.assertRaisesRegex(ValueError,"does not contain"):
                audit(root,2,False)
            (root/"run.log").write_text(original)
            path = root/"composite_epoch_00004_leaf.tsv"
            headers = path.read_text().splitlines()[:3]
            state = np.loadtxt(path)
            state[:2,6] += [-.01,.01]
            np.savetxt(path,state,header="\n".join(headers),comments="")
            with self.assertRaisesRegex(AssertionError,"Cellwise"):
                audit(root,2,False)

    def test_wrapped_log(self):
        r = records("X 1 2\n3.0-102 4D0","X",4)
        np.testing.assert_array_equal(r,[[1,2,3.e-102,4]])

    def test_birth_composition_coverage_and_debit(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            log = fixture(root)
            birth = next(s for s in log.splitlines() if s.startswith("RAR_BIRTH_COMPOSITION_V1"))
            for replacement in ("",birth+"\n"+birth):
                (root/"run.log").write_text(log.replace(birth,replacement))
                with self.assertRaisesRegex(ValueError,"birth composition"):
                    audit(root,2,False)
            # Spurious redistribution between H and He at the final step
            # preserves total mass and total metals even though no new star forms.
            lines = log.splitlines()
            row = lines[-2].split()
            self.assertEqual(row[1],"after_native_birth")
            row[11],row[12] = str(float(row[11])-.001),str(float(row[12])+.001)
            lines[-2] = " ".join(row)
            (root/"run.log").write_text("\n".join(lines))
            with self.assertRaisesRegex(AssertionError,"Birth scalar debit"):
                audit(root,2,False)
