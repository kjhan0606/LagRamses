import hashlib
import json
from pathlib import Path
import subprocess
import re
import tempfile
import unittest

from lcdm_g434_lowz import reader_fields
from lcdm_g434_lowz_pair import COMMON, REVISIONS, compare, cooling_convention
from lcdm_g434_metal_pair import inventory
from test_g434_clock_pair import thermal
from test_g434_metal_pair import log, LIVE


class LowZPair(unittest.TestCase):
    def test_modes(self):
        runner = Path(__file__).with_name("lcdm_g434_l12_density_reader.sbatch").read_text()
        parser = runner[runner.index("clock_mode="):runner.index("check_group434_mass()")]
        command = ('set -eu\nbase=/synthetic\n'+parser+
                   'echo "$clock_variant" "$1" "$4" "${element_args[@]}" "${zero_args[@]}"')
        for mode in ("zeroz","lowz"):
            out = subprocess.check_output(["bash","-c",command,"runner","--clock-integrated-"+mode,
                                         "a"*40,"1746560","100","b"*64,"99"],text=True)
            self.assertEqual(out.split(),[mode,"--enclosing-z99-metal","99","--lowz"]+
                             (["--zero"] if mode=="zeroz" else []))

    def test_zero_mass(self):
        raw = log(True).replace("1e-50 0.0 0.0 ","0.0 0.75 0.25 ")
        result = inventory(raw,True,50,lowz=True,zero=True)
        self.assertTrue(result["lowz_check"]["zero_control"])
        for bad in (raw.replace("0.0 0.75","1e-50 0.75"),raw.replace("0.75 0.25","0.76 0.24")):
            with self.assertRaises(ValueError):
                inventory(bad,True,50,lowz=True,zero=True)
        with self.assertRaises(ValueError):
            inventory(raw,True,50,lowz=True)

    def test_pair(self):
        def checksum(d, names, dest):
            lines = [hashlib.sha256((d/name).read_bytes()).hexdigest()+"  "+name for name in names]
            (d/dest).write_text("\n".join(lines)+"\n")
        with tempfile.TemporaryDirectory() as tmp:
            roots = [Path(tmp)/name for name in ("zero","low")]
            for i,d in enumerate(roots):
                d.mkdir()
                zero = not i
                inputs = COMMON+("control.sha256","clock_mode.txt","lcdm_g434_lowz.py","scalar_layout.json","lowz.sha256")
                for name in inputs:
                    (d/name).write_text(name)
                (d/"build_revisions.txt").write_text("".join(f"{k}={v}\n" for k,v in REVISIONS.items()))
                (d/"clock_mode.txt").write_text("integrated")
                (d/"baseline.nml").write_text("  metal=.false.\n  cooling=.false.\n  haardt_madau=.false.\n")
                (d/"effective.nml").write_text("  metal=.true.\n  cooling=.true.\n  haardt_madau=.true.\n  cooling_method='original'\n"
                                               "  cooling_varmax=4.0d0\n  J21=0.0d0\n  z_reion=8.5d0\n")
                (d/"COMPLETE").write_text("RAMSES_dumps=0\n")
                fields = reader_fields(zero)
                (d/"scalar_layout.json").write_text(json.dumps(dict(zero_control=zero,passive_fractions=fields)))
                paths = []
                for level in range(8,13):
                    (d/f"ic{level}").mkdir()
                    for slot,value in fields.items():
                        paths.append(f"ic{level}/ic_pvar_{slot:05d}")
                        (d/paths[-1]).write_text(str(value))
                checksum(d,paths,"lowz.sha256")
                checksum(d,inputs,"inputs.sha256")
                clock = dict(mode="integrated",duration_ratios=[.75]*16,checked_calls=16,integrated_Myr=1.)
                state = dict(control_path="same",fine_steps=[],initial_dm_by_rank={},cooling_leaves_by_level=LIVE,
                             gas_mass_audit=dict(within_initial_interval=True),thermal={"huge":1e30},
                             inventory=dict(lowz_check=dict(zero_control=zero)))
                files = {"thermal_pair.json":dict(clock_audit=dict(native_clock=clock)),
                         "scalar_inventory.json":state,"density_floor_summary.json":dict(thermal=thermal(1.+i*.25)),
                         "reader_density_check.json":{}}
                for name,data in files.items():
                    (d/name).write_text(json.dumps(data))
                checksum(d,["inputs.sha256",*files],"artifacts.sha256")
            result = compare(*roots)
            self.assertAlmostEqual(result["equilibrium_composition"]["nominal_nH_over_passive_nH"],76/75)
            self.assertEqual(result["low_vs_zero"]["all_levels"]["committed_energy_delta_erg"],-16.)
            with self.assertRaisesRegex(ValueError,"composition"):
                compare(*roots[::-1])
            (d/paths[-1]).write_text("corrupt")
            with self.assertRaisesRegex(ValueError,"Unverified"):
                compare(*roots)

    def test_compiled_density_and_cooling_argument(self):
        repo = Path(__file__).resolve().parents[2]
        def pinned(unit,revision="reader"):
            return subprocess.check_output(["git","show",REVISIONS[revision]+":patch/cuRamses/"+unit+".f90"],
                                           cwd=repo,text=True)
        module = pinned("cooling_module")
        fine = pinned("cooling_fine.kjhan","cooling")
        def statement(source,pattern):
            row, = re.findall("(?im)^ *("+pattern+"[^!\\n]*)",source)
            return row.strip()+"\n"

        declarations = "".join(statement(module,r"real\(kind=8\).*?:: *"+name+" *=")
                               for name in ("X","Y","rhoc","mH","kB"))
        operations = "".join(statement(fine,r) for r in
                             (r"nH\(i\)=MAX",r"Zsolar\(i\)=uold",r"nH\(i\)=nH\(i\)\*scale_nH"))
        operations += "".join(statement(module,r) for r in (r"precoeff=",r"zzz\(i\)=",r"time_max\(i\)="))
        driver = """module amr_commons
implicit none
integer,parameter :: dp=8
logical :: cosmo=.true.
real(dp) :: units_density=1,units_time=1,units_length=1,omega_m=.315d0,h0=68,aexp=.01d0,boxlen_ini=25
end module
module hydro_commons
end module
module cooling_module
""" + declarations + "end module\n" + pinned("units") + """
program probe
use amr_commons
use cooling_module
implicit none
integer :: i=1,ind_leaf(1)=[1],imetal=6
real(dp) :: l,t,d,v,scale_nH,temp,dt=1,precoeff,smallr=1d-12
real(dp) :: uold(1,18),nH(1),Zsolar(1),zzz(1),time_max(1)
call units(l,t,d,v,scale_nH,temp)
do
  uold=0
  uold(1,1)=1
  read(*,*,end=10) uold(1,6:8),uold(1,11)
""" + operations + """
  print *,nH(1)*mH/d,time_max(1)*3*kB*mH/(2*d*dt),zzz(1),Y
enddo
10 continue
end program
"""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/"probe.f90").write_text(driver)
            subprocess.run(["gfortran","-O0","-fcheck=all","probe.f90","-o","probe"],cwd=root,check=True)
            inputs = [reader_fields(True),reader_fields(False),{1:0.,2:.5,3:.5,6:0.}]
            text = "".join(" ".join(str(row[k]) for k in (1,2,3,6))+"\n" for row in inputs)
            lines = subprocess.check_output(["./probe"],cwd=root,text=True,input=text).splitlines()
            for row,line in zip(inputs,lines,strict=True):
                x,xx,zsolar,y = map(float,line.split())
                self.assertAlmostEqual(x,.76,places=7)
                self.assertAlmostEqual(y,.24,places=7)
                self.assertAlmostEqual(xx,x*x,places=14)
                self.assertAlmostEqual(zsolar,row[1]/.02,delta=2.e-14)
            (root/"build_revisions.txt").write_text("reader=other\n")
            with self.assertRaisesRegex(ValueError,"convention"):
                cooling_convention(root)
