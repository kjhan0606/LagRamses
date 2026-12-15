import unittest

from lcdm_g434_build_parity import BASE,check,verify


class Parity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not BASE.is_dir():
            raise unittest.SkipTest("Needs the archived Group 434 reference build")
        cls.log = (BASE/"make.log").read_text()

    def test_archive_and_metadata(self):
        result = verify(BASE)
        self.assertEqual(result["compiled_only"],["snrt_agn_source.o","snrt_thermochemistry.o"])
        replay = self.log.replace("12/03/26-01:00:09","12/17/26-22:00:00").replace("-dirty","cf884fa-dirty")
        self.assertNotEqual(self.log,replay)
        self.assertEqual(check(self.log,"make: Entering directory\n"+replay),result)

    def test_reject_command_drift(self):
        for old,new in (("-DNVAR=18","-DNVAR=17"),("-O3","-O2"),
                        ("-DNPRE=8","-DNPRE=4"),("-lfftw3_mpi","-lfftw3"),
                        ("../amr/write_gitinfo.f90","../amr/other.f90"),
                        ("amr_parameters.jaehyun.o amr_commons.kjhan.o",
                         "amr_commons.kjhan.o amr_parameters.jaehyun.o"),
                        ("-DPATCH=","-DOTHER="),("mpiifx ","ifx ")):
            with self.subTest(old=old),self.assertRaises(ValueError):
                check(self.log,self.log.replace(old,new,1))
