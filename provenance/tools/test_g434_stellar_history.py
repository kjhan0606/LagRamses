import gzip
import re
import unittest

from lcdm_g434_stellar_start import control, inventories
from lcdm_g434_stellar_history import history, thermal_budget, thermal_difference


class Precollapse(unittest.TestCase):
    """Inject zero Z and transport labels into a thermal control for parser tests."""

    @classmethod
    def setUpClass(cls):
        text=gzip.decompress((control/"run.log.gz").read_bytes()).decode()
        text=re.sub(r"File (ic\d+/ic_pvar_00001) not found",r"Reading file \1",text)
        text+="\nRAR_BIRTH_MASK slot=18 min_level=12 cut=0.5\n"
        text=re.sub(r"(RAR_GLOBAL_INVENTORY_V1\s*(?:before|after)_cooling\s+(?:\S+\s+){8})\S+",r"\g<1>0.",text)
        cls.ref=dict(inventory=inventories(text),thermal=thermal_budget(text))
        label="RAR_GLOBAL_INVENTORY_V1"
        extra="".join(label+phase+"_stellar_transport "+" ".join(map(str,cls.ref["inventory"][0]))+"\n"
                      for phase in ("before","after"))
        cls.text=text.replace(label+"before_cooling",extra+label+"before_cooling")

    def test_history(self):
        report=history(self.text,self.ref,1)
        self.assertGreater(report["proper_Myr"],2.)
        self.assertEqual(report["steps"][0]["relative_drift"]["gas"],0.)

    def test_reductions_only(self):
        ref=self.ref["thermal"]["calls"][0]
        key="heating_rhs_code"
        self.assertGreater(thermal_difference([{**ref,key:ref[key]*(1+1e-14)}],[ref]),0)
        for name,value in [(key,ref[key]*(1+1e-9)),("cooling_rhs_code",1e-60),
                           ("leaf_updates",ref["leaf_updates"]+1),("aexp",ref["aexp"]+1e-16)]:
            with self.assertRaises(ValueError):
                thermal_difference([{**ref,name:value}],[ref])

    def test_reject(self):
        for bad in (self.text.replace("before_stellar_transport","after_stellar_transport"),
                    self.text.replace("75559226.","75559225.",1),
                    self.text.replace("RAR_FRW_CLOCK","lost",1),
                    self.text+"\nRAR_STELLAR_BIRTH_V1",self.text.replace("post_sync1: uold=         0","post_sync1: uold=         1")):
            self.assertNotEqual(bad,self.text)
            with self.assertRaises(ValueError):
                history(bad,self.ref,1)
