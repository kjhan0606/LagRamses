"""Manufactured two-level particle records for the LCDM reader audit."""
from itertools import product
from pathlib import Path
from subprocess import CompletedProcess
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

import numpy as np

from check_grafic_zoom_particles import HEADER,record,verify


class ParentReader(TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.lines = ["GRAFIC_VFACT 1"]
        for lev,label in ((4,"base"),(5,"fine")):
            path = self.root/label
            path.mkdir()
            n = 2**lev
            header = HEADER.pack(n,n,n,25/.6736/n,0,0,0,.02,.315,.685,67.36,.0493017)
            a,om,_,h,ob = HEADER.unpack(header)[7:]
            box = HEADER.unpack(header)[3]*n
            mask = np.zeros((n,)*3,"<f4")
            if lev==4:
                mask[6:10,6:10,6:10] = 1
            fields = {"refmap":mask}
            for axis,value in zip("xyz",(1,-2,3)):
                fields["velc"+axis] = np.full_like(mask,value)
                fields["posc"+axis] = np.full_like(mask,value/8)
            for name,field in fields.items():
                with (path/("ic_"+name)).open("xb") as stream:
                    stream.write(record(header))
                    for plane in field:
                        stream.write(record(plane.tobytes()))
            for xyz in product(range(n),repeat=3):
                if all(.375<=i/n<.625 for i in xyz)!=(lev==5):
                    continue
                pos = (np.array(xyz)+.5)/n+np.float32(np.array([1.,-2.,3.])/8/(box*h/100))
                vel = np.array([1.,-2.,3.])*a/(h*box)
                row = [lev,*xyz,len(self.lines),0,(1-ob/om)/n**3,*pos,*vel]
                self.lines.append("GRAFIC_PART "+" ".join(map(str,row)))

    def check(self,lines):
        with patch("check_grafic_zoom_particles.subprocess.run",return_value=CompletedProcess([],0,"\n".join(lines))):
            verify("fixture",self.root,False,4,paired=True)

    def test_full_and_missing(self):
        self.check(self.lines)
        with self.assertRaises(AssertionError):
            self.check(self.lines[:-1])

    def test_duplicate_and_velocity(self):
        with self.assertRaisesRegex(AssertionError,"duplicate"):
            self.check(self.lines[:2]+self.lines[1:])
        first = self.lines[1].split()
        first[-1] = str(-float(first[-1]))
        with self.assertRaisesRegex(AssertionError,"expected"):
            self.check([self.lines[0]," ".join(first)])

    def test_mask(self):
        with (self.root/"base/ic_refmap").open("r+b") as stream:
            stream.seek(60)
            stream.write(np.float32(1).tobytes())
        with self.assertRaisesRegex(ValueError,"refinement"):
            self.check(self.lines)
