from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import numpy as np
from check_paired_gas import check
from check_grafic_zoom_reader import HEADER,record,FIELDS


class GasReader(TestCase):
    def test_mixed_and_gas_only(self):
        for omega in (.315,.0493017):
            with TemporaryDirectory() as tmp:
                root = Path(tmp)
                lines = []
                for lev,folder in ((4,"base"),(5,"fine")):
                    (root/folder).mkdir()
                    n = 2**lev
                    header = HEADER.pack(n,n,n,25/.6736/n,0,0,0,.02,omega,1-omega,67.36,.0493017)
                    h = HEADER.unpack(header)
                    z,y,x = np.indices((n,n,n))
                    data = [x/256,y+1,-z-1,x+1,np.zeros_like(x)]
                    if lev==4:
                        data[-1][6:10,6:10,6:10]=1
                    for name,cube in zip(FIELDS,data,strict=True):
                        with (root/folder/("ic_"+name)).open("xb") as stream:
                            stream.write(record(header))
                            for plane in cube:
                                stream.write(record(plane.astype("<f4").tobytes()))
                    for i,j,k in product(range(16) if lev==4 else range(12,20),repeat=3):
                        rho = (1+i/256)*h[11]/h[8]
                        scale = rho*h[7]/(n*h[3]*h[10])
                        flag = data[-1][k,j,i]
                        lines.append(f"PAIRED_GAS {lev} {i} {j} {k} {flag} {rho} "
                                     f"{(j+1)*scale} {(-k-1)*scale} {(i+1)*scale}")
                self.assertEqual(check(root,omega,lines),4608)
                with self.assertRaisesRegex(ValueError,"momentum"):
                    check(root,omega,[lines[0].rsplit(" ",1)[0]+" 0"])
                with self.assertRaisesRegex(ValueError,"Duplicate"):
                    check(root,omega,[lines[0]]*2)
                with self.assertRaisesRegex(ValueError,"coverage"):
                    check(root,omega,lines[:1])
