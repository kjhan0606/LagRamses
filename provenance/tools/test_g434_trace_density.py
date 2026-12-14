from pathlib import Path
import struct
from tempfile import TemporaryDirectory
import unittest
import numpy as np

from lcdm_g434_trace_density import compare, grid, traced


class TraceTest(unittest.TestCase):
    def test_coordinates(self):
        density = np.arange(4*6*8).reshape(4,6,8)
        mask = np.ones_like(density)
        cells = np.array([[5,4,2]])
        origin = np.array([6,6,4])
        result = traced(mask,density,origin,cells,width=2)
        np.testing.assert_array_equal(result[0],density[:2,2:4,4:6].ravel())
        mask[1,3,4] = 0
        with self.assertRaises(ValueError):
            traced(mask,density,origin,cells,width=2)

    def test_transitions(self):
        old = np.array([[-1.2,-1.,-.95],[-.9,0.,0.]])
        new = np.array([[0.,-1.,-.9],[-.95,-1.,0.]])
        report = compare(old,new)
        self.assertEqual(report["floor_transitions"],dict(resolved=2,persistent=1,new=2))
        self.assertEqual(report["nonpositive_transitions"],dict(resolved=1,persistent=1,new=1))
        self.assertAlmostEqual(report["z49"]["deficit_background_cells"],.45)
        self.assertEqual(report["z99"]["affected_parent_cells"],2)

    def test_records(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"ic_deltab"
            dx = 25/.6736/4096
            header = struct.pack("<i3i9fi",48,3,2,2,dx,2*dx,3*dx,4*dx,.01,.315,.685,67.36,.0493017,48)
            body = b"".join(struct.pack("<i6fi",24,*range(i,i+6),24) for i in (0,6))
            path.write_bytes(header+body)
            data,origin = grid(path,99)
            np.testing.assert_array_equal(origin,[2,3,4])
            np.testing.assert_array_equal(data,np.arange(12).reshape(2,2,3))
            with self.assertRaises(AssertionError):
                grid(path,49)
            del data
            path.write_bytes(header+body[:-4]+bytes(4))
            with self.assertRaises(ValueError):
                grid(path,99)
