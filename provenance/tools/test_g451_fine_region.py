"""Synthetic octs on opposite sides of the periodic seam and two nested levels."""
import unittest

import h5py
import numpy as np
from g451_fine_region import locate, zone_map


def octs(f, level, parents, children):
    key = f"level_{level}"
    mesh = f.create_group(f"amr/{key}")
    mesh.attrs["ngrid_total"] = len(parents)
    for i, col in enumerate(np.array(parents).T):
        mesh[f"xg_{i+1}"] = (col+.5)/2**(level-1)
    flags = np.zeros(8*len(parents),dtype=int)
    flags[children] = 1
    mesh["son_flag"] = flags
    gas = f.create_group(f"hydro/{key}")
    gas["uold_1"] = np.ones(len(flags))
    gas["uold_18"] = np.tile([0.,.5,.51,1.],2*len(parents))
    gas["uold_19"] = np.ones(len(flags))


class FineTest(unittest.TestCase):
    def setUp(self):
        self.f = h5py.File("fixture.h5","w",driver="core",backing_store=False)
        self.addCleanup(self.f.close)
        self.zones = zone_map(np.array([[0,0,0],[1,0,0]]),np.array([True,False]))
        octs(self.f,12,[[0,0,0],[8,0,0],[2047,0,0]],[0,8,17])

    def first(self):
        octs(self.f,13,[[0,0,0],[16,0,0],[4095,0,0]],[0])

    def test_nested(self):
        self.first()
        octs(self.f,14,[[0,0,0]],[])
        answer = locate(self.f,18,self.zones,8**12)
        self.assertEqual(answer["refined_initial_cells"],3)
        self.assertEqual(answer["fraction_of_fine_gas_inside_trace"],2/3)
        self.assertEqual(answer["fraction_of_fine_gas_inside_inner"],1/3)
        for v in answer["totals"].values():
            self.assertEqual(v["volume_in_base_cells"],8**-4)
            self.assertEqual(v["gas_msun"],1.)
        self.assertEqual(answer["totals"]["inner"]["leaves"],15)
        self.assertEqual(answer["totals"]["outside"]["tagged_leaves"],4)
        self.assertEqual(locate(self.f,19,self.zones,8**12)["totals"]["inner"]["tagged_leaves"],15)

    def test_no_extra_levels(self):
        self.f["amr/level_12/son_flag"][:] = 0
        answer = locate(self.f,19,self.zones,8**12)
        self.assertIsNone(answer["fraction_of_fine_gas_inside_trace"])
        self.assertEqual(answer["levels"],{})

    def test_missing_child(self):
        self.first()
        with self.assertRaises(ValueError):
            locate(self.f,18,self.zones,1.)

    def test_wrong_parent(self):
        octs(self.f,13,[[0,0,0],[16,0,0],[4094,0,0]],[])
        with self.assertRaises(ValueError):
            locate(self.f,18,self.zones,1.)

    def test_duplicate(self):
        octs(self.f,13,[[0,0,0],[0,0,0],[4095,0,0]],[])
        with self.assertRaises(ValueError):
            locate(self.f,18,self.zones,1.)


if __name__ == "__main__":
    unittest.main()
