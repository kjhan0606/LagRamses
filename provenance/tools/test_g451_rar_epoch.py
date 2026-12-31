"""Check the G451 tracer selection and particle inventory on small inputs."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import h5py
import numpy as np

from g451_rar_epoch import paired_epoch, particle_counts
from test_g451_rar import fixture


class EpochTest(unittest.TestCase):
    def test_gas_tracer_controls_association_selection(self):
        with TemporaryDirectory() as temp:
            paths = {m: Path(temp)/(m+".h5") for m in ("l","q")}
            for m, path in paths.items():
                q = m=="q"
                fixture(path,q)
                with h5py.File(path,"r+") as f:
                    gas = f["hydro/level_5"]
                    gas["uold_19" if q else "uold_18"] = gas["uold_1"][:]*(.3 if q else .8)
            state = dict(stage="test", models={m:dict(aexp=1., active_stars=4) for m in paths})
            args = dict(radii=(2.4,3.4,4.4), size=16)
            first = paired_epoch(paths,state,**args)
            self.assertEqual(first["models"]["l"]["status"],"stellar_frame")
            self.assertEqual(first["models"]["q"]["status"],"no_stellar_frame_in_g451_tracer")
            self.assertFalse(first["common_streaming_rings"])
            with h5py.File(paths["q"],"r+") as f:
                gas = f["hydro/level_5"]
                gas["uold_19"][:] = .8*gas["uold_1"][:]
            both = paired_epoch(paths,state,**args)
            self.assertEqual(both["models"]["l"]["selected"]["first_star_id"],1)
            self.assertEqual(both["models"]["q"]["selected"]["first_star_id"],11)
            self.assertEqual(both["models"]["l"]["particle_aperture"]["resolved_particle_count"],5)
            self.assertEqual(both["models"]["q"]["particle_aperture"]["resolved_particle_count"],4)
            self.assertFalse(both["meets_reference_particle_count"])
            self.assertEqual(len(both["common_streaming_rings"]),3)
            self.assertAlmostEqual(both["common_streaming_rings"][0]["q_minus_l_dex"]["rotation"]["fine"],
                                   np.log10(4.))

    def test_periodic_particle_aperture(self):
        with TemporaryDirectory() as temp:
            path = Path(temp)/"particles.h5"
            with h5py.File(path,"w") as f:
                p = f.create_group("particles")
                p.attrs["npart_total"] = 7
                p["ptypep"] = [1,0,0,0,1,2,0]
                p["mass"] = [1.,2.,8.,2.,0.,1.,32.]
                p["x_1"] = [.01,.96,.96,.90,.98,.98,.98]
                p["x_2"] = [.5,.5,.5,.5,.5,.5,.5]
                p["x_3"] = [.5,.5,.5,.5,.5,.5,.57]
            count = particle_counts(path,[.98,.5,.5],100.,5.)
            self.assertEqual(count["positive_mass_stars"],1)
            self.assertEqual(count["dark_matter_particles"],2)
            self.assertEqual(count["finest_mass_dark_matter_particles"],1)
            self.assertEqual(count["resolved_particle_count"],2)
            self.assertFalse(count["reaches_reference_particle_count"])


if __name__=="__main__":
    unittest.main()
