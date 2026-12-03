"""Exercise the fixed-source callback with the production AMR/Poisson modules."""

import gzip
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
DRIVER = """
program probe
  use amr_parameters, only: dp, ndim, nvector, boxlen
  use poisson_parameters, only: gravity_type, gravity_params
  implicit none
  real(dp)::x(nvector,ndim),d(nvector),width
  integer::ios
  boxlen=1d0
  gravity_params=0d0
  read(*,*)gravity_type,gravity_params(1:2)
  gravity_params(3:4)=[0.3d0,0.4d0]
  do
     read(*,*,iostat=ios)x(1,:),width
     if(ios<0)exit
     if(ios/=0)error stop 3
     call rho_ana(x,d,width,1)
     write(*,'(ES25.16)')d(1)
  end do
end program probe
subroutine clean_stop()
  error stop 2
end subroutine clean_stop
"""


class DiscMapTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.tmp.cleanup)
        cls.dir = Path(cls.tmp.name)
        (cls.dir / "driver.f90").write_text(DRIVER)
        sources = ["patch/lagRamses/amr_parameters.jaehyun.f90",
                   "patch/lagRamses/poisson_parameters.f90", "patch/cuRamses/rho_ana.kjhan.f90"]
        subprocess.run(["gfortran", "-cpp", "-DNDIM=3", "-DNPRE=8", "-DNVAR=5", "-fopenmp", "-fcheck=all",
                        "-ffree-line-length-none", *(ROOT / name for name in sources),
                        "driver.f90", "-o", "probe"], cwd=cls.dir, check=True)

    def run_probe(self, mode, cells, check=True, heights=(.1, .04)):
        text = f"{mode} {heights[0]} {heights[1]}\n" + "".join(" ".join(map(str, cell)) + "\n" for cell in cells)
        return subprocess.run([self.dir / "probe"], cwd=self.dir, input=text, capture_output=True,
                              text=True, check=check, env={**os.environ, "OMP_NUM_THREADS": "2"})

    def test_asymmetric_map_overlap_and_refinement(self):
        # Square pixels occupy [0.125,0.875] on both axes.
        a = np.array([[1., 2., 9.], [0., 7., 0.], [4., 0., 3.]])
        b = np.array([[4., 0., 0.], [5., 1., 3.], [0., 2., 6.]])
        with (self.dir / "disc_map_code.dat").open("w") as out:
            out.write("LAGRAMSES_DISC_MAP_V1\n3 0.25\n")
            np.savetxt(out, np.column_stack([a.ravel(), b.ravel()]))
        parent = np.array([0.28, 0.43, 0.55, 0.34])
        children = [(parent[0] + i*.085, parent[1] + j*.085, parent[2] + k*.085, .17)
                    for i in (-1, 1) for j in (-1, 1) for k in (-1, 1)]
        cells = [(0.75, 0.25, 0.5, 0.25), (0.25, 0.75, 0.43, 0.05), (0.9, 0.1, 0.67, .04),
                 (0.872, 0.16, 0.52, 0.14), (0.5, 0.5, 0.5, 1.), parent, *children]
        got = np.fromstring(self.run_probe(-6, cells).stdout, sep=" ")
        expected = []
        start = .125 + np.arange(3)*.25
        for x, y, z, w in cells:
            def overlap(c):
                return np.maximum(0, np.minimum(start + .25, c + w/2) - np.maximum(start, c - w/2))
            area = np.outer(overlap(y), overlap(x))
            def cdf(v, h):
                return .5*np.exp(v/h) if v <= 0 else 1 - .5*np.exp(-v/h)
            expected.append(sum(np.sum(area * surface) * (cdf(z-.5+w/2,h) - cdf(z-.5-w/2,h))
                                for surface, h in [(a,.1), (b,.04)]) / w**3)
        np.testing.assert_allclose(got, expected, rtol=1e-12, atol=1e-13)
        self.assertAlmostEqual(got[5], got[6:].mean(), places=12)

    def test_reject_invalid_map(self):
        for row in ["1", "-1 2", "NaN 0"]:
            (self.dir / "disc_map_code.dat").write_text("LAGRAMSES_DISC_MAP_V1\n1 0.25\n" + row + "\n")
            p = self.run_probe(-6, [[.5,.5,.5,.25]], check=False)
            self.assertNotEqual(p.returncode, 0)
            self.assertIn("invalid or missing disc_map_code.dat", p.stdout)

    def test_legacy_radial_source(self):
        for name, val in [("star_profile_code.dat", 2), ("hi_profile_code.dat", 4)]:
            (self.dir / name).write_text(f"2\n0 {val}\n0.4 {val}\n")
        w = 0.125
        got = float(self.run_probe(-5, [[.5, .5, .5, w]]).stdout)
        expected = sum(val * -np.expm1(-w/(2*h))/w for val,h in [(2,.1), (4,.04)])
        self.assertAlmostEqual(got, expected, places=12)

    def test_ddo52_map_mass_and_quadrants(self):
        inputs = ROOT / "provenance/results/ddo52_disc_map_20261203"
        meta = json.loads((inputs / "sources.json").read_text())
        source = meta["source"]
        heights = np.array(source["exponential_heights_kpc"]) / source["box_kpc"]
        unit_mass = source["unit_density_g_cm3"] * source["unit_length_cm"]**3 / 1.98847e33
        half = source["pixels_per_axis"] // 2
        cells = [(x,y,z,.5) for y in (.25,.75) for x in (.25,.75) for z in (.25,.75)]
        for reduction, info in meta["gas"].items():
            with self.subTest(reduction=reduction):
                path = self.dir / "disc_map_code.dat"
                with gzip.open(inputs / f"{reduction}_disc_map_code.dat.gz", "rb") as data:
                    path.write_bytes(data.read())
                step = source["step_kpc"] / source["box_kpc"]
                pixel_mass = np.loadtxt(path, skiprows=2).reshape(2*half, 2*half, 2) * step**2 * unit_mass
                expected = [meta["stars"]["mass_msun"], info["signed_hi_mass_msun"] * source["helium_factor"]]
                np.testing.assert_allclose(pixel_mass.sum(axis=(0,1)), expected, rtol=2e-12)
                quadrant = pixel_mass.reshape(2,half,2,half,2).sum(axis=(1,3))
                side_fraction = -.5 * np.expm1(-.5/heights)
                expected_per_octant = np.repeat((quadrant @ side_fraction).ravel(), 2)
                got = np.fromstring(self.run_probe(-6, cells, heights=heights).stdout, sep=" ")
                np.testing.assert_allclose(got * .5**3 * unit_mass, expected_per_octant, rtol=2e-12)


if __name__ == "__main__":
    unittest.main()
