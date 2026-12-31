"""Relink the archived MUSIC build with one thread in the multigrid solver."""
from pathlib import Path
import subprocess
import sys

from zoom_target_grids import relink


def build(parent):
    original = parent / "source/src/poisson.cc"
    text = original.read_text()
    anchor = "double multigrid_poisson_plugin::solve( grid_hierarchy& f, grid_hierarchy& u )\n{"
    if text.count(anchor) != 1:
        raise ValueError("Expected the archived multigrid entry point")
    scoped_threads = """
    struct SerialPoissonThreads {
        const int previous_threads;
        SerialPoissonThreads() : previous_threads(omp_get_max_threads()) {
            omp_set_num_threads(1);
            fftw_plan_with_nthreads(1);
        }
        ~SerialPoissonThreads() {
            fftw_plan_with_nthreads(previous_threads);
            omp_set_num_threads(previous_threads);
        }
    } serial_poisson_threads;
"""
    rebuild = Path("MUSIC_relinked")
    relink(parent, rebuild, {})
    subprocess.run(["cmp", str(parent / "build/MUSIC"), str(rebuild)], check=True)
    rebuild.unlink()
    trial = Path("poisson.cc").resolve()
    trial.write_text(text.replace(anchor, anchor + scoped_threads, 1))
    relink(parent, Path("MUSIC_serial_poisson"), {"poisson": trial})


if __name__ == "__main__":
    build(Path(sys.argv[1]))
