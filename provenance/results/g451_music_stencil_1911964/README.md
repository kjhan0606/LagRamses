# G451 lagMUSIC high-order Poisson replay

The fourth- and sixth-order Laplacians use neighbours two cells away
along each axis. Those neighbours share the centre cell's parity.
In-place Gauss–Seidel updates from different OpenMP threads can read
and write the same parity during one sweep. The change keeps the
original serial order for those sweeps and keeps threading for the
second-order stencil and the other stages.

Grammar 1911964 replayed one fixed-noise zoom with the original
one-thread executable, the original four-thread executable and the
patched four-thread executable. The largest relative L2 differences
between the patched output and the original serial output were zero
for the second- and fourth-order cases and 4.83 × 10⁻¹⁶ for the
sixth-order case. The unfixed fourth-order run differed by
6.04 × 10⁻⁷. The [comparison](replay/comparison.json) covers
the native GRAFIC density, velocities, displacements and mask.

The [lagMUSIC source change](https://github.com/kjhan0606/lagMUSIC/tree/0615793d715fe4767645d0189170bb8bd7111bf3)
was checked on the bounded zoom. This receipt covers the local
OpenMP smoother and leaves the full G451 L12 and L13 replays to their
separate checks.
