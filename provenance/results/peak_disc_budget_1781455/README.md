# Refinement needed to cover a present-day NGC 2403 analogue

Grammar 1781455 used the archived FR02 gas profile with helium, an
exponential scale height of 200 pc and a grid face on the midplane.
The parent gas mass estimate is Σ(R) D² [1 − exp(−D/h)] / 2, where D is
the parent width. It neglects surface density changes across that cell.
The radial integral reproduces the original tapered mass to 1e-5.

The pilot's QUMOND build uses init_time.kjhan.f90 and flag_utils.kjhan.f90
at dc1f2173. Its reference gas mass is the cosmic mean baryon mass in
one cell of the finest initial level, about 4619 solar masses here.
In the branch with the tracer and stellar particle coupling, density can
flag a cell if its gas mass exceeds m_refine times that mass. Tracer
levels in the ICs stop at 14. The actual QUMOND pilot stops at L14.
These hypothetical thresholds apply to new levels at z=0.

| Target | Width (pc) | Parent satisfies 8 | Parent satisfies 1 |
|---|---:|---:|---:|
| L19 | 283.2 | 62/64 | 64/64 |
| L20 | 141.6 | 52/64 | 64/64 |
| L21 | 70.8 | 37/64 | 55/64 |
| L22 | 35.4 | 0/64 | 40/64 |

At the 1.77, 2.18 and 2.57 kpc triplet, the L21 parent masses for reaching
L22 range from 1.78 to 1.92 reference masses. The table tests one local
criterion. Neighbour buffers, stellar sources, prior refinement and
actual gas structure can change coverage.

The geometric estimate starts from 47,607,589 initial leaves and assumes
an axis-aligned disc centred on a grid vertex inside an existing L14 patch.
Each refinement adds seven leaves. For R < 21 kpc and |z| < 400 pc,
L21 adds 3,504,984 leaves and L22 adds 26,830,776. The 41 GMRES basis
vectors and four work arrays alone need about 1.18 and 9.00 GiB extra
across all ranks. This excludes additional guard cells, particle and
hydro arrays, mesh connectivity, FFT buffers and load imbalance.
It gives no bound on per-rank memory. A production comparison should
verify actual common coverage around the evolved disc and repeat at
a finer spacing before using its rotation curve.
