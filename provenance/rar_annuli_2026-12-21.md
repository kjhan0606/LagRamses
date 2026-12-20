# Measuring radial gas momentum during adaptive evolution

We implemented the volume integrals from the [FIRE gas test](fire_core_momentum_2026-12-21.md)
inside an isolated build of lagRamses. In the new calculation the force
comes directly from the gravity solver. We can also measure changes in
the gas when the grid changes and when stars form or return material.
Those changes occur at the same code time as the final gravity kick.
Treating them as a continuous acceleration can introduce large errors
in an individual profile.

## What we ran

[Grammar 1798225](results/rar_annuli_build_1798225/) built revision
a3a5e6e9. The [build script](tools/rar_annuli_build.sbatch) inserts
[a private routine](tools/rar_annuli.inc) into the verified runtime
from 3f207cf5 at four points. It changes no solver equation or production
default. The fixed-epoch regression passed with and without the FFT
preconditioner. The instrumented executable reads the optional file
`rar_windows.in` once on rank zero and broadcasts its contents. An absent
file disables the measurement. The 18 numbers give the reference
supercomoving time, three centre coordinates, three constant frame
velocities, a unit normal, half-widths b and H, and six ring centres.
Use code units. The centre moves at the frame velocity. The axis and
the comoving window sizes stay fixed. The entire support must fit
inside half the periodic box.

[Grammar 1798232](results/rar_annuli_pair_1798232/) ran four MPI ranks
for eight common steps of 0.02 from z = 49 using the same gas initial
conditions. The namelists differ only in `use_mond`.
The [Newtonian run](results/rar_annuli_pair_1798232/newton/effective.nml)
contains baryons only. The [QUMOND run](results/rar_annuli_pair_1798232/qumond/effective.nml)
uses the same baryonic background with Ωb = Ωm = 0.0493017.
Both include cooling, UV heating, stellar birth and the configured
stellar return channels. This test does not establish that every
channel fired. Both omit dark matter, black holes, AGN feedback,
dust and radiation transport. The Newtonian case is a force control.
A ΛCDM zoom still needs its own dark matter and cosmological background.

The effective inputs are in
`/gpfs/kjhan/RAR_QUMOND/runs/rar_annuli_pair_1SL3ImZo/{qumond,newton}/effective.nml`.
Both had noutput = 1 with the unreachable pair aout = 1.1 and
tout = 10¹⁰⁰, and foutput = fbackup = 10⁹. Neither wrote a dump or
backup. We budgeted 8 GiB for diagnostics and had 97.18 TB available
at launch. This verification used detailed cell exports, about 0.5 GiB
per case. Each [compact time series](results/rar_annuli_pair_1798232/qumond/windows.txt)
alone occupies 83,904 bytes. The routine can run independently of the
per-cell export flags.

## How the time derivative enters

The label RAR_ANNULUS_V1 precedes step, stage, ring, time, scale factor
and ring centre. Its next 13 columns are the sum of weighted masses,
sum of squared weighted masses, mass integrals of R, vφ, vφ², RvR and
−R gR, the pressure integral, radial and vertical transport integrals,
mass integral of cell width, mass with nonpositive pressure and number
of contributing leaves. Integrals use the compact weight W from the
[FIRE pilot](fire_m11h_momentum_2026-12-21.md#radial-momentum-of-the-gas)
and leaf volumes. We compute thermal pressure before subtracting the
frame velocity. A negative value of −R gR means an outward force.
The code makes one collective sum over all six windows at each stage.

Let J be the integral of ρ W R vR. Stages 0 and 1 bracket the step,
including both gravity kicks. Stage 2 follows a change in topology.
When the grid stays fixed, use stage 1 for stage 2. Stage 3 follows
the stellar update. Stage 3 equals stage 0 of the next step for every
recorded quantity. The last start at step 8 has no end and contributes
no derivative. For Δt and endpoint mean mass M we use

    T = −(J₁ − J₀)/(M Δt)
    A =  (J₂ − J₁)/(M Δt)
    S =  (J₃ − J₂)/(M Δt).

A finite difference across the whole update would give T − A − S.
A and S describe jumps divided by the step duration. S includes the
net change during the stellar update, including gas removal. We average
the two endpoint integrals for gravity G and the sum K of azimuthal,
thermal and transport terms and divide by M. The residual is K + T − G.
We use supercomoving squared velocity throughout. For a coarse mesh,
point samples of the continuum terms need not reproduce the numerical
fluxes through cell faces.

## Independent checks

[Grammar 1798255](results/rar_annuli_check_1798255/summary.json) reproduced
all 13 quantities from the cell exports in 90 windows per model, covering
eight final kicks and seven changes of grid. It matched local cell IDs
for the kicks and level plus coordinates for the remapped gas. The
largest absolute discrepancy in the gravity integral was 6.36 × 10⁻²²
in code units. All 96 QUMOND leaf files matched the hashes from the
[earlier uninstrumented control](results/peak_delta_pair_1798211/stellar.sha256).
This checks the gravity output in this test, without assuming bitwise
reproducibility for other decompositions.

## What cancels when we subtract the two runs?

[Grammar 1798268](results/rar_annuli_diff_1798268/contrast.json)
verified identical leaf geometry before the two kicks in each step
by comparing the common mesh used for that step. The calculation
matched each kick to its RAMSES cell on the same rank. We projected
the two changes in momentum along the radius and weighted each at its
own epoch. Their sum, with the inward sign and divided by M Δt, agreed
with the gravity integral to within 1.50 × 10⁻¹⁶ in squared code speed.
The first analysis submission 1798262 stopped on an incorrect input
path before reading the results. We corrected the path and reused the
original runs.

The table gives rms values in squared code speed over all six windows
and eight complete intervals. For the last column we subtract the two
signed profiles before taking the rms.

| Quantity | Newtonian baryons | QUMOND | QUMOND minus Newtonian |
|---|---:|---:|---:|
| Direct gravity G | 2.939 × 10⁻⁶ | 1.348 × 10⁻⁵ | 1.054 × 10⁻⁵ |
| Steady terms K | 1.515 × 10⁻⁴ | 1.515 × 10⁻⁴ | 2.067 × 10⁻⁷ |
| Time term T | 1.373 × 10⁻³ | 1.374 × 10⁻³ | 1.035 × 10⁻⁵ |
| Mesh change A | 2.805 × 10⁻³ | 2.805 × 10⁻³ | 2.436 × 10⁻⁷ |
| Stellar update S | 5.720 × 10⁻⁵ | 5.719 × 10⁻⁵ | 1.538 × 10⁻⁸ |
| Residual across the full update | 4.184 × 10⁻³ | 4.184 × 10⁻³ | 2.395 × 10⁻⁷ |
| Residual across transport and kicks | 1.522 × 10⁻³ | 1.522 × 10⁻³ | 2.578 × 10⁻⁸ |

Consider ΔG = G(QUMOND) − G(Newtonian). In this short test
rms[Δ(K + T) − ΔG] / rms(ΔG) = 0.245%. Using the full update
without separating the jumps gave 2.27%. The reconstructed
[difference](results/rar_annuli_diff_1798268/contrast.csv) had the
correct sign in all 48 entries. The fractional error for individual
steps ranged from 0.096% to 0.366%. Windows and intervals overlap or
share states. They provide no independent sample of galaxies.

**The absolute force reconstruction failed in both runs.** All 48
values of G in each run were outward in the chosen frame, which is
a numerical fixture with a prescribed centre and axis. The minimum
effective leaf count was about 61. One cannot assign circular speeds
to these signed values. The large common errors cancel over this
short interval on matched meshes. There is no reason to assume that
they will cancel once a CDM halo changes the orbits, the mesh or
the sites of star formation. The small error on the difference is
a check of the paired diagnostic. It cannot establish RAR accuracy
or a preference for either theory.

For an evolved pair, track the force in each galaxy separately and
record any divergence of the meshes, centres and source histories.
The calculation above uses a translating frame at constant velocity.
A recentered or rotating frame needs additional inertial terms.
The diagnostic also needs an explicit contribution from AGN and
other momentum sources when those channels operate. No change to
the running Group 434 job was made.
