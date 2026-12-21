# Enlarged zoom before the first hydro step

The [input comparison](peak_ellipsoid_overlap_2026-12-21.md)
defines the common volume and the coordinate transformation.
Start at z = 99 in the 100 comoving Mpc/h box. Use one hydro step
and sample the initial gravitational acceleration before updating
the gas. This is a short test. It does not evolve a galaxy to z = 0.

| Model | Ranks | Effective namelist |
|---|---:|---|
| ΛCDM | 8 | `/gpfs/kjhan/RAR_QUMOND/runs/peak_tier_first_l_QQZCxud0/effective.nml` |
| QUMOND | 16 | `/gpfs/kjhan/RAR_QUMOND/runs/peak_tier_first_q_gMHEPBZq/effective.nml` |
| Newtonian gas | 16 | `/gpfs/kjhan/RAR_QUMOND/runs/peak_tier_first_n_i41VCwXj/effective.nml` |

The files agree byte for byte with the three spherical controls.
The two gas runs differ in use_mond. Their common background
has Ω_m = Ω_b = 0.0493017 and Ω_Λ = 0.9506983. Both use the GR
baryon transfer and a fixed initial phase realization. The
Newtonian control disables sequential MOND sink seeding at
runtime. The ΛCDM run has Ω_m = 0.315 and includes CDM. We use
the [verified binaries](results/peak_ellipsoid_build_1800431/).
The two gas runs use the same binary. Each job checks its new
input hashes and the corresponding namelist before MPI launch.

The [initial gas mass budget](peak_initial_mass_capacity_2026-12-21.md) compares this mask with the gas that reaches the target aperture in each coarse parent.

## Numerics and output policy

The periodic mesh starts at L8 with FFTW. Abort on multigrid
failure with maxiter_fine = 100. The initial fields reach L14.
ΛCDM protects the L11 shell and allows L15 with an adaptive
mass threshold of eight and the birth tracer in slot 18.
The gas-only runs use L14 as the ceiling, the composite gravity
calculation, no load remapping and no level subcycling.
ΛCDM remaps every ten steps and also uses no subcycling.
Check the particle counts and grid capacity before evolution.

Use an ideal gas with γ = 5/3, HLLC, no Jeans pressure floor and
equilibrium cooling and heating with the Haardt–Madau background.
The initial fields contain primordial H and He with zero metals.
The runs enable star formation, winds, supernova feedback,
enrichment, black holes and AGN feedback. They disable dust and
radiative transfer. These switches do not imply that the first
step at z = 99 contains stars or black holes.

Use nstepmax = 1, noutput = 1, aout = 1.1 (z ≃ −0.091),
tout = 10¹⁰⁰ and foutput = fbackup = 10⁹. No snapshots or
backups are expected. Allow 8 GiB per run for diagnostics and
256 MiB for the comparison. Reject any unexpected output.

## Initial conditions and coverage

[Grammar 1800336](results/peak_ellipsoid_ic_1800336/summary.json)
generated the two fields with lagMUSIC b5ad9fee. The initial
conditions and noise files occupy 38,627,624,408 bytes. The
white noise agrees byte for byte on L8–L14 between the two new
models. Both use the same 49,293,632 L14 sites. The gas-only
writer uses grafic_gas_only = yes. The two transfer files and
velocity normalizations differ.

[Job 1800633](results/peak_ellipsoid_check_1800633/summary.json)
checked all 13,107,200 initial sites from 50 parent cells.
The maximum displacement along a single axis was 11.04 fine
cells. All displaced centres and all eight CIC neighbours
were inside the mask with at least 11 layers to spare. No
coarse centres entered the region. The seven central parents
had at least 64 spare layers. The wide L11 volume had at
least 13 spare layers. The expanded mask includes all 778,272
previous L11 grids and all 1,124,135 previous L14 grids.

After adding buffers, we predict 11,386,957 octets and 79,708,700
CDM particles of which 51,603,968 would start on L14. The ΛCDM
input allows 40 million octets and 256 million particles across
eight ranks. Global counts do not guarantee balance per rank.
The starting particle count covers a region of space. It gives
no lower bound on the bound particle count of an evolved halo.

[Job 1800634](results/peak_ellipsoid_fields_1800634/summary.json)
integrated 74,641,869 disjoint leaves over 16,777,216 parent
volumes. Both volume averages agree with the cosmic mean to
within 4 × 10⁻¹⁴. The source region has mean gas density 1.001319
in QUMOND and 1.012330 in ΛCDM relative to each model's cosmic
mean. The additional fields and links occupy 4,765,849,130 bytes.

## Changes at fixed coordinates

[Job 1800635](results/peak_ellipsoid_shift_1800635/summary.json)
matched all 8,993,080 original fine sites. Both coordinate shifts
are (112, −98, 39) in L8 intervals. The table gives the rms
of the difference after subtracting each regional mean, divided
by the rms of the original centred field.

| Field | Common volume | Edge | Interior | Seven central parents |
|---|---:|---:|---:|---:|
| Q gas contrast | 0.01525% | 0.01192% | 0.02417% | 0.02002% |
| Q gas velocity | 0.00535% | 0.00594% | 0.00467% | 0.00478% |
| ΛCDM gas contrast | 5.224% | 5.354% | 5.265% | 5.374% |
| ΛCDM gas velocity | 0.745% | 0.653% | 1.016% | 0.966% |

The rms difference in gas density contrast is 0.004827 in ΛCDM
and 3.533 × 10⁻⁹ in QUMOND. The ΛCDM change persists in the
interior. This is a change in the spatial fluctuations, not a
5% shift in mean density. A comparison of the two force fields
across zoom volumes must include the change in the initial fields.

Scaling from the previous hierarchy gives an estimated 16–30 GiB
per full dump. We measured 79.99 TB available before submission.
No full dump is scheduled within the simulated interval.
