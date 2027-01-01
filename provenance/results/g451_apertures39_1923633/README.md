# Radial extent of the G451 zoom

At the [original ΛCDM gas peak](../g451_rar_inputs_1923559/apertures.json)
at redshift 48.982, the enclosed coarse CDM count rose from zero at
16 proper kpc to 13,471 at 20.87 kpc. At the coordinates of the QUMOND
gas peak the same ΛCDM output already contained 1,821 coarse particles
inside 8 kpc. Neither position identifies a stellar disc. QUMOND has
no CDM.

## How will the fractions change by redshift 39?

Grammar job 1923633 depends on successful completion of 1923299.
Both processes in the [analysis](../../tools/g451_apertures39.py)
read the same ΛCDM checkpoint. Each uses the peak of one zoom to
set the centre. At each earlier proper radius we compare four
enclosed coarse mass fractions in order.

1. Use the earlier sphere at redshift 48.982.
2. Keep the same comoving centre and comoving radius at redshift 39.
3. Move the centre to the new gas peak at the same comoving radius.
4. Return to the original proper radius around the new peak.

The three successive differences add to the total change along
the chosen path. A change of peak can select a different structure.
The calculation cannot establish ancestry. An empty sphere has no
mass fraction. The [tests](aperture_tests.txt) include a peak crossing
the periodic boundary and opposite shifts from moving the centre and
changing the radius. The job requests two CPUs and 3 GiB for up to ten
minutes. The report goes to
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_apertures39_1923633/comparison.json`.
No new simulation output is required.

## Once stars form

The [original L12 measurement](../../tools/g451_rar_epoch.py) at
revision 90f02ad83 adds 12, 16 and 20.87 proper kpc. The wider source
window can change the baryonic field reconstruction and the projected
annulus edges at smaller radii. Comparisons between epochs should use
the same set of radii. At each selected stellar centre the independent
[particle census](../../tools/g451_radial_purity.py) checks the initial
mass hierarchy and the outer sphere against the original particle reader.
We exclude any ΛCDM ring enclosing coarse CDM from the RAR. The velocity
and the separate gas rotation interval remain available. External tides,
force resolution and convergence still require independent checks.

The [89 tests](ring_tests.txt) include a periodic mock galaxy with a
coarse particle at 18 kpc. Streaming extends to 20.87 kpc in the
fixture while the last uncontaminated sample lies at 16 kpc.
The earlier six-radius analysis remains pinned in controller 1923299.
Use the new source when staging the next controller or reanalysing
a completed stellar epoch. The independent matched L12 and L13
comparison already samples all nine radii and keeps its own census.
