## Sources and frames

For each redshift we use the gas density peak in material with a G451
tracer mass fraction above one half in each model. We fix the centre
and the plane normal to the local gas angular momentum before sampling
each field. At each of 64 azimuths we subtract the acceleration at the
centre and project onto the inward radial unit vector. We then take the
median over azimuth. Positive values mean inward **peculiar** gravity.
The expansion term is absent. No circular or equilibrium motion is
assumed. The two frames need not coincide or follow the same material
across outputs.

Each row of [rings.csv](rings.csv) compares five medians in m/s² on
one mesh, at one radius, in one frame. N and Q denote the Newtonian
and QUMOND equations. L and Q in the second position denote the
two evolved gas distributions. Only the first column of accelerations
includes a CDM component.

| Symbol | Column | Field | Source |
|---|---|---|---|
| A | N_total | Newtonian | ΛCDM gas and CDM |
| B | N_L | Newtonian | ΛCDM gas |
| C | Q_L | QUMOND | ΛCDM gas |
| D | N_Q | Newtonian | QUMOND gas |
| E | Q_Q | QUMOND | QUMOND gas |

The acceleration difference E − A includes a change B − A from removing
CDM. To separate the two remaining changes we calculate both B → C → E
and B → D → E. The mean contribution from the field equation is
[(C − B) + (E − D)] / 2. The mean contribution from the gas distribution
is [(D − B) + (E − C)] / 2. All three contributions sum to E − A.
The [full table](terms.json) also records the interaction
(E − D) − (C − B). A large interaction makes the allocation sensitive
to the order of the changes. The decomposition uses differences of
medians, so B − A need not equal the median CDM acceleration alone.
The gas distributions reflect different initial conditions, expansion
histories and growth. The split describes instantaneous fields only.

We use periodic Poisson solves over the full parent volume and check
the gas and CDM masses on both meshes. We compare only radii covering
at least two cells on both meshes and passing the native AMR sampling
criterion in the defining frame. The two meshes give a check of sampling
sensitivity. Agreement cannot establish convergence of the zoom evolution
or the QUMOND force at AMR boundaries.

## Reproduction

The [Grammar script](job.sbatch) uses the [pinned revision](revision.txt),
the [z = 39 pair](../g451_pair_update_1923299/), an independent
[QUMOND calculation](../g451_z39_exterior_1923641/) and the earlier
[full volume comparison](../g451_parent_cdm_1917118/). The production
snapshots stay on Grammar. The job creates no snapshots or backups.

Run `sha256sum -c bundle.sha256` from the archive directory.
Run `python3 -IsB check_table.py` to compare the native measurements
and check both orders against the five raw medians in the two epochs.
Run `python3 -IsB plot.py` with Matplotlib installed to draw the four
panels. The graph omits D for clarity. The two meshes share the same
underlying snapshots, so the bands describe numerical differences and
have no statistical interpretation.
