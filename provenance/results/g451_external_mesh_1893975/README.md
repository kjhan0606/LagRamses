# Mesh dependence of the uniform field response in G451

At the gas density peak selected in the QUMOND parent, a uniform
Newtonian field reduced the inward QUMOND force projection in every
calculation. The fractional change agreed much better across grids
than the absolute force. We compared exactly the same positions,
weights and applied vectors for each snapshot.

## At the density peak

The [original calculation](../g451_external_1893929/README.md) defined
b as the mass-weighted Newtonian acceleration across a radius of four
parent cells at **G451**. Here we measure the response at the **other
site**, the QUMOND peak. The two sites share a box. The imposed field
is +b or −b throughout the box. The magnitude of b is 0.004664 a₀ at
z = 58.832 and 0.007536 a₀ at z = 48.982. The two redshifts do not
constitute a time series at constant imposed field.

For a fixed sphere C = −Σ m r·g / (H² Σ m |r|²) measures the inward
projection of the relative peculiar acceleration. We divide C with
the imposed field by C without the offset **on the same grid**. The
table uses four original cells in radius, 9.67 and 11.58 proper kpc
at the two epochs. The ranges cover eight origins of the coarse
mesh. They are not statistical errors.

| z | Method | C without offset | C(+b) / C(0) | C(−b) / C(0) |
| ---: | --- | ---: | ---: | ---: |
| 58.832 | Finite volume 256³ | 0.41438 | 0.51479 | 0.51808 |
| 58.832 | Spectral 256³ | 0.41873 | 0.51524 | 0.51856 |
| 58.832 | Finite volume 128³ | 0.36364–0.36458 | 0.51453–0.51734 | 0.51737–0.52071 |
| 48.982 | Finite volume 256³ | 0.85798 | 0.58349 | 0.58785 |
| 48.982 | Spectral 256³ | 0.86678 | 0.58498 | 0.58937 |
| 48.982 | Finite volume 128³ | 0.74852–0.75056 | 0.57740–0.58322 | 0.58114–0.58757 |

Across both directions and all discretizations the reduction spans
47.9–48.5 per cent at z = 58.832 and 41.1–42.3 per cent at z = 48.982.
At the later epoch the coarse baseline is about 13 per cent smaller
than the 256³ finite-volume value. At a radius of two parent cells
the corresponding baseline falls from 1.587 to 1.002–1.012. At eight
cells it falls from 0.4564 to 0.4416–0.4417. The ratios in the table
cannot certify convergence of absolute forces on galaxy scales.

## At G451

The gravitational projection at G451 points outward. At z = 48.982,
adding +b reduces the magnitude to 0.7211–0.7214 of the corresponding
baseline at four cells. Cancelling b amplifies the magnitude by 5.414
to 5.424 on the coarse grids, 5.920 in the original finite-volume
calculation and 5.995 in the spectral calculation. At two cells the
range widens to 6.210–8.217. The imposed vector cancels the local
mean exactly only on the original mesh at the reference radius.
A near-zero mean field makes the inferred response more dependent
on scale and discretization. A single multiplicative correction for
all positions is not supported by the measurements.

## What changed in the calculation

The [analysis](../../tools/g451_external_mesh.py) averages 2 × 2 × 2
blocks starting at either parity along each axis. We interpolate the
coarse vector fields linearly back to the original cell centres with
periodic boundaries. The offset remains the vector measured at 256³.
The independent [spectral calculation](../../tools/peak_external_field.py)
computes the longitudinal projection of the QUMOND flux and excludes
Nyquist planes. Both methods solve for the internal field. A constant
offset leaves the Newtonian projection unchanged to within 10⁻¹² at
fixed discretization. Tests include affine interpolation, wrapping,
mass assignment and oblique external fields for three plane waves.

Grammar job 1893975 ran in 85 seconds at revision
eafa40073103dc19a63ec913147cdba1b03810a5. The [results](mesh.json)
include every grid origin, both signs and the two, four and eight
cell spheres plus the original 2,015 cells. Verify the archive with
`sha256sum --strict -c artifacts.sha256`. The input manifest points to
the prepared working directory on Grammar. No new dumps were written.

The tests vary the analysis mesh on two gas snapshots from a single
simulation. They cannot test time integration, AMR evolution, stellar
feedback, or the RAR of a rotating disc. The imposed offset provides
a controlled probe of the field equation, not a measurement of the
external acceleration of a galaxy.
