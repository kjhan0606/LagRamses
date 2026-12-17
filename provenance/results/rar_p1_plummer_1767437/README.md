# Periodic QUMOND field compared with an isolated Plummer sphere

Grammar job 1767437 completed with exit code 0 in 17 seconds. The job
uses the same seven-point periodic Poisson operator, fourth-order force,
centred phantom-source divergence, and simple interpolation function
as the uniform-grid reference used for the Paper I disc fields. It
samples an analytic Plummer density in a box, subtracts the box mean,
and compares the azimuthal median of the numerical field with the
analytic isolated spherical field. All quantities use dimensionless
units G=M=b=1 and a0=0.05. The sampled Plummer density is truncated by
the box and repeated periodically. The test therefore combines source
truncation, periodic images, mesh error, and force interpolation.

At r=8b, with L=32b and cell width 0.25b, the QUMOND inward force is
5.36% below the isolated analytic value. Halving the cell width at the
same box size gives a 5.35% deficit. Doubling the box at fixed cell
width reduces the deficit to 0.615%. At r=b the corresponding QUMOND
force deficits are 1.42%, 0.352%, and 1.39%. The different trends show
why a spatial-resolution comparison at one box size does not bound
finite-box bias. `rings.csv` contains the four radii, both gravitational
fields, fractional force and speed errors, enclosed sampled mass, and
azimuthal variation for all cases.

The comparison supplies an independent analytic benchmark for a
spherically symmetric source. It does not give a numerical error bound
for any actual disc, an isolated-disc QUMOND solution, or a validation
of lagRamses AMR boundaries. The field is not an algebraic approximation
for the tested periodic distribution. The numerical solver obtains the
QUMOND field by computing the phantom source and solving Poisson again.
No observations, galaxy data, snapshots, or backups enter this test.

`artifacts.sha256` verifies the original Grammar run layout, including
the two source files and the `products` directory. The original run is
under `/gpfs/kjhan/RAR_QUMOND/analysis/rar_p1_plummer_1767437`. The
compact archive retains the generated table, summary, job, and logs.
