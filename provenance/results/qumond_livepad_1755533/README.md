# Live evolution on extended gas meshes

Grammar 1755533 completed eight synchronized steps per case using the
same compiled d8827b5 executable as [1755254](../qumond_fresh_1755254/README.md).
Runner 94d2b1b expanded the GRAFIC L4 and L5 regions to 216 and 512
octets respectively. The second case added 1000 L6 octets by copying
each L5 gas value to all eight children. The actual top levels were 5
and 6. The common namelist cap 10 controls the sink sampling scale.
No dumps or backups were produced. This is a fixed hierarchy within each
run. The stellar sources, gas, accretion and gravity were evolved together.

At L5 the first recorded black hole appears at a=0.02009458, step 3
(one based). At L6 it first appears at a=0.02018982, step 6. The L5
position differs from the original L5 case by one L5 cell in z at birth.
The two L5 calculations differ in refinement coverage. At L6, changes
in star particle sampling and the size of the stellar selection region
also enter. The imposed counterflows make this case particularly sensitive
to the measurement scale. These synthetic epochs do not predict black hole
formation redshifts in real galaxies.

The manifests refer to /gpfs/kjhan/RAR_QUMOND/runs/qumond_livepad_1755254.
The site excerpts preserve all RAR_SINK_SITE_V1 records. Only the dense
stellar grids are logged. A passing site record tests the stellar criterion
and does not by itself imply a black hole formed.
