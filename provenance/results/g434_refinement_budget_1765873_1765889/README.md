# Group 434 gas-resolution budget at z = 94.5215

Grammar jobs 1765873 and 1765889 read the same checkpoint. The
second includes the proposed refinement cost at every occupied
level and reproduces all fields from the first. Both jobs verified
the original zoom mask and the checkpoint checksums. No simulation
snapshots were produced.

Within the initial zoom mask, 12.48 per cent of the gas mass and
volume is below four cells per gas-only Newtonian Jeans length.
The cells are 35,709 level-10 leaves and 680,417 level-11 leaves.
All level-12 leaves retain at least 5.07 cells per length. The gas
remains close to the mean baryon density. The maximum hydrogen
number density in the mask is 0.168 per cubic centimetre and no
cell reaches one per cubic centimetre.

At unchanged gas density and sound speed, the four-cell budget
would first refine 716,126 leaves. The 35,709 coarsest leaves in
the set also require eight additional child octs apiece. That is
1,001,798 new owned octs, raising the global count from 10,286,637
to 11,288,435. With the checkpoint ownership the highest rank
would hold 1,830,677 owned octs against a 2,500,032-oct capacity.
The nominal spare capacity on that rank is about 669,355 octs.
This comparison leaves out ghost grids, buffer refinements,
load changes, and solver memory. It specifies a candidate budget
for reconciling coarse coverage with the existing level-12 mesh.

In contrast, a first extra level over every leaf below an eight-
cell target in the zoom mask already needs 65,189,187 total
owned octs against 40,000,512 allocated. Eight ranks exceed
their local capacity. At the sixteen-cell target even two
additional levels leave 716,126 original leaves below the target
under the fixed-state estimate.

The Jeans length is a gas-only Newtonian pressure-balance proxy.
The estimate neither identifies the first collapsing object nor
validates fragmentation in QUMOND. A matched later checkpoint will
show whether the same budget applies as the inhomogeneities grow.
