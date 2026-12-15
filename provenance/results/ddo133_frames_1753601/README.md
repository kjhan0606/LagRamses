# DDO 133 local force and choice of acceleration origin

Grammar job 1753601 ran at [revision eb36987](https://github.com/kjhan0606/LagRamses/tree/eb36987bb0d9dd80f5aea2a55f12b7f2c150d858).
The [mean force comparison](../ddo133_response_1753579/README.md)
motivated a check of the local proxy after the first sign changes
appeared. The analysis still used no observed velocities.

At each emitting point we tested three prescriptions for the
inward acceleration before taking the square root of radius times
acceleration.

- **raw** uses the original field. The code reproduced the
  [archived local speeds](../ddo133_velocity_1753559/README.md).
- **relative** subtracts the Cartesian acceleration at the adopted
  centre. A spherical halo contributes zero at the centre by symmetry.
- **even** averages the two inward components at opposite positions
  before taking the square root. The operation cancels a constant
  acceleration and removes all odd angular modes of the radial force.

A nonpositive squared speed at any contributing pixel invalidated
the whole curve for the prescribed beam. We used all three M/L
values with a halo assignment at each mass. Each of 48 sources
has nine matched halo assignments. The sign refers to QUMOND minus
halo for the 110, 143, and 165 arcsec bend. Counts across three
meshes and three local prescriptions require the same pair at
every step. Neither sign gives an ordering of measured speeds.

| Beam | Halo | Eligible of 432 | Always positive | Always negative | Sign varies |
| --- | --- | ---: | ---: | ---: | ---: |
| Robust | NFW | 432 | 432 | 0 | 0 |
| Robust | DC14 | 432 | 373 | 43 | 16 |
| Natural | NFW | 324 | 324 | 0 | 0 |
| Natural | DC14 | 324 | 294 | 16 | 14 |

For the natural beam on the fine mesh, 12 of 48 source choices
gave a nonpositive local inward force at some QUMOND emitters
after centre subtraction. The 12 sources all use the Iorio centre.
The missing 108 pairs per halo family carry no sign. All 16
consistently negative DC14 pairs use the Iorio centre. Eight have
M/L 0.5 and eight have M/L 0.7. The counts are conditional on
the sampled maps, halo grid, and positive force criterion.
An asymmetric force field cannot by itself predict the gas flow.
The local proxy omits tangential forces and pressure gradients.

[signs.csv](products/signs.csv) compares each prescription with
the original field for pairs valid under both choices. [stable.csv](products/stable.csv)
uses all three meshes. [support.csv](products/support.csv) reports
invalid samples. The array in [bends.npz](products/bends.npz) has
axes [source](../ddo133_response_1753579/products/sources.csv),
mesh (base, wide, fine), beam (point, robust, natural, extra),
prescription (raw, relative, even), and model in the order of
[profiles.csv](../ddo133_velocity_1753559/0/products/profiles.csv).
