# Angular momentum of the gas in the initial Group 434 volume

Grammar 1775469 (287f4440) used the L8 parent gas at z = 99 and all
AMR leaves in the same 15,116 marked parent cells at two later epochs.
The first measurement omits the finer initial modes. LCDM endpoints
come from separate runs from the same inputs. The gas in this fixed
volume can enter and leave. Changes in its angular momentum include
transport through the boundary.

The table gives magnitudes in physical kpc km/s. The specific angular
momentum j is the mass-weighted mean of the cross product of position
and peculiar velocity relative to the gas centre of mass. Uniform Hubble
expansion would give zero in that cross product. The other columns
refer to two contributions that add as vectors.

| Model | Redshift | Total | Symmetric gradient | Antisymmetric gradient |
|---|---:|---:|---:|---:|
| LCDM | 99 | 6.7843 | 6.5844 | 0.45708 |
| LCDM | 85.87 | 8.5788 | 8.3012 | 0.62731 |
| LCDM | 65.58 | 13.4410 | 12.9669 | 1.09561 |
| QUMOND input | 99 | 0.008573 | 0.008583 | 0.0000221 |
| QUMOND | 85.87 | 0.23315 | 0.23506 | 0.002867 |
| QUMOND | 65.58 | 1.67687 | 1.69142 | 0.024070 |

We fit a single linear velocity field by mass-weighted least squares.
For row vectors, v = x A, with both variables centred and A obtained
by solving ⟨xᵀx⟩ A = ⟨xᵀv⟩. The residual has zero cross moment with x.
Thus the symmetric and antisymmetric parts of A reproduce j exactly
when added as vectors. Isotropic compression contributes zero. Shear
can contribute even in an irrotational flow when the mass distribution
is anisotropic. The rotational part of this global fit does not measure
a disc rotation curve or local vorticity. A large total j alone gives
no evidence for centrifugal support.

The analysis recovered the expected vectors in rigid rotation and
symmetric flow tests with displaced origins and bulk velocities. Gas
mass, bulk velocity and RMS about the bulk agreed with the independent
[thermal analysis](../g434_fullphysics_pair_1767891/README.md).
Using parent cell centres for the lever arms changed the j vector by
less than 0.018% of its magnitude across four snapshots. This check
leaves the evolved velocity fields intact and does not establish force
convergence. Initial velocities and backgrounds differ. The resulting
amplitude ratios cannot isolate a change in gravity.

Run sha256sum -c artifacts.sha256 here. The input manifest refers to
/gpfs/kjhan/RAR_QUMOND/analysis/g434_angular_1775469.
