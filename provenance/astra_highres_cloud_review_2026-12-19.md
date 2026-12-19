# Astra review: refinement and native-particle kernels in a galaxy zoom

The current calibrated QUMOND initial checkpoint has `nlevelmax=14`,
initial particle level 14, and no particles or sinks. It is an early-time
test. At z=0, one L14 cell in the 100 Mpc/h box with h=0.6736 spans
about 9.06 proper kpc. The current native star and sink top-hat widths are
both 2^-13 of the box, or about 18.1 proper kpc at z=0. This is the side
length of the deposited cube, not a measured gravitational force
resolution. These settings do not support claims about inner galaxy
rotation curves, RAR residuals, or black-hole accretion convergence.

## Coupled level and history choices

With cooling, `q_refine_holdback=.true.`, `nlevel_collapse=0`, and an
initial particle level of 14, the source code admits the L14-to-L15 split
without this particular holdback. For a parent level `l > 14` and requested
cap `L`, it permits ordinary refinement only when
`a >= 4^(1/3) * 2^(l-L)`. Additional flags, buffers, mesh capacity and
the actual state still control whether a split occurs. For example:

| Split | Cap L21: earliest a | Cap L22: earliest a |
| --- | ---: | ---: |
| L15 to L16 | 0.024803 | 0.012402 |
| L19 to L20 | 0.396850 | 0.198425 |
| L20 to L21 | 0.793701 | 0.396850 |
| L21 to L22 | Not available | 0.793701 |

Thus an L21 versus L22 comparison with different caps from the beginning
also changes the history of lower levels. Astra recommends a common cap,
identical cooling and source histories, and a separately controlled
effective refinement ceiling from a common checkpoint. `rar_disc_level`
adds refinement flags rather than imposing a ceiling, so it alone cannot
guarantee that a nominal L21 branch has no L22 cells. Verify actual leaf
coverage and all other flags. Positive `m_refine` values are required for
every parent level in the QUMOND composite stellar-regrid path; extending
the existing six-entry L14 array without specifying the added levels will
be rejected. A common cap also requires audited subcycling, buffer, memory
and source-support settings. None of these results proves force convergence.

## Existing sink and kernel barriers

The QUMOND restart path rejects an increase in `nlevelmax` when sinks are
present. The Bondi prescription clamps a radius using `dx_min`, which
depends on that requested cap; changing it would change the source model.
Keep the cap fixed, or restart before the first sink and evolve afresh.
Do not remove the guard without a separate physical transition and budget
validation.

The current QUMOND native source distributes each star or physical sink
over a fixed-width top-hat and interpolates the force back from its overlap
weights. Its deposition rejects any overlapping leaf wider than the cloud.
An L14-width cube over a fully refined L22 region spans roughly 512 cells
per dimension; a narrow L22 cloud can instead overlap a coarser leaf and
stop the run. Grid refinement, cloud width, particle motion and birth
eligibility therefore need a joint design. The current ΛCDM particle
assignment uses a different kernel; a controlled model comparison must
also assess this asymmetry.

The cloud widths are read from runtime environment variables. The examined
mode-63 and mode-127 HDF5 checkpoint headers do not store them and the
current source-mode restart check does not compare them. The existing
1782177 and 1782448 logs both report width `1.220703125e-4` for star and
sink sources, so this specific restart preserved the reported values.
Future continuation must also verify its parent manifest, actual logged
values, binary, inputs, output scale and environment before launch. A
schema-backed restart guard has since passed a small four-rank one-node
test, including changed-width rejection and a verified empty legacy import;
see [1782902](results/astra_cloud_identity_1782902/README.md). The running
jobs still use earlier pinned binaries and do not contain this guard.
The Fortran check trusts a fixed launcher to verify legacy snapshot hashes
and logs. Multi-node, threaded and malformed-metadata cases remain untested.

Before running a fine galaxy zoom, select the target from evolved, qualified
objects and specify a common kernel policy and width history in physical
units. Astra recommends covering the current and next-step particle support
before drift and ensuring candidate star and sink support before any gas
debit. The small periodic 2:1 AMR test must exercise births, motion across
coarse-fine and rank boundaries, deposition/interpolation, restart and
ledger conservation. This is a design requirement, not a completed result.
