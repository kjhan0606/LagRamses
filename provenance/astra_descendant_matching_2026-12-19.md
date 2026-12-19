# Descendant matching for the paired cosmological zoom

The l_PP position was selected from ΛCDM peaks after requiring positive
initial convergence in both models. It is a selected fixed-volume pilot,
not an unbiased galaxy sample. The two calibrated inputs have the same
primordial realization but different transfer functions and expansion
histories. Their gas ranks differ even before evolution; see
`results/peak_ic_overlap_1782500` and `1782509`. Do not move the target
after inspecting these results or assert that the two runs form the same
galaxy merely because they use the same seed and coordinates.

## What the present runs can trace

The QUMOND run 1782177 uses the 1776581 build. Its initial scalar slots
contain an initial-level refinement tag and a target-region mask. A
region-weighted gas mass can be measured while that scalar is advected;
the scalar does not encode a unique initial identity for each gas parcel.
The selected build's `patch/lagRamses/poisson_commons.f90` lines 175 and
445 reject `tracer` in the composite evolving path. The corresponding
`amr/read_params.f90` requires `tracer` when `MC_tracer` is enabled.
The effective input has neither option enabled. Upstream
`pm/init_tracer.f90` and `pm/move_tracer.f90` exist, but their existence
does not demonstrate compatibility with this modified solver.

The ΛCDM branch has CDM particle identities; those are not baryon parcel
identities in the QUMOND branch. Its gas mask and the QUMOND gas mask mark
regions rather than one-to-one material elements. The current QUMOND
stellar-birth routine assigns a new particle identity and metallicity, but
does not preserve a full individual gas-origin history. The gas mask alone
therefore cannot reconstruct the initial baryonic constituents of an
eventual star or black hole, nor a bidirectional origin-mass overlap for
complete galaxies. Existing outputs still support comparisons in the same
spatial volume and separately identified objects within each run.

## Requirements for an object-level claim

1. Identify objects independently in each model at the same epoch, with a
   pre-specified stellar/cold-gas definition that does not require a CDM
   halo in the QUMOND run. Record objects with no counterpart.
2. Before a future production rerun, select a validated origin-tracking
   method. Candidate methods are mass-flux Monte Carlo tracers or a limited
   set of conservative Lagrangian-region scalar fractions. Do not remove
   the existing tracer guard merely to start a job. Test AMR fluxes, MPI
   migration, restart, star formation, stellar returns, and sink accretion
   and feedback, including a mass budget through each channel. A finite
   collection of region fractions resolves only those regions and cannot
   provide unique parcel identities.
3. Define a common initial spatial partition and report the gas-origin mass
   in each bin for each object. Initial QUMOND and ΛCDM densities differ:
   using the same coordinate label does not give each model the same bin
   mass. Specify both mass measures and the common-mass convention before
   defining two directional overlap fractions. Quantify dependence on
   partition resolution, tracer sampling, transport and feedback mixing.
   One possible coarse-bin statistic is `C = sum_i min(m_Qi, m_Li)`,
   reported as `C/sum_i m_Qi` and `C/sum_i m_Li` separately. At finite
   resolution this is a common-mass upper bound under the declared bin
   convention, not a count of identical particles. Missing gas or stellar
   origin channels must be reported rather than treated as zero overlap.
4. Predefine correspondence and ambiguity criteria and report failures;
   treat overlapping candidate histories or a missing galaxy explicitly.
   Verify high-resolution contamination, the target of at least one million
   high-resolution particles per formed galaxy where applicable, and force
   convergence over the radii used for its rotation curve.

These are requirements, not results. The current short calculations test
initialization and numerical response; they have not formed a matched pair
of resolved galaxies. The target particle count cannot be inferred from the
number of initially marked cells. A relativistically derived MOND growing
mode is also still unavailable for the present baryon-only GR seeds.
The present QUMOND fresh-sink path additionally restricts the cumulative
newborn population and sink removal; multi-sink and merger histories need
their own tested implementation before such histories can be compared.
