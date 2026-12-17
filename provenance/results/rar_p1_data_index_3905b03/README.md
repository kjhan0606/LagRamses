# Paper I research data index

This index describes the MNRAS working manuscript at Overleaf revision
`3905b036e0d223c3661f549618614b05dec63cbf`. `manifest.json` records the
SHA-256 of the manuscript and bibliography, the 69 distinct linked
sources, and the scope of link checks. The manuscript source and PDF are
not redistributed in this public index. The index is not a tagged
release, a DOI, or an approved journal submission.

[Source-link inventory](source-index.md) preserves all URLs cited in the
working draft at that revision. The 65 LagRamses paths at pinned commits
were verified to exist in the local Git object database. External sites,
remote availability, dataset licences, and a full replay from original
observational cubes were not independently verified by this index.

The [core reproduction archive](../rar_p1_review_1760959/) rebuilds the
eight quantitative result tables and four earlier figure products from
archived ring-level inputs, and recomputes NGC 7793 fields on four
periodic grids. The archive is not a complete end-to-end data-cube
reduction. The [DDO 52 fixed-geometry fit](../ddo52_hi_refit_1746289/)
contains the actual [3DBarolo parameter file](../ddo52_hi_refit_1746289/products/natural.par),
its [cube metadata](../ddo52_hi_refit_1746289/products/cube_input.json),
[input hashes](../ddo52_hi_refit_1746289/inputs.sha256), and the fit
outputs. File-system paths in the parameter file are from the original
run and must be changed to the local input and output paths for replay.
The BBarolo binary is identified by hash but not redistributed there.
The [four mock input parameter files](../ddo52_field_pair_1764782/pair/)
and [frozen mock seed split and scorer](../ddo52_natural_score_1765015/)
are archived separately.

The index includes the later DDO 52 periodic-box and external-field
calculations and the isolated spherical benchmark. The finite periodic
box comparisons do not establish an isolated-disc or AMR error bound.
No statement here implies that the paper discriminates the two gravity
models observationally or that the candidate-galaxy velocity tests have
been unblinded.
