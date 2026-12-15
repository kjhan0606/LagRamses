# Paper I numerical review, 16 December 2026

The MNRAS working draft in Overleaf revision 3c4bfe6c9b86b6bbc13e519d9af35dc2eb75b1e0 covers the four pilot galaxies. The local release contains the 11-page PDF, a clean LaTeX package, a replay archive, version information, the numerical log and the table checks. The authors have yet to approve a journal submission. No manuscript was submitted.

Grammar job 1760011 ran the [compact analysis](RAR_Paper_I_replay_5c585ab6.zip) in 22 seconds with one CPU using [the recorded environment](versions.txt). The submitted script and verification code use Git revision 5c585ab63c2a34ea7715a417a5ce384f31934bfb. The job compared all four figure files byte for byte and the numerical entries in [29 rows across eight tables](trial/tables.json) against paper1.tex, including the outward rounding of interval bounds. The [log](replay.log) records the intermediate comparisons. Rebuilding the separate LaTeX source package reproduced the text and bibliography. The 178 links to internal PDF destinations resolved and 24 GitHub links matched files or directories in the referenced Git revisions. Repository path checks establish the existence of the records. They cannot guarantee public access.

## Scope of the checks

* Table 1 reads rank and fixed-halo fraction inputs, including the previously calculated upper enclosures. Table 2 repeats the distance and interval calculations. Table 3 repeats the worst-correlation bounds. The core-profile sensitivity study uses the same rings. [Profiles and intervals](../rar_core_time_1759945/) give the original benchmarks.
* Table 4 uses the archived DDO 52 radial forces for two maps and two meshes across the stellar normalizations. The replay checks 528 profiles. The original three-ring bend comparison remains separate from the later shape and mass tests.
* Tables 5 and 6 reconstruct the NGC 2403 contrasts and the means over 22 outer rings from the tabulated speeds. Table 7 and Table A1 use the seven DDO 154 radii with fixed error weights, rebuilding the model and observed residual distances.
* The comparison starts after the force solves and velocity extractions. It cannot verify raw H I fits, isolated boundaries, cosmological frequencies of haloes, or a new-galaxy test. The results remain conditional on the prescribed baryons, halo families and error models.

## Reproduction

Check `sha256sum -c source.sha256 artifacts.sha256` in the present directory. Unpack the ZIP, then run `bash rebuild.sh output` on a compute node with the recorded Python packages. The script requires a fresh output path. Rendering and binary floating-point details can depend on the environment. The separate release.sha256 applies to the author review files in the local artifacts directory.
