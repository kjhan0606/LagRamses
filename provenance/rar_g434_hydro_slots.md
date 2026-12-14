# Group 434 gas and tracer layout at redshift 99

The [reader](tools/lcdm_g434_l12_density_reader.sbatch) runs a
[preflight](tools/lcdm_g434_metal_layout.py) against the effective
namelist and all five staged IC directories before launching the solver.
The input manifest covers scalar_layout.json. The separate runtime log
and mass audits still apply. The parser accepts the runner's generated
one-assignment-per-line format. The layout assumes three dimensions,
NENER=0, NVAR=18 and no additional energy, dust or radiation fields.

| Configuration | Metal | Reserved elements | Explicit primordial H, He | Mask |
| --- | --- | --- | --- | --- |
| Reader 1746923 | off | none | none | 6 |
| Metal reader | 6 | 7–17 | none | 18 |
| Primordial reader | 6 | 7–17 | 7, 8 | 18 |

The passive GRAFIC index is the hydro index minus five. For the metal
variants the mask in pvar_00013 links to the original pvar_00001, a
verified copy of refmap. The reader reserves space for eleven elements.
The legacy reader has no active stellar yield channels. The primordial
files alone supply no stellar metal production.

In d6a7f13, patch/lagRamses/read_hydro_params.f90 lines 747–757 advance
ichem by one for delayed cooling and by one for virial star formation.
Either option puts element eleven in slot 18. The test ichem+10 > nvar
allows equality and cannot protect a separate zoom mask. A future model
using either option must reallocate the mask and remap every shifted
initial field and inventory index. One extra slot requires at least 19
variables and both require at least 20 with the same remaining fields.

The fixed GRAFIC mesh requires ivar_refine=0. The spatial star formation
cut in patch/lagRamses/star_formation.kjhan.f90 runs only for a positive
ivar_refine. Preserving a passive mask does not activate the cut. A live
zoom needs a separate refinement and source-selection design, including
an explicit sink seeding region and a check for contamination outside the
high-resolution region. The linked stellar, sink and feedback objects
in rar_cooling_level_d6a7f13 do not establish active star formation,
enrichment or AGN feedback in the initialization jobs.
