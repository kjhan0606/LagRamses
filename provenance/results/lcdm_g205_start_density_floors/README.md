# Group 205 gas density at two starting redshifts

The three Grammar readers used the same binary, namelist and four MPI ranks. At the final initialization pass, 19 level-11 leaves reached the gas density floor for the start at redshift 49. Both starts at redshift 99 had zero floored leaves across levels 8–11. The floor equals 10% of the background baryon density. [High-wavenumber transfer comparison](high_k.json) · [Original transfer comparison](original_transfer.json)

| Starting redshift | Grammar job | Minimum pre-floor level-11 gas density divided by background baryon density | Floored leaves |
| ---: | ---: | ---: | ---: |
| 49 | 1290049 | −0.01268 | 19 |
| 99 | 1290132 | 0.55908 | 0 |
| 99 | 1290755 | 0.56384 | 0 |

The log at redshift 49 supplies the minimum density and number of affected leaves. Applying the largest possible correction to all 19 leaves gives an upper bound of $7.87\times10^4\,M_\odot$ on directly added gas mass. The redshift-99 readers added zero mass through this floor. Starting epoch and initial transfer inputs both change between the archived realizations. The calculation measures reader initialization and does not follow later perturbation growth. Group 434 will compare a larger refinement region with the same five white-noise fields and consistent transfer sampling at both epochs.

The [comparison script](../../tools/lcdm_compare_start_density_floors.py) checks the effective namelist, executable, reader logs and recorded epochs. It accepts the Group 205 logs with `--max-level 11 --allow-legacy`. The default compares all five Group 434 levels and requires per-cell-sum diagnostics so the reports can give the measured correction.
