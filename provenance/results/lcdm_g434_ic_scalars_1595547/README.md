# Group 434 gas scalars and refinement mask

Grammar job 1595547 completed with exit code 0 in seven seconds at source revision `a39108ef4b2283662d3c4a82d142ac5d903fc176`. It reproduced the gas contrast minima and raw cell counts from [job 1594575](../lcdm_g434_multifluid_l12_1594575/README.md) and measured the overlap with the same-level GRAFIC refinement indicator. [Per-level counts](summary.json) · [Input manifest](selected_inputs.sha256)

| Level | Minimum gas contrast | Cells with contrast at or below −1 | Of these, cells with refinement indicator 1 |
| ---: | ---: | ---: | ---: |
| 8 | −0.73817 | 0 | 0 |
| 9 | −0.75666 | 0 | 0 |
| 10 | −0.91351 | 0 | 0 |
| 11 | −1.10175 | 1 | 1 |
| 12 | −1.39942 | 88 | 33 |

These counts describe raw rectangular arrays, including padding. The same-level indicator does not specify which cells the RAMSES hydro reader brings onto the final AMR hierarchy. The density floor also acts on positive densities below its threshold, so the number of floored leaf cells may exceed the count of nonpositive cells. [The completed AMR check](../lcdm_g434_density_reader_1595548/README.md) found four floored initial leaves at level 11 and 262 at level 12.
