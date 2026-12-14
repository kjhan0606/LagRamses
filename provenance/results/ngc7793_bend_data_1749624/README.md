# NGC 7793 observational pilot

Grammar 1749624, revision in revision.txt. Verify with sha256sum -c artifacts.sha256.
The nested baryonic acceleration cuts select 3 contrasts on 11 rings at
0.03 dex and 6 contrasts on 12 rings at 0.05 dex, with ranks 3 and 5.
The sample has 72 single-tracer candidates among 167 eligible pairs.

Minimum model distances over the continuous NFW domain, rounded to 4 decimals.
Each entry lists the numerical lower and upper estimates. The exponential
case assumes a 1 kpc correlation length. See ../../rar_zoom_equal_gbar.md.

|Cut (dex)|Anchor|Errors|Full|Free scale|Bends|
|---|---|---|---|---|---|
|0.03|THINGS|Diagonal|2.5188 to 2.5443|1.2647 to 1.2654|0.0185 to 0.0189|
|0.03|PHANGS|Diagonal|1.9903 to 2.0170|1.2379 to 1.2385|0.0248 to 0.0251|
|0.03|THINGS|Exponential|1.4110 to 1.4207|0.8861 to 0.8867|0.0366 to 0.0372|
|0.03|PHANGS|Exponential|1.2025 to 1.2130|0.8657 to 0.8663|0.0472 to 0.0479|

Both cuts and both error scenarios give bend distances below 0.066.
Profiling a speed scale still retains more separation than the bends.
The distances compare model predictions under assumed errors. No
observational preference or independent validation follows.
