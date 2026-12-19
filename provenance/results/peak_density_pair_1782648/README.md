# Matched gas contrast in the two pilot cosmologies

Grammar 1782648 compared the baryon-only GR seed evolved with QUMOND
and the CDM plus gas seed evolved with Newtonian gravity. Four pilot
snapshots reached a = 0.01007596192292711 after starting at z = 99.
QUMOND took eight steps to that output and LCDM took nine. The runs
match in expansion factor and comoving position. They differ in cosmic
time, matter content and initial gas fields. No recorded pre-cooling
negative-energy alert was found at the monitored stages.

We used the same tagged cube as [the density response test](../peak_density_resolution_1782616/).
For each model, G is the final standard deviation of block-averaged gas
contrast divided by its initial value. The table gives 100 (G − 1) after
subtracting the cube mean. The last two columns measure the sensitivity
of the change field to resolution, ||change13 − change14|| / ||change14||.

| Side in comoving kpc/h | Q13 % | Q14 % | LCDM13 % | LCDM14 % | Q sensitivity | LCDM sensitivity |
|---:|---:|---:|---:|---:|---:|---:|
|24.41|0.7736|0.7735|0.7787|0.9396|0.132%|29.35%|
|48.83|0.7736|0.7735|0.9845|1.0313|0.068%|13.66%|
|97.66|0.7736|0.7735|1.0490|1.0628|0.047%|5.37%|

At 24.41 kpc/h, the initial Q/LCDM standard deviation ratio was
0.00021949. The final-to-initial ratio of this quantity was 0.999949
on L13 and 0.998354 on L14. Both runs preserve a large initial disparity.
After subtracting a linear spatial trend the relative growth is 1.000296
on L13 and 0.998565 on L14. The ordering therefore depends on resolution
at this scale. At both larger scales, the relative growth stays below one
at both resolutions with either projection. These are correlated blocks
inside one pilot region. This test cannot predict the ordering at late times.

For the step-160 comparison, Grammar 1782654 uses revision 09596bca and
waits for the two pre-cooling audits 1780238 and 1780239. These audits
depend on the L14 and L13 LCDM runs 1779077 and 1779078 respectively.
The analysis checks the expansion factor and active L13/L14 coverage again
and reads the step-160 QUMOND checkpoint from the restarted L14 run.
It requires no new simulation outputs. The calibrated pair runs separately.
