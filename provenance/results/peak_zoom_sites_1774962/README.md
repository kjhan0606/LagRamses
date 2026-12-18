# Diagnostic centres for the 100 Mpc/h seed-zero parent

Grammar 1774962 used only z = 99 inputs. Q peaks, LCDM peaks and random
controls remain separate samples. P marks a positive gas contrast rate
in a translating Gaussian aperture and M a negative one. The first sign
uses the Q input and the second uses LCDM. Positions are zero-based xyz
indices. Box fractions refer to cell centres in the original unshifted
parent. Both GRAFIC headers give the same origin, spacing and epoch.
Sequential and direct reads agree at all six pilot centres.

Within each occupied class we sorted by the SHA-256 digest of the ASCII
string parent1772889:group:x,y,z with decimal coordinates. The pilot
takes the first row of each peak class. This choice samples both signs
without seeing later evolution. The six rows have unequal representation
and should never be pooled for a population estimate. Use the full
catalogue for class counts and keep failures to form a galaxy visible.

The centres are initial diagnostic positions. They do not identify
matched haloes or define production refinement masks. A fixed-site
change is also distinct from the rate in a moving aperture. Later
selection needs a common Lagrangian region and resolution tests.

Verify with `sha256sum -c artifacts.sha256`. The source files for
inputs.sha256 are in /gpfs/kjhan/RAR_QUMOND/analysis/peak_zoom_sites_1774962.
