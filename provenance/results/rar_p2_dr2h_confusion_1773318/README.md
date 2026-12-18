# Projected H I support before velocity analysis

Grammar 1773301 downloaded only the two-dimensional channel-count map of
the previously excluded source J130314-172514 near DDO 161. It stopped
when two maps differed by up to 0.224 pixel in projection. Job 1773318
verified the file digest and used sky coordinates without resampling.
For each source the footprint comprises all pixels with positive count.
The clearance column subtracts the two largest centre-to-corner distances
from the minimum pixel-centre separation. A negative value alone does
not prove intersection. The 12 arcsec proximity counts use a nominal
beam width and count correlated pixels.

The J131114+032353 and J131122+032431 masks have a minimum pixel-centre
separation of 15.23 arcsec despite overlapping bounding circles. Neither
has selected pixels within 12 arcsec of the other. They remain a close
pair requiring assessment of companions and beam response.

J130311-172230 and J130323-172339 are separated from one another but each
projects onto the J130314-172514 mask. The nearest centres differ by only
0.43 arcsec on two-arcsec grids. Respectively 4202/7114 and 247/1148 of
their pixels lie within 12 arcsec of a selected neighbour pixel. Hold both
out of the independent primary analysis pending a source-separation test.
Keep them in the imaging fits and report their status. Count maps contain
no spectral identities. Projection alone cannot establish blending in a
given channel, an interaction or a repeated galaxy. No rotation data were
used. The other targets still require the remaining eligibility checks.
