# LVHIS source selection before opening kinematics

The [ATNF survey page](https://www.atnf.csiro.au/research/LVHIS/) contains 87 position markers. Retain the first 82 for comparison with [Koribalski et al. Table 6](https://arxiv.org/pdf/1904.09648). The final five are outside this screen. Extract the coordinates without storing the popup descriptions.

~~~sh
(echo 'id,ra,dec,name'
 curl -fsSL https://www.atnf.csiro.au/research/LVHIS/ | sed -nE "s/^.*var marker([0-9]+) = A.marker\\(([^,]+), ([^,]+), .*popupTitle: '([^']+)'.*$/\\1,\\2,\\3,\\4/p") > positions.csv
python3 /path/to/provenance/tools/lvhis_extract.py /path/to/1904.09648.pdf
~~~

The extractor checks the PDF digest, reverses the table order for NGC 247 and NGC 300 to match the webpage, checks every identifier and keeps the H I radius and inclination. M 83 is NGC 5236. Rows without an inclination receive no geometric estimate. The radius refers to the projected semimajor axis of the H I ellipse at one solar mass per square parsec. It does not guarantee a filled disc.

For a conservative disc-plane spacing s at least Bmaj/cos(i), a first radius at least s and a third radius no farther than RHI imply Bmaj ≤ RHI cos(i)/3. The bound describes feasibility within this chosen aperture. Checking a specific map requires its measured beam, angular mask and both centres. The actual footprint may extend beyond RHI.

The [screen](../../tools/lvhis.py) uses a 120 arcsec coordinate cut against [SPARC and LITTLE THINGS](../rar_feature_sample_20261203/centres.csv) and both [MHONGOOSE origins](../mhongoose_centres/geometry.csv). Count [S4G neighbours](../mhongoose_w1_inputs/README.md) separately at the same radius. A review flag requires geometry, no previous position match and exactly one S4G neighbour. A coordinate cut can miss aliases in large discs and can exclude real companions. Check other project use, counterpart identity, interactions, inclination and independent centres before designating held-out objects. The beam ranking uses no velocity measurements or gravity fits.
