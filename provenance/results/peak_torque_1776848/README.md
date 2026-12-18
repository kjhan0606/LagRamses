# Gas torque at fixed positions with the two gas fields exchanged

Grammar 1776848 uses the same windows, catalogues and units as 1776840.
The two new fields ql and lq use QUMOND on the evolved ΛCDM gas and
Newtonian gravity on the QUMOND gas plus the fixed ΛCDM particle field.
Each window uses gas weights from the chosen gas field. The exchanged
configurations are instantaneous diagnostics. They never evolve.

Let D = q − l, the difference of the two original torque vectors.
Concatenate the three components across all sites in each selection.
The gravity term is G = [(ql − l) + (q − lq)] / 2. The gas term
B = [(lq − l) + (q − ql)] / 2 includes the mass weighting. The code
checks G + B = D. Shares are projections onto D divided by D dot D.
They need not be positive and they are sensitive to high torque sites.
Gravity includes the removal of the CDM force and the modified force law.

For 8192 random positions at z about 49, the gravity projection is
19.2% for s=1 and 19.5% for s=2. At s=1 it ranges from 0.009% to
38.4% depending on which gas distribution is fixed. The norm of the
difference between those two gravity terms is 43.3% of the norm of D.
The median angular offset is 10.12 degrees for fixed ΛCDM gas and
84.64 degrees for fixed QUMOND gas. In the latter case the added
CDM density belongs to a different evolution. These are descriptive
contrasts. They do not isolate a causal fraction, trace a common
Lagrangian patch or predict observable rotation speeds. Initial gas
transfer functions, background histories and grid resolution matter.
