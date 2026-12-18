# Compact initial conditions at z = 99

Grammar 1775743 generated the paired l_PP zoom in a 100 Mpc/h box.
The refinement radius is three parent cells. Only the L8 cache matches
the earlier, wider L13 run byte for byte. Changes between those two runs
cannot be attributed solely to resolution.

For the inner 33 parent cells, job 1775762 tested 8,650,752 displaced
CDM particle centres and their cloud-in-cell stencils. All passed with
at least 11 spare layers. Its coarse-particle check found zero possible
entrants at initialization. This count describes an initial region.
Halo membership and contamination during evolution remain unknown.

Job 1775787 predicts 49,970,817 CDM particles across the box, with
31,772,728 at L14. Job 1775757 measured initial mean contrast rates
of 1.08356e-5 and 2.50466e-3 per Myr in the baryon-only and LCDM
inputs, respectively. These exceed their own parent rates by 0.029%
and 5.21%. The initial velocity fields already differ before QUMOND
acts. A matched Newtonian control is needed to isolate its effect.

See sibling directories peak_pilot_clearance_1775762,
peak_mesh_budget_1775787 and peak_pilot_l14_flux_1775757.
The local manifests cover compact records. Full IC products stay on Grammar.
