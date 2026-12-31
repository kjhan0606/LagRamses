# The first stellar births in the G451 zoom simulations

The continuation from $z=39$ to $z=29$ now audits the particle populations in both models. It matches new stellar IDs and birth masses in the MPI logs to the HDF5 snapshots. The paired analysis also reports how much mass the stars formed, returned to the gas, and held at the final snapshot. Each budget covers the entire simulation volume. The checks record the sink IDs and associated cloud particles if black holes form.

The starting snapshot must precede stellar birth and black hole seeding. The original ΛCDM text header can label all dark matter particles as clouds. The audit accepts that specific pattern only when the HDF5 species array shows the expected dark matter count and no other population. It requires exact species counts in the new snapshot.

Grammar job 1910505 tested the ΛCDM (8 to 32 ranks) and QUMOND (64 ranks) restart layouts with synthetic particles. It matched a known birth and stellar mass return in each model and rejected missing birth records, an altered legacy text header and evidence of previous sink seeding. The test also checked the recovered parameter files and the dependencies of the follow-up jobs. The synthetic particles provide no measurement of when G451 forms stars.

The new controller, 1910517, waits for the mass census and the first paired $z=39$ analysis. Only the pending controller 1910334 was replaced. The ΛCDM and QUMOND integrations 1804895 and 1910324 continued through the change. Job 1910512 was an unused submission that did not pass the scheduler hold check.
