# Two-interval FDM density-convention comparison

Grammar job 1764826 integrated coordinate-count densities at redshift
99 on the same periodic 32³ mesh as the synchronous convention in
1764758. The models used the same executable, Newtonian velocity
fields, adiabatic gas and axion mass of 10⁻²² eV. The initial state
and both subsequent snapshots had identical scale factors and times
in the two runs. The scale factors were about 0.01000, 0.01108 and
0.01228. Only the density convention differed.

The coordinate-count calculation wrote all three snapshots. Its first
verifier compared the integer key for the grid level with the string
key read from stored JSON. Grammar 1764827 normalized the key types,
checked the original input and snapshot hashes, and audited the existing
files. The new job wrote no simulation snapshots or backups.

At the first and second force solves the density convention changes the
force by 3.816 × 10⁻⁴ and 3.487 × 10⁻⁴ of the synchronous force in L2,
respectively. The second relative change is 91.4 per cent of the first.
Solving the discrete Poisson equation independently from each density
difference reproduces the measured force shifts within 1.66 × 10⁻¹⁰
relative to the synchronous force. The first signed transfer comparison
resolves the shift for the (1, 0, 0) mode against its predefined budget.
The two higher modes remain below that particular budget. The report
gives measured Fourier coefficients and separately reconstructed gas
and wave contributions at both force solves.

The comparison measures the response to changing densities at fixed
velocities. A simulation with chosen variables must supply all species
in the same physical convention. The comparison leaves the gauge
interpretation of the nonlinear inputs and resolved galactic rotation
curves open.
