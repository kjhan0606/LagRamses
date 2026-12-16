# BIMOND force sum with endpoint currents held fixed

Grammar job 1764167 runs the lagCAMB coupled basis at wavenumbers
5 and 10, then replays the two modes on a single native (16^3)
mesh. The analysis uses lagCAMB revision
`a3e7c504d5ad9eb402886d6301ae81473836bce0` and the lagRamses
chart projection at `085332c0a89ee876ac6956699d493600c5c41923`.
The compiled cell and face fields and the linear particle CIC
projections match the producer endpoint rows.

For each of two later epochs and each sign of the rational
interaction, we hold the endpoint counts and coordinate drifts
of ordinary and twin dust fixed. We set the initial radiation
coordinate and rate, and the initial relative volume and rate,
to zero. The part of the force-sum row independent of those
constraints is 4.19 to 28.89 per cent of the row norm across all
eight cases in the adopted basis. The CIC projection agrees with
the producer's force response to within 5.2e-15 in relative terms.

The result exposes a closure problem for the instantaneous
two-density input of the static rational force solver. On the tested
linear histories, fixing even the two dust currents and the specified
initial radiation and volume variables leaves a freedom in the
relativistic summed acceleration. These directions span a diagnostic
basis that may contain unstable modes. The result neither supplies
physical cosmological transfer functions nor rules out a different
BIMOND action or an independently selected stable primordial subspace.

The source and output hashes are retained here. The full
`two_scales.json`, both basis histories, and the native projection
library remain in the Grammar analysis directory. The job produced
no simulation snapshots.
