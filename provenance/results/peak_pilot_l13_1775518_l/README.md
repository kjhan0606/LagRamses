# First LCDM step at l_PP

Grammar 1775559 ran for 6 min 59 s on eight ranks from z = 99 to
a = 0.01027429225. The six GRAFIC headers passed the baryon check.
The base grid used the FFTW direct solver. The reported L13 multigrid
errors were 5.775e−5 and 4.437e−5. The run completed with no new dump.

The full volume started with 49,953,121 CDM particles. The native
refinement buffer added 1,658,728 finest cells to the 30,114,000 marked
cells. The resulting L13 count is 31,772,728. The independent base-list
walk after the merge recovered the full count with no duplicate visits
or invalid indices. The gas and CDM fractions were 0.156513330720772
and 0.843486669243014. Neither stars nor sinks formed. See the
[sampling estimates](../peak_pilot_sampling_1775697/README.md) for
galaxy-scale limitations. The endpoint differs from the prescribed
QUMOND timestep and must not be used for a same-epoch comparison.

The old binary printed potential energy under Ekin_tot and kinetic
energy under Epop_tot on its Mtot line. Read the values in that order.
The Main step line correctly reports epot, ekin and eint. The
[format regression](../peak_energy_labels_1775715/) compiled the
old and corrected write statements with the same sample values
and checked all five legacy debug parsers. This test covers formatting
only. The full binary in this run predates the label change.
Run sha256sum -c artifacts.sha256 here.
