# First trace-metal lookup experiment

Grammar 1791767 rebuilt the four-rank experiment from 59b41499 with
the same CPU, HDF5 and thermal feedback configuration as 1791726.
Both epoch tests passed. The optional environment switch affects
the abundance used to evaluate the enriched tables. The extension
to the saved source vector identifies the switch and its lower bound.
This tests numerical continuity on restart. It does not define a
physical metallicity threshold for the first enriched populations.
See the [review](../peak_qmpi_lowz_fable_20261220/).
