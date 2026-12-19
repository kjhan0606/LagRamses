# Read the saved source history after restoring the header

Grammar 1791776 finished its continuous trajectory with 1791767.
The attempted continuation returned startup error 192 before opening
the file. The main program calls phase0_initialize before adaptive_loop
restores the header. The early check therefore saw unset flags.

Grammar 1791780 uses 0341f5a3. The startup check tests the requested
configuration and HDF5 format. The HDF5 reader checks the restored
flags, clock sequence, generation and source mode before accepting
the stellar model. Each deposition also checks the live endpoint.
The original output files from the continuous branch serve as the
reference for this reader correction. There is no change to the
stellar yield calculation.
