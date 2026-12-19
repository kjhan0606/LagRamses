# Three-step restart from a trace-metal checkpoint

The continuous trajectory belongs to 1791776. Its first attempt to
restart ended at startup with error 192. The [reader fix](../peak_qmpi_build_1791780/)
allowed 1791784 to read the existing step 197 file with the same
four ranks and stellar model, then advance to step 200. The run
used the original IC files, tables, source settings and step size.
The uninterrupted output and original checkpoint were read only.
The original run's input manifest and log digests are bound by
prior.sha256. The table floor is experimental and off by default.
The test does not establish a transition criterion between stellar
populations.
