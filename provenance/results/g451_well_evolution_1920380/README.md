# Change in the energy of gas near the G451 density maxima

The [first comparison](../g451_well_resolution_1920312/) requires
gas confinement in two apertures before it counts a candidate. To
understand a change in that count, we must also follow peaks that
fail the criterion. The [energy calculation](../../tools/g451_well_evolution.py)
therefore starts with all measured density maxima. It uses both
resolutions at both scheduled epochs. Missing coverage and ambiguous
matches give no measurement. Each site must match along both paths
through time and resolution. We make no inference about an individual
gas parcel. The primary candidate list in `wells.json` is unchanged.

## Specific energy at the centre

Both local potentials vanish at the peak. Let B be the smaller of
the two potential barriers to the aperture boundary, h the specific
enthalpy and K the specific kinetic energy including unresolved
velocity dispersion. For each matched peak the measured change in
the central energy margin is

\[
  M_2-M_1 = (B_2-B_1) + (h_1-h_2) + (K_1-K_2),\qquad M=B-h-K.
\]

We check the sum against the original central margins. Positive M
passes the central test. Gas confinement also requires a nearby
minimum and sufficient connected gas mass. A positive change can
leave M negative. The report gives each signed term in squared
kilometres per squared second at half-widths of 8 and 12 level-12
cells. We report an increase or decrease only when the direction
agrees at both radii and resolutions. These comoving apertures grow
in proper size between the two outputs. The comparison includes
this geometric change. The stored ΛCDM potential may lag the gas.

## Execution

Grammar accepted [job 1920380](registration.txt) at 22:18:47 KST
on 1 January 2027. It waits for successful completion of the
[registration and initial analysis](upstream.psv), jobs 1919919
and 1920312. The stored script matched the committed version in
revision `0df20ccc3a7c87e5e686ad6c439338e7afcdbc8f`. The
[registration script](../../tools/g451_well_register.sbatch)
uses one CPU, 1 GiB and five minutes. A partial restart leads to
a new registration dependency, never to a gas measurement. A
resource review suspends the sequence. Only the final comparison
of four verified outputs can release the
[z71 measurement](../../tools/g451_well_resolution.sbatch).
It requests two CPUs and 20 GiB for up to one hour and writes
compact tables without simulation snapshots or backups. The
registration does not control the integrations.

The [22 software tests](tests.log) include tracking peaks that
remain unconfined, contradictory aperture trends and mismatched
registration records. The two synthetic input catalogues also
passed the command-line test. No measured changes from the
matched zooms were available at registration.
