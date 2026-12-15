# First live primordial return

Grammar 1752310 built the CPU-only --popiii variant of 5b734d1 in
a private source tree. The generator checks the original Table 8
checksum before emitting private compiled arrays. See the
[assumptions and data citations](../rar_popiii_1752130/README.md).
The compile-time branch applies only to birth Z exactly zero. It
requires fresh adaptive RAR runs, SNII and all tracked species.
The energy input assumes full thermal coupling of the asymptotic
kinetic energy. The stellar bulk velocity supplies advective
momentum and additional bulk energy. This choice is uncalibrated.

Job 1752369 ran with one core, 8 GiB and a 15-minute limit.
The actual decks in /gpfs/kjhan/RAR_QUMOND/runs/g434_popiii_1752369/
were low/allow/effective.nml, low/block/effective.nml,
zero/allow/effective.nml, zero/block/effective.nml and
missing/allow/effective.nml. The missing/block template was unused.
Each matched the corresponding 1752004 deck. At z=49 this synthetic
CDM and gas problem uses L3–4 inputs, L5 cap, cooling and stellar
feedback, without black holes, AGN, dust or radiation transport.
With nstepmax=2, noutput=1, aout=1.1, tout=1e100 and both periodic
intervals 1000000000 there were no scheduled or actual dumps or
backups. Initial free space was 192299124391936 bytes.

The zero-Z population produced 75 births. All 38 first-step stars
deposited ejecta at a stellar age of 9.444889 Myr. The independent
Python integration at each logged stellar age matched the thermal
energy after bulk subtraction, gas mass, total metals, each of 11
elements, living mass and inferred retained mass to a maximum relative
difference of 1.64e-12. The active and blocked baryon sums differed
by less than 6e-16 code units. The stellar age and integrated second
cooling interval (9.444816 Myr) differ by about 73 years. This test
does not assert identical clocks. A separate Fortran split-interval
test through 1 Gyr gave a maximum relative difference of 4.45e-16.

Low-Z birth and transfer records matched 1752049 exactly. Missing
metal input still gave the intended error 53 before deposition.
The branch does not admit 0 < Z < 1e-11. This trial covers one
feedback interval, without a calibrated IMF transition or resolved
galaxy formation. Do not apply the restricted IMF to a whole galaxy.
