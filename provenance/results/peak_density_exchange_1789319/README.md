# Does initial gas flow predict the velocity-exchange response?

Grammar 1789319 at revision 642003ca repeated the five-branch density
comparison. All statistics shared with [1789308](../peak_density_exchange_1789308/)
agree exactly in the JSON reports. Checksums of both input and output
manifests passed in the job directory. Only small artifacts are archived.

We used the [first-order continuity prediction](../peak_density_exchange_1789308/continuity.md)
without fitting an amplitude. From the initial epoch to the paired outputs,
the baryon-only code clock advances by 0.34 and the ΛCDM clock by
0.13451114. Each model uses the duration measured in its own simulation.
An equal expansion factor does not imply equal time intervals.

The rows below use the fourth-order derivative and subtract the cube mean.
The response is the exchanged minus original gas density contrast under
one gravity law. The first three numerical columns compare the predicted
response with Qs−Q. The next compares it with Ns−N. The last two columns
compare total exchanged QUMOND amplitude with final ΛCDM gas amplitude.

| Comoving kpc/h | Predicted / measured response | Response correlation | Q relative error | N relative error | Predicted Qs/L | Measured Qs/L |
|---:|---:|---:|---:|---:|---:|---:|
|24.41|0.99592|0.99750|7.07%|7.06%|0.024166|0.024266|
|48.83|0.99701|0.99930|3.74%|3.74%|0.024204|0.024277|
|97.66|0.99728|0.99980|2.00%|2.00%|0.024165|0.024232|

The second-order derivative gives Q response errors of 7.51%, 3.92%
and 2.10%. Removing linear gradients gives fourth-order errors of
7.38%, 3.98% and 2.20%. The same prediction for the native ΛCDM
change has errors of 21.73%, 9.70% and 3.95% after mean subtraction.
The error norm depends on the pattern as well as the overall amplitude.

The imposed velocity predicts the strong spatial correspondence and
small amplitude of Qs at this early epoch under either gravity law.
The induced pattern cannot serve as evidence for a distinct QUMOND
signature. No physical growing mode, late-time halo or RAR constraint
can be inferred from this exchange. Any later comparison should follow
the unmodified branches and keep the same-input gravity control separate.
