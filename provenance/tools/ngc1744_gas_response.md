# NGC 1744 gas map sensitivity

Use one disc job and one stellar photometry job throughout. F denotes r00_t00 and C denotes r10_t00. Hold the stellar realization, physical heights, solver, box, mesh, halo, streaming cases and beam data fixed. The first letter selects the spatial distribution. The second selects the total detected gas mass including the same helium correction.

| Run | Source options | Beam transfer option |
| --- | --- | --- |
| FF | `--config r00_t00` | default |
| CC | `--config r10_t00` | `--coarse-source` |
| FC | `--config r00_t00 --mass-from r10_t00` | default |
| CF | `--config r10_t00 --mass-from r00_t00` | `--coarse-source` |

Solve the fields independently for all four inputs. The F tracer fixes positions, flux weights and the pressure gradient. The target beam is C. Each transfer CSV needs the adjacent JSON from the same run. Within a Grammar allocation, use the following argument order with fresh output paths.

```
python ngc1744_gas_response.py FF/transfer.csv CC/transfer.csv response.csv --crossed FC/transfer.csv CF/transfer.csv
```

For each signed QUMOND minus control gap D, the shape term is D(CF) − D(FF), the mass term is D(FC) − D(FF), and the interaction is D(CC) − D(FC) − D(CF) + D(FF). The three terms sum to D(CC) − D(FF). A missing prediction leaves only contrasts with complete inputs. Under equal native masses, FC should recover FF and CF should recover CC within solver precision.

The shape term includes changes in masking and recovered structure. The mass term measures sensitivity to detected flux normalization. A nonzero interaction can arise from the projection to speeds or the contrast statistic as well as gravity. The four predictions share data and supply one sensitivity comparison per row. No independent galaxy count follows from the number of maps.
