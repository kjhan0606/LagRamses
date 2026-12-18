# Discrete curl depends on the force operator

We repeated the [L14 diagnostic](../peak_zoom_curl_1777488/) with
both centred derivatives. The ΛCDM run uses gradient_phi at
[force_fine.kjhan.f90](../../../patch/cuRamses/force_fine.kjhan.f90)
with weights 2/3 and −1/12 for the first and second neighbour
differences. On a uniform interior stencil the QUMOND composite
least-squares gradient reduces to the second-order centred difference.
The controls use a mixed plane wave to confirm that matched operators
commute and the two different operators need not.

| Snapshot | Interior leaves | Second order | Fourth order |
|---|---:|---:|---:|
| [QUMOND](../peak_curl_order_1777781/) | 28,070,328 | 0 | 1.677 × 10⁻⁵ |
| ΛCDM | 30,269,031 | 0.03237 | 8.154 × 10⁻¹⁵ |

Numbers are the RMS discrete curl divided by the RMS Jacobian.
Both tests use the same interior leaves within each snapshot. The
earlier apparent ΛCDM interior curl came from using the two-point
derivative on a four-point force. Each model satisfies the interior
identity with its own operator. This cannot bound the absolute force
error. The nearest valid stencil for fourth order starts at distance
three from a missing leaf, compared with distance two for second order.
Do not compare the edge rows as if they used identical cells.
