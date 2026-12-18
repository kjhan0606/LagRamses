# Matched old-state work with and without flux limiting

Grammar 1780502 checked every diagnostic stage in 1780374. In 469,762,048
cell updates, the synchronized pre-cooling negative count fell from 31,238
in 1780046 to zero. The minimum rose from -1.082e-13 to +1.132e-15 in
code units. These counts include repeated visits to the same cell.

The limiter changed 288,888 of 1,409,286,144 face updates. Its largest
single-step fraction was 0.10004 percent. The maximum absolute residual
in volume-averaged gas energy across transport and the first gravity
kick was 3.32e-23. The source budget does not include cooling. Signed
boundary word sums vanished. The [separate sample](../peak_faceid_1780477/)
checks individual face copies at the first step only.
