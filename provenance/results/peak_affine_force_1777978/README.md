# Analytic checks of the force gradient estimator

Grammar 1777978 first ran the existing three-way translation, mask
intersection and covariance checks. A second test used one hole in
a 32 × 31 × 30 grid and three affine acceleration fields. The fitted
increments recovered their gradients times the separation. Their
residuals vanished to the prescribed tolerance. A quadratic field
with an added linear gradient gave a residual ratio of two and unit
cosine. Direct subtraction on all valid paths independently reproduced
the Newtonian residual at each separation of one, four and sixteen cells.
