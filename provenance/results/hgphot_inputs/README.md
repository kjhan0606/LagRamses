# Photometric geometry inputs

[IRSA S4G definitions](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/gator_docs/s4g_colDescriptions.html). Use IRSA TAP at https://irsa.ipac.caltech.edu/TAP/sync with FORMAT=csv and the following query.

```sql
SELECT object,ra,dec,sma1_25p5,pa1_25p5,ellip1_25p5,sma1_26p5,pa1_26p5,ellip1_26p5,sma2_25p5,pa2_25p5,ellip2_25p5,sma2_26p5,pa2_26p5,ellip2_26p5 FROM s4gcat WHERE object IN ('NGC2541','NGC4414')
```

Access disclosure. An earlier schema check downloaded the two full catalogue rows to a temporary file. Only its header was displayed. The rows included velocity columns and were never inspected or used. That file was unlinked. The archived input comes from the separate restricted query above. Neither galaxy should be described as never downloaded in a table containing kinematics. No velocity maps, cubes or measured velocity values were inspected in this test.
