"""Verify and score projections written before job 1754378 failed during ranking."""
from ddo133_viewgrid import read,score,VIEWS,RINGS,np,Path,sys

base,out=map(Path,sys.argv[1:])
audit=read(out/"audit.csv")
assert len(audit)==2448
for i,row in enumerate(audit):
    assert int(row["index"])==i
    for name in ("myr","ds","dc","width"):
        row[name]=float(row[name])
    assert float(row["mass_error"])<1e-11 and float(row["angular_error"])<1e-11
with np.load(out/"projected.npz") as data:
    np.testing.assert_array_equal(data["angles"],VIEWS)
    np.testing.assert_array_equal(data["ring"],RINGS)
    y=data["harmonics"]
assert y.shape==(2448,9,2,6) and np.isfinite(y).all()
score(audit,y,out)
prior=base/"ddo133_pairflow_1754317/products"
original={(r["family"],r["cut"],int(r["myr"])):float(r["minimum"])
          for r in read(prior/"summary.csv") if r["metric"]=="joint" and r["side"]=="Q"}
assert len(original)==108
for r in read(out/"minimum.csv"):
    if r["case"]=="coarse":
        cut=dict(raw="raw",first_flat="detrend_first",both_flat="detrend_both")[r["mode"]]
        expected=original.pop((r["family"],cut,int(float(r["myr"]))))
        np.testing.assert_allclose(float(r["distance"]),expected,atol=1e-10,rtol=0)
assert not original
