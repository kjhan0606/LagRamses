"""Summarize matched-IC force responses without treating apertures as galaxies."""
import json
import numpy as np

rows=np.loadtxt('paired.tsv',ndmin=2)
assert rows.shape==(686,11) and np.isfinite(rows).all()
meta=json.load(open('input_summary.json'))
assert meta['interface_exclusion_cells']==2
pct=lambda x:np.percentile(x,[10,50,90]).tolist()
out={'a':meta['a'],'units':'signed weighted peculiar-gravity monopoles, m/s^2','radii':{}}
for radius in (8,16):
    a=rows[rows[:,3]==radius]
    assert len(a)==343 and np.all(a[:,10]==1)
    ng,nf,na,qg,qf,qa=a[:,4:10].T
    assert np.all(np.column_stack((ng,nf,na,qg,qf,qa))>0)
    relgas=(qg-ng)/ng
    ratio=qf/nf
    actual=np.log10(ratio)
    np.testing.assert_allclose(np.percentile(actual,[10,50,90]),meta[str(radius)]['total_log_ratio_p10_p50_p90'],rtol=1e-11)
    out['radii'][str(radius)]={'radius_kpc':meta[str(radius)]['radius_kpc'], 'count':len(a),
       'q_over_newton_total_ratio_p10_p50_p90':pct(ratio),
       'relative_gas_q_minus_newton_p10_p50_p90':pct(relgas),
       'max_abs_relative_gas_difference':float(max(abs(relgas))),
       'newton_flux_over_gas_p10_p50_p90':pct(nf/ng),
       'median_q_total_ms2':float(np.median(qf)), 'median_newton_total_ms2':float(np.median(nf)),
       'max_log_discrepancy_between_window_derivatives_dex':float(np.max(abs(np.log10((qa/na)/ratio))))}
print(json.dumps(out,indent=2,allow_nan=False))
