"""Compare estimates at matched sites and isolate contributions to squared error."""
import numpy as np

a=np.load("local.npz",allow_pickle=False)
b=np.load("sharp.npz",allow_pickle=False)
for prefix in ("","fine_"):
    for k in ("ids","exact","external","background"):
        np.testing.assert_array_equal(a[prefix+k],b[prefix+k])
np.testing.assert_array_equal(a['ids'][:128],a['fine_ids'])
print("selection radius_Mpc_h sharp_pct varying_pct frozen_pct gradient_pct frozen_flips gradient_flips")
for name,p,idx in [('all','',slice(None)),('paired256','',slice(128)),('paired512','fine_',slice(None))]+[
        (f'draw{i}','',slice(i*128,(i+1)*128)) for i in range(8)]:
    target=a[p+"exact"][idx]
    bg=a[p+"background"][idx]
    for r in (2,4,8,16):
        values=[b[p+f'variable_{r}'][idx]]+[a[p+f'{m}_{r}'][idx] for m in ('variable','uniform','gradient')]
        errors=[100*np.linalg.norm(v-target)/np.linalg.norm(target) for v in values]
        assert np.isfinite(errors).all()
        flips=[np.count_nonzero((v+bg)*(target+bg)<0) for v in values[2:]]
        print(name,6.25*r,*['%.5f'%x for x in errors],*flips)
print("model weakest_decile_squared_error_fraction median_external_a0")
idx=np.argsort(a["external"])[:102]
for model in ("variable","uniform","gradient"):
    sq=(a[model+"_16"]-a["exact"])**2
    print(model,float(sq[idx].sum()/sq.sum()),float(np.median(a["external"][idx])))
