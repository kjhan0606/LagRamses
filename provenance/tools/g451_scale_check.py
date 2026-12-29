"""Isolate the failed 16-rank overlap and verify the baseline for the rank trials."""
from pathlib import Path
import re
import numpy as np
from g451_balance import read_arm
from g451_scale import read, write, records


def inventory(path, label):
    log = Path(path).read_text()
    text = re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*','RAR_GLOBAL_INVENTORY_V1',log)
    data = records(text,'RAR_GLOBAL_INVENTORY_V1'+label,34)
    return data[(data[:,0]>=480)&(data[:,0]<484)]


def differences(a,b):
    np.testing.assert_array_equal(a[:,[0,1,2,22]], b[:,[0,1,2,22]])
    assert (a[:,2]==19).all() and (a[:,7]>0.).all() and (a[:,3]>0.).all()
    rows=[]
    for ref,trial in zip(a,b,strict=True):
        d=trial-ref
        failures=np.where(~np.isclose(trial,ref,rtol=1.e-7,atol=1.e-25))[0]
        rows.append(dict(step=int(ref[0]),failed_columns=failures.tolist(),
                         absolute_momentum_difference=d[4:7].tolist(),
                         relative_momentum_difference=(d[4:7]/ref[4:7]).tolist(),
                         momentum_norm_over_energy_scale=np.linalg.norm(d[4:7])/np.sqrt(2*ref[3]*ref[7]),
                         gas_mass=abs(d[3]/ref[3]), energy=abs(d[7]/ref[7]), tagged_mass=abs(d[21]/ref[21])))
    return rows


def main():
    old=read('q/baseline.json')
    new,fields,gas,points=read_arm('balanced')
    a=inventory('parent.log','before_native_return')
    b=inventory('balanced/rank_0.log','before_native_return')
    assert len(a)==1 and len(b)==4
    overlap=differences(a,b[:1])[0]
    assert overlap['failed_columns']==[5,6]
    np.testing.assert_allclose(max(abs(x) for x in overlap['relative_momentum_difference']),7.98e-7,rtol=1e-4)
    ref=np.array(old['fields'])
    np.testing.assert_array_equal(ref[:,:3],fields[:,:3])
    after=differences(np.array(old['gas']),gas)
    result=dict(accepted_for_production=False, original_overlap=overlap,
                after_native_birth=after, points=len(points), publications=len(fields),
                peak_relative_rms_amplitude_change=max(abs(fields[:,9]/ref[:,9]-1)),
                peak_relative_residual=new['peak_relative_residual'],
                iterations=new['iterations'],seconds=new['coarse_seconds'])
    print(result,flush=True)
    write('diagnostics.json',result)


if __name__=='__main__':
    main()
