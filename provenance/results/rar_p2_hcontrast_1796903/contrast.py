"""Test the departures from a quadratic log speed ratio for each halo."""
import numpy as np
from scipy.special import logsumexp
from bank import counterfactual

rows, archive = [], {}
previous = np.load("previous.npz",allow_pickle=False)


def build(smooth,t,v2,valid,intensity,radial,view,offset,s,half,dv,grid,table,adj,expected):
    for g in np.flatnonzero(valid):
        if g==0:
            continue
        # Keep the common geometric mean profile for this exact pair.
        speed = counterfactual(np.sqrt(v2[[0,g]]),intensity,radial)[1]
        v = speed*view+offset
        if abs(v).max()+6*s+2*dv>half:
            continue
        j = np.floor((v-grid[0])/.125).astype(int)
        assert j.min()>=0 and j.max()+1<len(grid)
        z = table[j]+(table[j+1]-table[j])*((v-grid[j])/.125)[...,None]
        flat = (adj@z).reshape(2,-1)
        if g==1:
            np.testing.assert_allclose(flat,expected.reshape(2,-1),atol=1.e-9,rtol=0)
        smooth[g,:,t] = flat


def compare(prefix,group,feature,inv,cols,train,cal,test,signal,smooth,
            sign,noise,density,ref,obs,truths):
    tag = prefix+"_"+feature
    np.testing.assert_allclose(ref,previous[tag+"_cal_scores"],rtol=0,atol=1.e-8)
    np.testing.assert_allclose(obs,previous[tag+"_scores"],rtol=0,atol=1.e-8)
    for j,g in enumerate(group[1:],1):
        pair = [0,j]
        data = np.vstack([signal[group],smooth[g]])
        ids = np.r_[train,cal,test]
        if not np.isfinite(data[:,ids]).all():
            raise ValueError((tag,g,"smooth profiles outside support"))
        lib = data[[0,j,-2,-1]][:,train][:,:,cols]@inv.T
        def score(ii,control):
            y = (data[:,ii]*sign[ii]+noise[ii])[:,:,cols]@inv.T
            lp = density(y.reshape(-1,len(cols)),lib).reshape(len(data),len(ii),4)
            np.testing.assert_allclose(lp[:-2,:,:2],control[:,:,pair],rtol=0,atol=1.e-8)
            return logsumexp(lp[:,:,:2],axis=2)-logsumexp(lp[:,:,2:],axis=2)
        calibration = score(cal,ref)[-2:]
        value = score(test,obs)
        assert np.isfinite(value).all() and np.isfinite(calibration).all()
        k = int(np.ceil(.95*(len(cal)+1)))-1
        cutoff = np.sort(calibration,axis=1)[:,k].max()
        assert np.all((calibration>cutoff).mean(axis=1)<=.05)
        key = tag+"_"+truths[g]
        archive[key+"_cal"] = calibration
        archive[key+"_test"] = value
        for t,label in enumerate([truths[i] for i in group]+["smooth_Q","smooth_halo"]):
            detected = value[t]>cutoff
            rows.append(dict(sample=prefix,feature=feature,fit=truths[g],injected=label,
                             n=len(test),hits=detected.sum(),fraction=detected.mean(),
                             cutoff=cutoff,median=np.median(value[t])))


def save(write):
    assert rows and archive
    write("structure",rows)
    np.savez_compressed("delta.npz",**archive)
    print("HALO_CONTRAST_VERIFIED")
