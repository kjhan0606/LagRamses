"""Compare the two native AMR gradients with a pointwise application of the same nu."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from g451_force_points import directions
from g451_force_clock_check import measure
from check_qumond_cosmo_step import records


def algebraic(n, a0):
    mag = np.linalg.norm(n, axis=-1)
    y = np.divide(a0, mag, out=np.zeros_like(mag), where=mag>0)
    return n*(0.5+np.sqrt(0.25+y))[...,None]


def l2(x, y):
    return float(np.linalg.norm(x-y)/np.linalg.norm(y)) if np.linalg.norm(y)>0 else None


def stats(raw, scale):
    # Mass, the three vector means, their squares, cross terms and direct error sums.
    m = raw[0]
    if m <= 0:
        return None
    v = raw/m
    nn,qq,aa,qa,qn,dd,perp,opposite = v[10:18]
    np.testing.assert_allclose(qq+aa-2*qa,dd,rtol=1.e-8,atol=1.e-30)
    assert min(qq,aa,nn)>0 and 0<=perp<=qq*(1+1.e-10) and dd>=0
    assert -1.e-10<=opposite<=1+1.e-10
    n,q,alg = v[1:10].reshape(3,3)
    dc_qq = qq-q@q
    dc_dd = dd-(q-alg)@(q-alg)
    centered_n = nn-n@n
    centered_qn = qn-q@n
    assert min(dc_qq,dc_dd,centered_n)>0
    return dict(mass_code=m, gn_rms_si=np.sqrt(nn)*scale, gq_rms_si=np.sqrt(qq)*scale,
                nu_gn_rms_si=np.sqrt(aa)*scale, algebraic_rel_l2=np.sqrt(dd/qq),
                perpendicular_rel_l2=np.sqrt(perp/qq), opposite_mass_fraction=opposite,
                best_linear_factor=qn/nn, best_linear_rel_l2=np.sqrt(max(0.,1-(qn/nn)*(qn/qq))),
                centered_algebraic_rel_l2=np.sqrt(dc_dd/dc_qq),
                centered_best_linear_factor=centered_qn/centered_n,
                centered_best_linear_rel_l2=np.sqrt(max(0.,1-centered_qn**2/(centered_n*dc_qq))))

def check_logs(run, prior, meta):
    data = []
    ends = []
    for case in (prior, run):
        log = (case/'rank_0.log').read_text()
        fields = records(log,'RAR_QUMOND_PUBLICATION_V1',10)
        end = records(log,'RAR_QUMOND_EVOLVE_END_V1',5)
        fields = fields[fields[:,0]==meta['step']]
        end, = end[end[:,0]==meta['step']]
        assert len(fields)>=2 and fields[0,2]==48499508
        assert np.max(np.abs(fields[:,5:7]))<=1.e-9 and np.max(np.abs(fields[:,7]))<=1.e-12
        assert np.isfinite(fields).all() and (fields[:,9]>0).all()
        np.testing.assert_allclose(end[1:4],[meta['time'],meta['time']+.0425,.0425],rtol=1.e-13)
        np.testing.assert_allclose(fields[:,1],[end[1]]+[end[2]]*(len(fields)-1),rtol=1.e-13)
        data.append(fields)
        ends.append(end)
    np.testing.assert_allclose(ends[0],ends[1],rtol=1.e-10,atol=0.)
    left, right = data
    np.testing.assert_allclose(left[:,:3],right[:,:3],rtol=0.,atol=1.e-10)
    np.testing.assert_allclose(left[:,9],right[:,9],rtol=1.e-7,atol=0.)
    return dict(replay=right.tolist(),production=left.tolist(),
                max_rel_rms_force_change=np.max(np.abs(right[:,9]/left[:,9]-1)))


def load(run, meta, control):
    # Integer leaf addresses are independent of both MPI ownership and HDF5 offsets.
    lines=(run/'clock_cells.txt').read_text().splitlines()
    epoch,n=map(int,lines[0].split())
    keys=[tuple(map(int,l.split())) for l in lines[1:]]
    assert epoch==meta['step']==480 and len(keys)==n and keys==sorted(set(keys))
    x = np.full((n,11),np.nan)
    hit = np.zeros(n,dtype=bool)
    edge = np.zeros(n,dtype=bool)
    order = {k:i for i,k in enumerate(keys)}
    counts = np.zeros((21,2),dtype=np.int64)
    sums = np.zeros((21,2,2,27))
    for rank in range(1,65):
        f=(run/f'qfield_moments_{rank:05d}.txt').read_text().splitlines()
        head = f[0].split()
        rid,step,nlocal = map(int,head[:3])
        assert (rid,step)==(rank,epoch)
        a,t,acc,rn,rq,balance=map(float,head[3:])
        np.testing.assert_allclose([a,t],[meta['a'],meta['time']],rtol=1.e-13)
        np.testing.assert_allclose(acc*meta['force_si'],1.2e-10,rtol=1.e-10,atol=0.)
        np.testing.assert_allclose([rn,rq,balance],control['replay'][0][5:8],rtol=1.e-12,atol=0.)
        total=0
        for line in f[1:]:
            tok=line.split()
            lev,cf,count=map(int,tok[:3])
            assert lev in range(8,13) and cf in (0,1) and count>0
            total+=count
            sums[lev,cf]+=np.asarray(tok[3:],float).reshape(2,27)
            counts[lev,cf]+=count
        assert total==nlocal
        for line in (run/f'qfield_cells_{rank:05d}.txt').read_text().splitlines():
            tok=line.split()
            lev,addr,cf=map(int,tok[:3])
            i=order[lev,addr]
            assert not hit[i] and cf in (0,1)
            hit[i]=True
            edge[i]=cf
            x[i]=np.asarray(tok[3:],float)
            octpos=np.array(np.unravel_index(addr//8,(2**(lev-1),)*3))
            expect=(octpos*2+[(addr>>d)&1 for d in range(3)]+.5)/2**lev
            np.testing.assert_array_equal(x[i,:3],expect)
    assert hit.all() and np.isfinite(x).all() and np.isfinite(sums).all()
    assert counts.sum()==48499508 and np.sum(counts.sum(axis=1)*8.**-np.arange(21))==1.
    old=np.load(run/'checkpoint_sample.npy',allow_pickle=False)
    np.testing.assert_array_equal(x[:,3],old[:,3])
    assert (x[:,4]>=-1.e-7*x[:,3]).all() and (x[:,4]<=1.0000001*x[:,3]).all()
    return x,old,edge,counts,sums


def rings(meta,x,old,edge):
    scale=meta['force_si']
    a0=1.2e-10
    out=[]
    for key,frame in meta['frames'].items():
        idx=frame['index']
        saved=measure(old,frame,meta)
        radial,_=directions(frame['j_kpc_kms'],meta['azimuths'])
        # Match the checkpoint radius, angle, centre, plane and sampling rule.
        n=x[idx,5:8]*scale
        q=x[idx,8:11]*scale
        s=old[idx,:3]*scale
        def diff(v):
            return (v[1:]-v[0]).reshape(-1,len(radial),3)
        def inward(v):
            return -np.sum(v*radial,axis=2)
        gn,gq,gs=diff(n),diff(q),diff(s)
        # The two orders do not commute in a nonlinear local prescription.
        global_law=diff(algebraic(n,a0))
        local_law=algebraic(gn,a0)
        cf=edge[idx[1:]].reshape(-1,len(radial))
        for i,ring in enumerate(frame['rings']):
            r=ring['r_kpc']
            fn,fq,fs,fg,fl=[np.median(inward(v)[i]) for v in (gn,gq,gs,global_law,local_law)]
            np.testing.assert_allclose([fs,saved['inward_m_s2'][i]],ring['inward_m_s2'],rtol=1.e-10,atol=1.e-26)
            for col in ('vphi_kms','vr_rms_kms','sigma_phi_kms'):
                np.testing.assert_allclose(saved[col][i],ring[col],rtol=1.e-10,atol=1.e-12)
            vc=abs(ring['vphi_kms'])
            stream=vc>max(ring['vr_rms_kms'],ring['sigma_phi_kms'])
            valid=r>=2*ring['max_cell_kpc'] and ring['centre_hits']==0
            out.append(dict(frame=key,kpc=r,distinct=ring['distinct_cells'],
                       two_cells=valid,streaming=stream,interface_centre=edge[idx[0]],interface_rays=cf[i].sum(),
                       centre_gn=np.linalg.norm(n[0]),newton=fn,stored=fs,qumond=fq,
                       algebraic_then_centre=fg,centre_then_algebraic=fl,
                       vphi_kms=ring['vphi_kms'],vr_rms_kms=ring['vr_rms_kms'],
                       sigma_phi_kms=ring['sigma_phi_kms'],
                       log10_qn=np.log10(fq/fn) if min(fn,fq)>0 and valid else None,
                       checkpoint_rel_l2=l2(gq[i],gs[i]),global_rel_l2=l2(global_law[i],gq[i]),
                       local_rel_l2=l2(local_law[i],gq[i])))
    return out


def fields(meta,sums,counts,ref):
    scale=meta['force_si']
    overall=sums.sum(axis=(0,1))
    np.testing.assert_allclose(overall[:,0],[ref['gas_mass_box'],ref['tagged_mass_box']],rtol=1.e-9,atol=0.)
    results=dict(all_gas=stats(overall[0],scale),tagged_gas=stats(overall[1],scale))
    for i,key in enumerate(('interior','interface')):
        results[key]=stats(sums[:,i,0,:].sum(axis=0),scale)
    # Recover the archived signed projection -<dx.dg> / (H^2 <dx^2>).
    old=json.loads(Path('prior.json').read_text())['extend']['q']
    np.testing.assert_allclose(old['a'],meta['a'],rtol=1.e-12,atol=0.)
    assert old['step']==meta['step']
    t=overall[1]/overall[1,0]
    disp=t[21:24]
    projection=-(t[24:27]-t[1:10].reshape(3,3)@disp)/(old['H_code']**2*old['r2'])
    np.testing.assert_allclose(projection[1],old['native'],rtol=1.e-6,atol=0.)
    results['tagged_projection']=dict(newton=projection[0],qumond=projection[1],
               algebraic=projection[2],stored=old['native'],newton_256=old['256']['gas_newton'],
               qumond_256=old['256']['total'],ratio_qn=projection[1]/projection[0])
    levels=[]
    for level in range(8,13):
        for cf in range(2):
            if counts[level,cf]==0:
                continue
            levels.append(dict(level=level,interface=bool(cf),cells=counts[level,cf],
                               **stats(sums[level,cf,0],scale)))
    return results,levels


def test():
    n=np.array([[1.,0.,0.],[0.,2.,0.],[0.,0.,0.]])
    np.testing.assert_allclose(algebraic(n,2.),[[2.,0.,0.],[0.,1+np.sqrt(5),0.],[0.,0.,0.]])
    # Two orthogonal vectors of fixed length. The second field turns both by 90 degrees.
    for turn in (False,True):
        v=np.zeros(27)
        v[0]=1.
        v[10:18]=[1.,4.,4.,0.,0.,8.,4.,0.] if turn else [1.,4.,4.,4.,2.,0.,0.,0.]
        data=stats(v,1.)
        np.testing.assert_allclose([data['best_linear_rel_l2'],data['perpendicular_rel_l2'],
                                    data['algebraic_rel_l2']],[float(turn),float(turn),np.sqrt(2)*turn])


def main(run,prior):
    meta=json.loads((run/'geometry.json').read_text())
    ref=json.loads((run.parent/'g451_extend_q_1804769'/'summary.json').read_text())
    assert ref['step']==meta['step']==480 and ref['particles']==ref['sinks']==ref['active_stars']==0
    report=dict(step=meta['step'],a=meta['a'],z=1/meta['a']-1,
                logs=check_logs(run,prior,meta),scope='Peculiar accelerations in pre-stellar gas at a single epoch.')
    x,old,edge,counts,sums=load(run,meta,report['logs'])
    f=meta['force_si']
    report['native'],levels=fields(meta,sums,counts,ref)
    report['leaves']=counts.sum()
    report['samples']=len(x)
    report['checkpoint_rel_l2']=l2(x[:,8:11],old[:,:3])
    report['checkpoint_max_abs_si']=np.max(np.linalg.norm(x[:,8:11]-old[:,:3],axis=1))*f
    report['sample_levels']={}
    for lev,ix in meta['samples'].items():
        assert len(ix)==len(set(ix))==512
        q=x[ix,8:11]
        gn=x[ix,5:8]
        report['sample_levels'][lev]=dict(n=len(ix),interface=edge[ix].sum(),
             checkpoint_rel_l2=l2(q,old[ix,:3]),algebraic_rel_l2=l2(algebraic(gn,1.2e-10/f),q))
    rr=rings(meta,x,old,edge)
    for file,rows in [('levels.csv',levels),('rings.csv',rr)]:
        with open(file,'x',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    report['rings']={}
    for key in meta['frames']:
        all_r=[r for r in rr if r['frame']==key]
        keep=[r for r in all_r if r['two_cells']]
        report['rings'][key]=dict(total=len(all_r),two_cells=len(keep),
          both_inward_kpc=[r['kpc'] for r in keep if r['log10_qn'] is not None],
          different_sign_kpc=[r['kpc'] for r in keep if r['newton']*r['qumond']<0],
          streaming_kpc=[r['kpc'] for r in keep if r['streaming']],
          max_checkpoint_rel_l2=max((r['checkpoint_rel_l2'] for r in keep),default=None))
    print(json.dumps(report,indent=2,allow_nan=False,default=lambda x:x.item()))


if __name__=='__main__':
    assert not sys.flags.optimize
    test()
    main(Path(sys.argv[1]),Path(sys.argv[2]))
