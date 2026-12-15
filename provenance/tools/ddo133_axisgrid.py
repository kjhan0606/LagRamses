"""Fixed-contrast DDO 133 halo rotations and both signs of a radial twist."""
from multiprocessing import get_context
from ddo133_shellcenter import Path,np,sys,folder,A,write_csv,prepare
from ddo133_quadrupole import basis,fit as fit_density,KPC,solve
from ddo133_quadnoise import inject
GRID = {f'a{a}_s{s}':(a,s) for a in (-30,15,60,105) for s in (-30,0,30)}
NAMES = ('q','sphere','one','four','two',*GRID)
AGES=(32.5,60,87.5)

def tracks(job):
    k,q,d,base=job
    mono,F=q[-1]
    g,N=d[-1]
    r=A*KPC
    e,v,den=solve(r,g*r,np.sqrt(mono*r),False)
    assert e==0 and min(den)>0
    h=v*v-g*r
    fields=[(mono,F,h*0),(g,N,h)]
    checks=[]
    for name in NAMES[2:]:
        n={'one':1,'four':4,'two':2}.get(name,3)
        B=basis(r,den,n)
        if name in GRID:
            a,s=GRID[name]
            # Density is Re[x exp(2 i phi)]. Its maximum lies at -arg(x)/2.
            angles=a+s*np.arange(-1,2)
            x=.15*np.exp(-2j*np.deg2rad(angles))
            np.testing.assert_allclose(np.real(x*np.exp(2j*np.deg2rad(angles))),.15)
            if s==0:
                np.testing.assert_allclose(B@x,basis(r,den,1)@x[:1],atol=1.e-9)
        else:
            x=fit_density(B,F[2]-N[2])
        assert len(x)==n and max(abs(x))<=.30000001
        delta=B@x
        for i,z in enumerate(x):
            checks.append(dict(view=k,source=name,zones=n,zone=i,real=z.real,imag=z.imag,contrast=abs(z),
                peak_fraction=max(np.linalg.norm(delta,axis=0)/mono)))
        field=N.copy()
        field[2]=N[2]+delta
        fields.append((g,field,h))
    return inject(k,q,base,fields,NAMES,AGES,4),checks


def main(base,out):
    jobs,_=prepare(base,folder)
    selected=[]
    for k in (0,9):
        q,d=[row for row in jobs if row[0]==k][:2]
        assert q[4][0]=="qumond" and d[4][0]=="nfw"
        selected.append((k,q,d,base))
    with get_context("spawn").Pool(2) as pool:
        result=pool.map(tracks,selected)
    out.mkdir()
    write_csv(out/"fits.csv",[r for _,tab in result for r in tab])
    # Only the test placements are exported. Never provide new templates to the classifier.
    trials={}
    for saved,_ in result:
        for key,v in saved.items():
            if key.endswith('_trials'):
                trials[key]=v[:,[0,2]]
                assert np.isfinite(trials[key]).all()
    assert len(trials)==4
    with np.load(base/'ddo133_offgrid_1757261/products/held.npz') as old:
        assert list(old['ages'])==list(AGES[::2])
        for key,v in trials.items():
            np.testing.assert_allclose(v[[0,1,4,NAMES.index('a-30_s-30')]],old[key],atol=1e-8,rtol=0)
    np.savez_compressed(out/"held.npz",ages=AGES[::2],names=NAMES,**trials)

if __name__=="__main__":
    main(*map(Path,sys.argv[2:]))
