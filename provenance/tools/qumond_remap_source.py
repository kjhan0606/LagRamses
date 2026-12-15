"""Separate mesh and subcell density changes by a third, frozen-density solve."""
import json
from pathlib import Path

import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import splu
from paired_composite import topology, reconstruct


def solver(rows, coeff, a0, *, iterative=False, face_builder=topology):
    n = len(rows)
    h = rows[:,5]
    vol = h**3
    l,r,axis,area = face_builder(rows)
    faces = np.arange(len(l))
    offset = rows[r,2:5]-rows[l,2:5]
    offset -= np.rint(offset)
    dist = (h[l]+h[r])/2
    np.testing.assert_array_equal(offset[faces,axis],dist)
    jump = sp.csr_matrix((np.tile([-1.,1.],len(l)),
                         (np.repeat(faces,2),np.column_stack((l,r)).ravel())),shape=(len(l),n))
    div = -sp.diags(1/vol)@jump.T@sp.diags(area)
    weighted = offset*(area/dist)[:,None]
    normal = np.zeros((n,3,3))
    for side in (l,r):
        np.add.at(normal,side,weighted[:,:,None]*offset[:,None,:])
    inv = np.linalg.inv(normal)
    gradient = []
    for i in range(3):
        factors = [np.sum(inv[side,i,:]*weighted,axis=1) for side in (l,r)]
        gradient.append(sp.csr_matrix((np.concatenate(factors),
                        (np.r_[l,r],np.tile(faces,2))),shape=(n,len(l)))@jump)
    tangent = offset.copy()
    tangent[faces,axis] = 0
    coarse = np.where(h[l]>h[r],l,r)
    flux = sp.diags(1/dist)@(jump-sum(sp.diags(tangent[:,i])@g[coarse] for i,g in enumerate(gradient)))
    lap = div@flux
    if iterative:
        from scipy.sparse.linalg import bicgstab, LinearOperator
        # Give the constant mode unit eigenvalue after diagonal scaling.
        scale = 1/lap.diagonal()
        matrix = (sp.diags(scale)@lap).tocsr()
        operator = LinearOperator((n,n), matvec=lambda x: matrix@x+x.mean(), dtype=float)
    else:
        lu = splu(lap[1:,1:].tocsc())
    def solve(rhs):
        if iterative:
            phi,info = bicgstab(operator, scale*rhs, rtol=2e-13, atol=0, maxiter=4000)
            if info:
                raise ArithmeticError(f"BiCGSTAB status {info}")
        else:
            phi = np.r_[0.,lu.solve(rhs[1:])]
        error = np.linalg.norm(np.sqrt(vol)*(lap@phi-rhs))/np.linalg.norm(np.sqrt(vol)*rhs)
        if not error<1e-10:
            raise ArithmeticError(error)
        grad = np.column_stack([g@phi for g in gradient])
        return phi,grad,error

    def fields(rho):
        rhs = coeff*(rho-vol@rho)
        pn,gn,en = solve(rhs)
        face = (gn[l]+gn[r])/2
        face[faces,axis] = flux@pn
        mag = np.linalg.norm(face,axis=1)
        boost = np.zeros_like(mag)
        use = mag>0
        boost[use] = 2*a0/(mag[use]+np.sqrt(mag[use]**2+4*a0*mag[use]))
        _,gq,eq = solve(rhs+div@(boost*face[faces,axis]))
        return np.stack((-gn,-gq)),max(en,eq)
    return fields


def evaluate(paths, expected, step):
    inputs=[]
    for path in paths:
        with path.open() as f:
            header=[next(f) for _ in range(3)]
            if inputs and prev!=header:
                raise ValueError("Mismatched epoch")
            prev=header
            coeff,a0,*ext=map(float,header[0].split()[2:])
            if any(ext) or int(header[2].split()[2])!=step:
                raise ValueError("Unexpected field or step")
            rows=np.loadtxt(f)
        _,gn,gq,_=reconstruct(rows,coeff,a0,ext)
        fn=solver(rows,coeff,a0)
        fields,residual=fn(rows[:,6])
        rel=[]
        for a,b in zip(fields,[gn,gq]):
            w=rows[:,5,None]**1.5
            rel.append(float(np.linalg.norm(w*(a-b))/np.linalg.norm(w*b)))
        if not max(rel)<1e-6:
            raise ValueError(rel)
        inputs.append((rows,fields,fn,rel,residual))
    (c,uc,_,ec,rc),(f,uf,solve,ef,rf)=sorted(inputs,key=lambda x:len(x[0]))
    def keys(x):
        return list(zip(x[:,1].astype(int),*np.floor(x[:,2:5]/x[:,5,None]).astype(int).T))
    index={k:i for i,k in enumerate(keys(c))}
    ids=np.array([index[k] if k in index else index[(k[0]-1,*(j//2 for j in k[1:]))] for k in keys(f)])
    v=c[:,5]**3
    avg=sp.csr_matrix((f[:,5]**3/v[ids],(ids,np.arange(len(ids)))),shape=(len(c),len(f)))
    np.testing.assert_array_equal(avg@np.ones(len(f)),np.ones(len(c)))
    np.testing.assert_allclose(avg@f[:,6],c[:,6],atol=1e-12,rtol=1e-12)
    frozen=c[ids,6]
    u0,r0=solve(frozen)
    out=dict(step=step,max_poisson_relative=max(rc,rf,r0),max_force_replay_relative=max(ec+ef),
             subcell_L1=float(f[:,5]**3@abs(f[:,6]-frozen)))
    def dot(a,b):
        return float(v@np.sum(a*b,axis=1))
    for i,name in enumerate(("newton","qumond","extra")):
        def pick(u):
            return u[i] if i<2 else u[1]-u[0]
        coarse=pick(uc)
        fine=avg@pick(uf)
        mid=avg@pick(u0)
        mesh=mid-coarse
        source=fine-mid
        delta=fine-coarse
        ref=coarse if len(inputs[0][0])==len(c) else fine
        norm=dot(ref,ref)
        power=dot(delta,delta)
        cross=2*dot(mesh,source)
        np.testing.assert_allclose(power,dot(mesh,mesh)+dot(source,source)+cross,rtol=1e-12,atol=1e-24)
        total=np.sqrt(power/norm)
        np.testing.assert_allclose(total,expected[("total" if i==1 else name)+"_relative"],rtol=1e-5,atol=1e-8)
        out[name]=dict(total=total,mesh=np.sqrt(dot(mesh,mesh)/norm),source=np.sqrt(dot(source,source)/norm),
                       cross_over_power=cross/power)
    return out


if __name__=="__main__":
    archive=json.loads(Path("summary.json").read_text())
    results={}
    for name in ("off","on"):
        changes=archive[name]["remap"]
        if [row["step"] for row in changes]!=[0,1,2]:
            raise ValueError("Unexpected remaps")
        results[name]=[evaluate([Path(name)/f"composite_epoch_{3*k+j:05d}_leaf.tsv" for j in (1,2)],
                                row["stages"],k) for k,row in enumerate(changes)]
    print(json.dumps(results,indent=2,allow_nan=False))
