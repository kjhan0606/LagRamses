"""Compare compiled cell and face responses to the independent linear unit-box fields."""
import ctypes
import json
from pathlib import Path
import sys

import numpy as np

from chart_cells import divergence, geometry, realize
from chart_replay import compare
from lattice_chart import kernel


ENDPOINT_RTOL = 1.e-9


def endpoint(sample,k,measured):
    """Compare signed Fourier rows in code time, including a potentially cancelled difference."""
    a = float(sample["scale_factor"])
    chart = sample["ordinary_volume_chart"]
    target = np.array([[chart[b+"_count"], -k*a**2*np.asarray(chart[b+"_dz_dtau"],float),
                        k*a**4*np.asarray(sample["mesh_acceleration"][b],float)]
                       for b in ("ordinary","twin")],float)
    rows = {}
    for j,key in enumerate(("count","count_rate","acceleration_divergence")):
        ref,actual = target[:,j],measured[:,j]
        floor = 64*np.finfo(float).eps*np.max(np.abs(ref))
        rows[key] = {}
        for name,x,y in (("ordinary",actual[0],ref[0]),("twin",actual[1],ref[1]),
                         ("ordinary_minus_twin",actual[0]-actual[1],ref[0]-ref[1])):
            delta = x-y
            scale = np.max(abs(y))
            if not np.isfinite(delta).all() or not np.isfinite(scale):
                raise ValueError("Nonfinite endpoint residual")
            absolute = float(np.max(abs(delta)))
            resolved = scale>floor
            relative = float(absolute/scale) if resolved else None
            status = "unresolved" if not resolved else ("matched" if relative<=ENDPOINT_RTOL else "mismatch")
            rows[key][name] = dict(status=status,absolute=absolute,relative=relative,
                                   signed_errors=delta.tolist(),reference_max=float(scale))
    return rows


def replay(report,path,*,particle_check=False):
    mode = np.array([-1,2,3],dtype=np.int32)
    n = 16
    cycles = np.linalg.norm(mode)
    update = kernel(path,mode,n,2*np.pi*cycles/report["k"])
    routine = ctypes.CDLL(str(Path(path).resolve())).bimond_chart_fields_at
    integer = np.ctypeslib.ndpointer(dtype=np.int32,flags="C_CONTIGUOUS")
    real = np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")
    routine.argtypes = [ctypes.c_int]*3+[integer]*2+[real]*3
    routine.restype = ctypes.c_int
    indices = np.indices((n,n,n),dtype=np.int32)[::-1].reshape(3,-1).T.copy()
    out = np.empty((len(indices),2,10))
    cells,_ = geometry(mode,n)
    projector = cells/np.sum(cells*cells)
    errors = []
    projections = []
    particle_projections = []
    if particle_check:
        from chart_particles import vertex_fields,cic_tangent

    def advance(a0,a1,k,transition,readout,state):
        local = state.copy()
        local[:4] /= cycles
        y,f = update(a0,a1,k,transition,readout,local)
        maximum = np.zeros((2,10))
        measured = np.empty((2,3,12))
        recovered = np.empty_like(measured)
        for j in range(12):
            amp = np.column_stack((y[:2,j],y[2:4,j],f[:,j]))
            if routine(n,len(indices),1,indices,mode,np.zeros(1),amp,out):
                raise ValueError("Native field reconstruction failed")
            if particle_check:
                vertex = vertex_fields(out.reshape(n,n,n,2,10))
                for sector in range(2):
                    for slot,sign in enumerate((1.,1.,-1.)):
                        value = cic_tangent(vertex[sector,:,slot])
                        recovered[sector,slot,j] = sign*np.sum(projector*value)
            for sector,s in enumerate(realize(mode,n,y[:,j],f[:,j])):
                grid = out[:,sector].reshape(n,n,n,10)
                fields = (grid[...,0],-divergence(grid[...,4:7]),divergence(grid[...,7:10]))
                measured[sector,:,j] = [np.sum(projector*v) for v in fields]
                ref = np.concatenate([s["count"][...,None],s["displacement"],s["drift"],
                                      s["acceleration"]],axis=-1).reshape(-1,10)
                err = np.max(abs(out[:,sector]-ref),axis=0)/np.maximum(1.,np.max(abs(ref),axis=0))
                maximum[sector] = np.maximum(maximum[sector],err)
        if not np.isfinite(maximum).all() or maximum.max()>1.e-11:
            raise ValueError("Compiled fields disagree with analytic reference")
        errors.append(maximum.tolist())
        projections.append(measured)
        if particle_check:
            particle_projections.append(recovered)
        y[:4] *= cycles
        return y,f*cycles

    result = compare(report,advance)
    rows = []
    statuses = set()
    for case,source in zip(result["cases"],report["cases"],strict=True):
        if case["status"]!="compared":
            statuses.add("unresolved")
        for step in case.get("steps",[]):
            check = endpoint(source["samples"][step["epoch"]],report["k"],projections[len(rows)])
            statuses.update(item["status"] for field in check.values() for item in field.values())
            rows.append(dict(endpoint=check,branch=case["branch"],epoch=step["epoch"],field_errors=errors[len(rows)],
                             chart_error=step["fortran_max_scaled_difference"]))
            if particle_check:
                sample = source["samples"][step["epoch"]]
                particle = endpoint(sample,report["k"],particle_projections[len(rows)-1])
                statuses.update(item["status"] for field in particle.values() for item in field.values())
                rows[-1]["vertex_cic_tangent"] = particle
    if len(rows)!=len(errors):
        raise ValueError("Inconsistent step count")
    status = "mismatch" if "mismatch" in statuses else ("matched" if statuses=={"matched"} else "unresolved")
    return dict(endpoint_status=status,relative_tolerance=ENDPOINT_RTOL,primordial_initial_modes=False,
                mode=mode.tolist(),mesh=n,steps=rows,physical_transfer_functions=False,
                branches=[(c["branch"],c["status"]) for c in result["cases"]])


if __name__=="__main__":
    if len(sys.argv)<3 or sys.argv[3:] not in ([],["--particles"]):
        raise SystemExit("Expected coupled.json chart.so [--particles]")
    result = replay(json.loads(Path(sys.argv[1]).read_text()),sys.argv[2],particle_check=len(sys.argv)==4)
    print(json.dumps(result,allow_nan=False,indent=2))
