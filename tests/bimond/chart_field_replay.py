"""Compare compiled cell and face responses to the independent linear unit-box fields."""
import ctypes
import json
from pathlib import Path
import sys

import numpy as np

from chart_cells import realize
from chart_replay import compare
from lattice_chart import kernel


def replay(report,path):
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
    errors = []

    def advance(a0,a1,k,transition,readout,state):
        local = state.copy()
        local[:4] /= cycles
        y,f = update(a0,a1,k,transition,readout,local)
        maximum = np.zeros((2,10))
        for j in range(12):
            amp = np.column_stack((y[:2,j],y[2:4,j],f[:,j]))
            if routine(n,len(indices),1,indices,mode,np.zeros(1),amp,out):
                raise ValueError("Native field reconstruction failed")
            for sector,s in enumerate(realize(mode,n,y[:,j],f[:,j])):
                ref = np.concatenate([s["count"][...,None],s["displacement"],s["drift"],
                                      s["acceleration"]],axis=-1).reshape(-1,10)
                err = np.max(abs(out[:,sector]-ref),axis=0)/np.maximum(1.,np.max(abs(ref),axis=0))
                maximum[sector] = np.maximum(maximum[sector],err)
        if not np.isfinite(maximum).all() or maximum.max()>1.e-11:
            raise ValueError("Compiled fields disagree with analytic reference")
        errors.append(maximum.tolist())
        y[:4] *= cycles
        return y,f*cycles

    result = compare(report,advance)
    rows = []
    for case in result["cases"]:
        for step in case.get("steps",[]):
            rows.append(dict(branch=case["branch"],epoch=step["epoch"],field_errors=errors[len(rows)],
                             chart_error=step["fortran_max_scaled_difference"]))
    if len(rows)!=len(errors):
        raise ValueError("Inconsistent step count")
    return dict(mode=mode.tolist(),mesh=n,steps=rows,physical_transfer_functions=False,
                branches=[(c["branch"],c["status"]) for c in result["cases"]])


if __name__=="__main__":
    print(json.dumps(replay(json.loads(Path(sys.argv[1]).read_text()),sys.argv[2]),allow_nan=False,indent=2))
