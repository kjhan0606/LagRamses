"""Replay the same signed scalar basis at different periodic embeddings."""
import ctypes
import json
from pathlib import Path
import sys

import numpy as np

from chart_replay import array, compare


def kernel(path,mode,mesh,box):
    routine = ctypes.CDLL(str(Path(path).resolve())).bimond_chart_mode
    vector = np.asarray(mode)
    if (vector.shape!=(3,) or vector.dtype.kind not in "iu" or type(mesh) is not int
            or not 4<=mesh<2**31 or np.any(abs(vector.astype(float))>=mesh/2)):
        raise ValueError("Unresolved lattice mode")
    vector = np.ascontiguousarray(vector,dtype=np.int32)
    indices = np.ctypeslib.ndpointer(dtype=np.int32,shape=(3,),flags=("C_CONTIGUOUS","ALIGNED"))
    buffer = np.ctypeslib.ndpointer(dtype=np.float64,flags=("F_CONTIGUOUS","ALIGNED"))
    routine.argtypes = [ctypes.c_double]*4+[ctypes.c_int,indices]+[buffer]*4
    routine.restype = ctypes.c_int

    def advance(a0,a1,k,transition,readout,state):
        matrix = np.asfortranarray(array(transition,(12,12)))
        output = np.asfortranarray(array(readout,(2,12)))
        x = array(state,(12,12)).copy(order="F")
        acc = np.zeros((2,12),order="F")
        for j in range(12):
            status = routine(a0,a1,k,box,mesh,vector,matrix,output,x[:,j],acc[:,j])
            if status:
                raise ValueError(f"Invalid lattice update at column {j}, status {status}")
        return x,acc
    return advance


def replay(report,path):
    rows = []
    for mode in ((1,0,0),(0,-2,0),(3,-4,0),(-1,2,3)):
        cycles = float(np.linalg.norm(mode))
        box = 2*np.pi*cycles/report["k"]
        step = kernel(path,mode,16,box)

        def projected(a0,a1,k,transition,readout,state):
            # Convert the one-wave test basis to the larger box once per call.
            local = state.copy()
            local[:4] /= cycles
            next_state,acc = step(a0,a1,k,transition,readout,local)
            next_state[:4] *= cycles
            return next_state,acc*cycles

        result = compare(report,projected)
        rows.append(dict(mode=mode,box_z=box,branches=[
            dict(branch=c["branch"],status=c["status"],
                 max_scaled_errors=[s["fortran_max_scaled_difference"] for s in c.get("steps",[])])
            for c in result["cases"]]))
    return dict(mesh=16,k=report["k"],embeddings=rows,physical_transfer_functions=False,
                scope="Longitudinal scalar amplitudes at fixed physical k. No spatial force deposition.")


if __name__=="__main__":
    print(json.dumps(replay(json.loads(Path(sys.argv[1]).read_text()),sys.argv[2]),allow_nan=False,indent=2))
