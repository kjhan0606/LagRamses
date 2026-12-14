"""Drive one compiled trajectory per basis column without injecting measured endpoints."""
import ctypes
import json
from pathlib import Path
import sys

import numpy as np
from chart_replay import array, compare


def kernel(path):
    routine = ctypes.CDLL(str(Path(path).resolve())).bimond_chart_step
    buffer = np.ctypeslib.ndpointer(dtype=np.float64,flags=("F_CONTIGUOUS","ALIGNED"))
    routine.argtypes = [ctypes.c_double]*3+[buffer]*4
    routine.restype = ctypes.c_int

    def advance(a0,a1,k,transition,readout,state):
        matrix = np.asfortranarray(array(transition,(12,12)))
        output = np.asfortranarray(array(readout,(2,12)))
        x = array(state,(12,12)).copy(order="F")
        f = np.zeros((2,12),order="F")
        for j in range(12):
            status = routine(a0,a1,k,matrix,output,x[:,j],f[:,j])
            if status:
                raise ValueError(f"Compiled transport failed at column {j}, status {status}")
        return x,f
    return advance


if __name__ == "__main__":
    out = compare(json.loads(Path(sys.argv[1]).read_text()),kernel(sys.argv[2]))
    print(json.dumps(out,allow_nan=False,indent=2))
