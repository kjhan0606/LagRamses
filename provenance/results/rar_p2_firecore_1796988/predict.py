"""How often does fitting NFW mistake a smooth FIRE contrast for resolved structure?"""
import csv
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.special import logsumexp

def write(file,rows):
    with open(file+".csv","x",newline="") as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

def predict(lib,obs):
    # Equal orientation weights. Keep the data norm for absolute fit.
    x = obs.reshape(-1,obs.shape[-1])
    models = lib.reshape(-1,x.shape[1])
    power = .5*(models*models).sum(axis=1)
    result = np.empty(len(x))
    for start in range(0,len(x),384):
        y = x[start:start+384]
        cross = y@models.T
        logs = np.logaddexp(logsumexp(cross-power,axis=1),logsumexp(-cross-power,axis=1))
        result[start:start+len(y)] = logs-np.log(2*len(models))-.5*(y*y).sum(axis=1)
    # Independent check by direct squared distances, including both signs.
    z = np.concatenate([models,-models])
    for j in [0,len(x)//2,-1]:
        want = logsumexp(-.5*np.sum((z-x[j])**2,axis=1))-np.log(len(z))
        np.testing.assert_allclose(result[j],want,rtol=0,atol=1.e-8)
    return result.reshape(obs.shape[:-1])

