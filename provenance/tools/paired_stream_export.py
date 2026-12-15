"""Read checked cluster records once and export portable analysis inputs."""
from pathlib import Path
import shutil
import sys
import numpy as np
from paired_dual_audit import phases


def live(root):
    for method in ("llf", "hllc", "mc", "strong"):
        case = root/("paired_stream_cdm_dadc5e2046ba/"+method if method!="strong"
                     else "paired_interp_e8552f1b74cf/unit1")/"n60"
        history, entry = phases((case/"run/run.log").read_text(),60,6)
        raw = np.fromfile(case/"run/gas_base.bin","<f8").reshape(61,4105)
        np.savez_compressed(f"cdm_{method}.npz", base=raw, history=history, end=entry[-1])
        shutil.copyfile(case/"audit.json",f"cdm_{method}.json")


def growth(root):
    for method in ("limit128","limit64","llf","hllc","mc"):
        for gas in ("newtonian","qumond"):
            tag = method+"_"+gas
            if method.startswith("limit"):
                source = root/("paired_fft128_1760865_9af5bb17" if method=="limit128"
                               else "paired_fft_1760792_b5f44214")/gas
            else:
                source = root/"paired_stream_pair_1760792_7c7c4124"/method/gas/"n68"
                shutil.copyfile(source/"audit.json",tag+".json")
            with np.load(source/"density.npz") as f:
                assert f["initial"].shape == ((128,)*3 if method=="limit128" else (64,)*3)
                if method=="limit128":
                    # Restriction to 64 retains the subsequent common 32-cell averages.
                    def restrict(field):
                        return field.reshape(64,2,64,2,64,2).mean(axis=(1,3,5))
                    for key in ("initial","final"):
                        direct = f[key].reshape(32,4,32,4,32,4).mean(axis=(1,3,5))
                        np.testing.assert_allclose(direct,restrict(f[key]).reshape(32,2,32,2,32,2).mean(axis=(1,3,5)),
                            rtol=3.e-15,atol=0.)
                    np.savez_compressed(tag+".npz", initial=restrict(f["initial"]),
                                        final=restrict(f["final"]), clock=f["clock"])
                else:
                    np.savez_compressed(tag+".npz", **{k:f[k] for k in ("initial","final","clock")})


if __name__ == "__main__":
    {"waves":live, "growth":growth}[sys.argv[1]](Path(sys.argv[2]))
