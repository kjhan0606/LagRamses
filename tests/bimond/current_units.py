"""Kinematic BIMOND number-current diagnostics on a common unit box, without IC output."""
from dataclasses import dataclass
import math

import numpy as np

C_KMS = 299792.458


@dataclass(frozen=True)
class CurrentUnits:
    """Use ordinary cosmic time and the physical length of one code box at the sampled epoch."""
    a: float
    href_per_s: float
    length_cm: float
    time_s: float

    def __post_init__(self):
        if not all(math.isfinite(x) and x > 0 for x in (self.a,self.href_per_s,self.length_cm,self.time_s)):
            raise ValueError("Positive finite scales required")
        if not all(math.isfinite(x) and x > 0 for x in (self.box_z,self.dtau,self.velocity_kms)):
            raise ValueError("Unrepresentable scales")

    @property
    def box_z(self):
        return self.length_cm*self.href_per_s/(self.a*C_KMS*1.e5)

    @property
    def dtau(self):
        return self.href_per_s*self.time_s

    @property
    def velocity_kms(self):
        return self.length_cm/self.time_s/1.e5

    def mode(self, chart, k, mesh):
        """Map a single longitudinal cosine/sine mode into unit-box displacements and drifts."""
        if (not math.isfinite(k) or k <= 0 or type(mesh) is not int or mesh < 4):
            raise ValueError("Invalid wavenumber or mesh")
        cycles = k*self.box_z/math.tau
        if not math.isfinite(cycles) or not 0 < 2*round(cycles) < mesh or abs(cycles-round(cycles)) > 1.e-10:
            raise ValueError("Require a periodic, resolved wave below Nyquist")
        wave = math.tau*round(cycles)
        rows = np.asarray([chart[s+"_"+q] for s in ("ordinary","twin") for q in ("count","dz_dtau")],float)
        if rows.ndim!=2 or rows.shape[1]==0 or not np.isfinite(rows).all():
            raise ValueError("Expected finite common-chart rows with matching columns")
        counts, rates = rows[::2],rows[1::2]
        drift = rates*self.dtau/self.box_z
        change = -wave*drift
        if not np.isfinite(change).all():
            raise ValueError("Unrepresentable mode response")
        return dict(cycles=round(cycles),displacement=-counts/wave,drift=drift,count_rate=change)
