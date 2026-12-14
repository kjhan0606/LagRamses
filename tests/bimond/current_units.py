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

    def interval(self, start, end, k, mesh):
        """Convert cumulative lagCAMB integrals to a mean unit-box drift in RAMSES supercomoving time."""
        before, after = [self.mode(s["ordinary_volume_chart"],k,mesh) for s in (start,end)]
        wave = math.tau*before["cycles"]
        shape = before["drift"].shape
        times = [float(s["tau"]) for s in (start,end)]
        if after["drift"].shape != shape or not all(map(math.isfinite,times)) or times[1] <= times[0]:
            raise ValueError("Unmatched basis or reversed interval")

        def cumulative(s):
            path = s["canonical_drift"]
            def row(values):
                out = np.asarray(values,float)
                if out.shape != shape[1:] or not np.isfinite(out).all():
                    raise ValueError("Invalid integrated current row")
                return out
            ordinary = row(s["transport"]["volume_ordinary_count"]["integral"])/(-k)
            twin = row(path["free"])+row(path["driven"])-row(path["chart_shift"])
            np.testing.assert_allclose(twin,row(path["displacement"]),atol=1.e-13,rtol=1.e-12)
            return np.stack([ordinary,twin]),row(path["common_clock_bias"])

        x0,b0 = cumulative(start)
        x1,b1 = cumulative(end)
        def increment(name):
            return float(end["canonical_drift"][name])-float(start["canonical_drift"][name])
        ordinary,twin = increment("ordinary_factor"),increment("twin_factor")
        dt = ordinary*self.a**2/self.dtau
        if not all(math.isfinite(v) and v>0 for v in (ordinary,twin,dt)):
            raise ValueError("Invalid integrated metric factors")
        offset = (x1-x0)/self.box_z
        change = -wave*offset
        endpoint = -wave*(after["displacement"]-before["displacement"])
        drift = offset/dt
        bias = -wave*(b1-b0)/self.box_z
        if not all(np.isfinite(x).all() for x in (change,endpoint,drift,bias)):
            raise ValueError("Unrepresentable finite drift")
        return dict(dt_code=dt,mean_drift=drift,offset=offset,count_change=change,
                    count_error=change-endpoint,wrong_twin_clock_count_bias=bias,
                    free_factor_ratio=twin/ordinary)

    def twin_split(self, start, end, k, mesh):
        """Replay a canonical impulse split. Requires the integrated history, not a live force law."""
        step = self.interval(start,end,k,mesh)
        shape = step["offset"][1].shape

        def row(values):
            x = np.asarray(values,float)
            if x.shape != shape or not np.isfinite(x).all():
                raise ValueError("Invalid twin momentum basis")
            return x

        def delta(key):
            return row(end["canonical_drift"][key])-row(start["canonical_drift"][key])

        p0,p1 = (row(sample["twin_momentum"]) for sample in (start,end))
        i0,i1 = (row(sample["transport"]["twin_momentum"]["integral"]) for sample in (start,end))
        impulse = i1-i0
        factor = float(end["canonical_drift"]["twin_factor"])-float(start["canonical_drift"]["twin_factor"])
        shift = delta("chart_shift")
        # The driven integral includes the cumulative kick from all preceding intervals.
        # Subtract that contribution before interpreting it as a kick from this interval.
        first = delta("driven")/factor-i0
        second = impulse-first
        dt = step["dt_code"]
        scale = factor/(self.box_z*dt)
        chart_rate = shift/(self.box_z*dt)
        def speed(momentum):
            return scale*momentum-chart_rate
        mean = speed(p0+first)
        half = speed(p0+.5*impulse)
        out = dict(first=first,second=second,impulse=impulse,endpoint_error=p0+impulse-p1,
                   dt_code=dt,initial_code_rate=speed(p0),momentum_scale=scale,
                   mean_drift=mean,half_drift=half,
                   offset_error=mean*dt-step["offset"][1],
                   half_offset_error=half*dt-step["offset"][1])
        if not all(np.isfinite(v).all() for v in out.values()):
            raise ValueError("Unrepresentable twin impulse split")
        return out

    def mesh_acceleration(self, sample, k, mesh):
        """Convert lagCAMB common-chart linear responses to unit-box rates per code time squared."""
        mode = self.mode(sample["ordinary_volume_chart"],k,mesh)
        terms = sample["mesh_acceleration"]
        scale = self.dtau*self.dtau/self.box_z
        if not math.isfinite(scale) or scale<=0:
            raise ValueError("Invalid mesh acceleration scale")
        def row(key):
            values = scale*np.asarray(terms[key],float)
            if values.shape!=mode["drift"].shape[1:] or not np.isfinite(values).all():
                raise ValueError("Invalid mesh acceleration basis")
            return values
        ordinary,twin = row("ordinary"),row("twin")
        np.testing.assert_allclose(ordinary,row("ordinary_shift"),rtol=1.e-12,atol=1.e-14)
        terms_t = np.stack([row("twin_"+key) for key in ("lapse","clock","shift")])
        bound = 1.e-14+1.e-12*np.max(abs(terms_t),axis=0)
        if np.any(abs(twin-terms_t.sum(axis=0))>bound):
            raise ValueError("Inconsistent twin mesh acceleration")
        return np.stack([ordinary,twin])
