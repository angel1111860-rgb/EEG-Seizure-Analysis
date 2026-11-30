"""EDF annotation parsing, patient-matched epoch selection, EEG features."""
from __future__ import annotations
import re
from dataclasses import dataclass
import numpy as np
from scipy.signal import welch
from scipy.integrate import trapezoid
from config import BANDS, GUARD_SECONDS


@dataclass(frozen=True)
class Epoch:
    label: str
    start_s: float
    end_s: float


def parse_annotation(summary: str, edf_name: str) -> list[tuple[float,float]]:
    """Parse exact EDF block, reject inconsistent counts; no inferred labels."""
    matches=list(re.finditer(r'File Name:\s*([^\s]+)',summary))
    for i,m in enumerate(matches):
        if m.group(1)!=edf_name:
            continue
        b=summary[m.end():matches[i+1].start() if i+1<len(matches) else len(summary)]
        cnt=re.search(r'Number of Seizures in File:\s*(\d+)',b)
        if not cnt:
            raise ValueError(f'No seizure count in {edf_name}')
        starts=[float(v) for v in re.findall(r'Seizure(?:\s+\d+)? Start Time:\s*([\d.]+)\s*seconds',b)]
        ends=[float(v) for v in re.findall(r'Seizure(?:\s+\d+)? End Time:\s*([\d.]+)\s*seconds',b)]
        if not (len(starts)==len(ends)==int(cnt.group(1))):
            raise ValueError(f'Seizure annotation count mismatch in {edf_name}')
        intervals=list(zip(starts,ends))
        if any(s<0 or e<=s for s,e in intervals):
            raise ValueError('Invalid seizure start/end')
        if any(intervals[j][1]>intervals[j+1][0] for j in range(len(intervals)-1)):
            raise ValueError('Overlapping/unsorted seizure annotations')
        return intervals
    raise ValueError(f'{edf_name} not listed in summary')


def overlaps(a: tuple[float,float],b: tuple[float,float]) -> bool:
    return a[0]<b[1] and b[0]<a[1]


def select_epochs(intervals: list[tuple[float,float]], duration_s: float,
                  window_s: int=10, n_controls: int=3, guard_s: int=GUARD_SECONDS) -> list[Epoch]:
    """Pick ONE central ictal window and spaced, same-record nonictal controls.

    Eligible controls are separated by ≥guard_s from *all* annotated seizures
    and non-overlapping with one another. Deterministic 30 s grid + spread.
    """
    if window_s<=0 or n_controls<1 or duration_s<=window_s:
        raise ValueError('Invalid duration/window/control count')
    viable=[(s,e) for s,e in intervals if e-s>=window_s and e<=duration_s]
    if not viable:
        raise ValueError('No annotated seizure long enough for requested window')
    # Primary event: first viable event, chosen without looking at feature values.
    s,e=viable[0]
    ictal_start=(s+e-window_s)/2
    ictal=Epoch('Seizure',ictal_start,ictal_start+window_s)
    excluded=[(max(0,a-guard_s),min(duration_s,b+guard_s)) for a,b in intervals]
    # At 30-second cadence, all controls are predetermined and not cherry-picked.
    candidates=[]
    step=max(float(window_s),30.0)
    candidate=float(window_s)
    while candidate+window_s<=duration_s-float(window_s):
        ep=(candidate,candidate+window_s)
        if all(not overlaps(ep,x) for x in excluded):
            candidates.append(ep)
        candidate+=step
    if len(candidates)<n_controls:
        raise ValueError(f'Only {len(candidates)} eligible nonictal controls (needed {n_controls})')
    # Select candidates spread over recording in chronological order.
    inds=np.linspace(0,len(candidates)-1,n_controls).round().astype(int)
    chosen=[candidates[int(i)] for i in inds]
    if len(set(chosen))!=n_controls:
        raise ValueError('Control selection repeated the same interval')
    return [ictal]+[Epoch('Control',a,b) for a,b in chosen]


def extract_uv(raw,channel:str,ep:Epoch) -> np.ndarray:
    # Unit is Volt from MNE for EEG, convert to microvolt.
    selected=[c for c in raw.ch_names if c.upper()==channel.upper()]
    if not selected:
        raise ValueError(f'Missing channel {channel}: have {raw.ch_names[:8]} ...')
    if len(selected)>1:
        raise ValueError('Duplicate EEG channel name')
    sf=float(raw.info['sfreq'])
    start=round(ep.start_s*sf);stop=round(ep.end_s*sf)
    if start<0 or stop>raw.n_times or stop<=start:
        raise ValueError('Invalid epoch sample indices')
    x=raw.get_data(picks=selected,start=start,stop=stop)[0]*1_000_000
    if x.size != stop-start or not np.all(np.isfinite(x)):
        raise ValueError('Nonfinite or truncated EEG epoch')
    return x


def integrate_band(f:np.ndarray,p:np.ndarray,a:float,b:float) -> float:
    if f[0]>a or f[-1]<b or a>=b:
        raise ValueError('Band bounds outside spectrum')
    inner=f[(f>a)&(f<b)]
    xs=np.r_[a,inner,b]
    ys=np.interp(xs,f,p)
    return float(trapezoid(ys,xs))


def features(x:np.ndarray,fs:float) -> dict[str,float]:
    x=np.asarray(x,dtype=float)
    if x.ndim!=1 or not np.isfinite(x).all() or len(x)<int(4*fs) or fs<80:
        raise ValueError('Bad 1d EEG signal, sampling rate or duration')
    f,p=welch(x,fs=fs,window='hann',nperseg=int(4*fs),noverlap=int(2*fs),detrend='constant',scaling='density')
    rms=float(np.sqrt(np.mean(x*x)))
    r={'rms_uv':rms,'peak_to_peak_uv':float(np.ptp(x))}
    total=integrate_band(f,p,0.5,40.)
    r['total_0_5_40_power_uv2']=total
    for name,(a,b) in BANDS.items():
        pw=integrate_band(f,p,a,b)
        r[f'{name}_power_uv2']=pw
        r[f'{name}_relative_power']=float(pw/total) if total>0 else np.nan
    if any(not np.isfinite(v) for v in r.values()):
        raise ValueError('Nonfinite derived feature, e.g. zero-energy signal')
    return r
