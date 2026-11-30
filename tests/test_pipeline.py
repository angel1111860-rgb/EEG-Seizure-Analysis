from pathlib import Path
import numpy as np
from config import CASES
from cohort_analysis import analyze

# Mock the EDF reader, not the feature calculations. This integration test must
# NOT be mistaken for a real-data analysis; its temp files are deleted by pytest.
EVENTS={'chb01':(2996,3036),'chb02':(130,212),'chb03':(362,414),
        'chb05':(417,532),'chb08':(2670,2841),'chb11':(298,320),
        'chb13':(142,173),'chb14':(1986,2000)}
class FakeRaw:
    ch_names=['FP1-F7','FP2-F8']
    info={'sfreq':256.}
    n_times=3600*256
    def __init__(self,case):self.case=case
    def get_data(self,picks,start,stop):
        t=np.arange(start,stop)/256
        a,b=EVENTS[self.case]
        factor=np.where((t>=a)&(t<b),2.5,1.0)
        return (factor*(15e-6*np.sin(2*np.pi*8*t)+3e-6*np.sin(2*np.pi*2*t))).reshape(1,-1)
    def close(self):pass

def test_entire_case_control_pipeline(tmp_path,monkeypatch):
    root=tmp_path/'data';out=tmp_path/'result'
    for case,edf in CASES.items():
        d=root/case;d.mkdir(parents=True)
        (d/edf).write_bytes(b'0       '+b' '*400)
        a,b=EVENTS[case]
        (d/f'{case}-summary.txt').write_text(f'File Name: {edf}\nNumber of Seizures in File: 1\nSeizure Start Time: {a} seconds\nSeizure End Time: {b} seconds\n')
    import mne
    monkeypatch.setattr(mne.io,'read_raw_edf',lambda filename,**k:FakeRaw(Path(filename).parent.name))
    r=analyze(root,out,list(CASES),['FP1-F7','FP2-F8'])
    assert r['status']=='COMPLETE'
    import csv
    with (out/'epoch_features.csv').open(encoding='utf-8-sig') as f:
        ep=list(csv.DictReader(f))
    with (out/'case_paired.csv').open(encoding='utf-8-sig') as f:
        paired=list(csv.DictReader(f))
    assert len(ep)==8*2*4
    assert len(paired)==8*2
    assert all(float(p['ratio_rms_uv'])>1.5 for p in paired)
    assert (out/'case_rms_ratios.png').stat().st_size>1000
    assert (out/'final_report.html').stat().st_size>1000


def test_missing_edfs_cannot_be_accepted(tmp_path):
    import pytest,json
    with pytest.raises(RuntimeError):
        analyze(tmp_path/'nothing',tmp_path/'output',list(CASES),['FP1-F7','FP2-F8'])
    audit=json.loads((tmp_path/'output'/'audit.json').read_text())
    assert audit['status']=='INCOMPLETE'
    assert len(audit['completed_cases'])==0
