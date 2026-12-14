"""Synthetic unit/integration tests, explicitly NOT real EEG evidence."""
import json
import numpy as np
import pytest
from pathlib import Path
from expanded_eeg import hours,siena_events,siena_uv,chb_candidates,run,summarize

SIENA_SAMPLE='''PN00
Data Sampling Rate: 512 Hz
Seizure n 1
File name: PN00-1.edf
Registration start time: 19.39.33
Registration end time: 20.22.58
Seizure start time: 19.58.36
Seizure end time: 19.59.46

Seizure n 2
File name: PN00-3.edf
Registration start time: 18.15.44
Registration end time: 18.57.13
Seizure start time: 18.28.29
Seizure end time: 19.29.29
'''

def test_clock_parse():
    assert hours('19.58.36')==19*3600+58*60+36
    with pytest.raises(ValueError):hours('19.92.01')
    with pytest.raises(ValueError):hours('19:58:36')

def test_realistic_siena_official_style_annotations():
    ev,bad=siena_events(SIENA_SAMPLE)
    assert ev['PN00-1.edf']==[(1143.,1213.)]
    assert len(bad)==1 and bad[0]['file']=='PN00-3.edf'
    assert 'PN00-3.edf' not in ev

def test_siena_midnight_wrap():
    s='''Seizure n 1
File name: PN01-1.edf
Registration start time: 23.58.00
Registration end time: 00.12.00
Seizure start time: 00.02.00
Seizure end time: 00.04.00
'''
    ev,bad=siena_events(s)
    assert ev['PN01-1.edf']==[(240.,360.)] and not bad

def test_siena_requires_valid_annotations():
    with pytest.raises(ValueError):siena_events('no annotations')

def test_bipolar_montage_subtraction():
    class Dummy:
        ch_names=['EEG Fp1','EEG F7','EEG Fp2','EEG F8','EKG']
        info={'sfreq':256.}
        n_times=256*15
        def get_data(self,picks,start,stop):
            scale={'EEG Fp1':20e-6,'EEG F7':5e-6,'EEG Fp2':15e-6,'EEG F8':3e-6}
            return np.array([np.full(stop-start,scale[x]) for x in picks])
    raw=Dummy()
    x=siena_uv(raw,'FP1-F7',2,12)
    assert len(x)==2560 and np.allclose(x,15.)
    assert np.allclose(siena_uv(raw,'FP2-F8',2,12),12.)
    with pytest.raises(ValueError):siena_uv(raw,'FP1-C3',2,12)

def test_chb_annotation_selects_only_seizure_file():
    s='''File Name: chb04_01.edf
Number of Seizures in File: 0
File Name: chb04_05.edf
Number of Seizures in File: 1
Seizure Start Time: 7804 seconds
Seizure End Time: 7853 seconds
'''
    assert chb_candidates(s)==[('chb04_05.edf',[(7804.,7853.)])]

def test_missing_inputs_cannot_be_reported_complete(tmp_path):
    record=run('siena',['PN00'],tmp_path/'edf',tmp_path/'result')
    assert record['status']=='INCOMPLETE'
    assert not (tmp_path/'result'/'case_paired.csv').exists()
    assert json.loads((tmp_path/'result'/'audit.json').read_text())['n_independent_subjects']==0

def test_summary_does_not_claim_unrun_data(tmp_path):
    summarize(tmp_path,tmp_path/'summary.json')
    r=json.loads((tmp_path/'summary.json').read_text())
    assert all(x['status']=='NOT RUN' for x in r['datasets'])

def test_siena_synthetic_pipeline_no_fake_claims(tmp_path,monkeypatch):
    """Run actual feature calculations on synthetic signal, with mocked EDF only."""
    p=tmp_path/'edf'/'PN00';p.mkdir(parents=True)
    (p/'Seizures-list-PN00.txt').write_text(SIENA_SAMPLE,encoding='utf-8')
    (p/'PN00-1.edf').write_bytes(b'0       '+b' '*1024)
    class FakeRaw:
        ch_names=['Fp1','F7','Fp2','F8']
        info={'sfreq':512.}
        n_times=2605*512
        def get_data(self,picks,start,stop):
            t=np.arange(start,stop)/512.
            mult=np.where((t>=1143)&(t<1213),3.,1.)
            sig=np.sin(2*np.pi*8*t)*15e-6*mult
            return np.array([sig if x in ('Fp1','Fp2') else np.zeros_like(sig) for x in picks])
        def close(self):pass
    import mne
    monkeypatch.setattr(mne.io,'read_raw_edf',lambda *a,**kw:FakeRaw())
    record=run('siena',['PN00'],tmp_path/'edf',tmp_path/'res')
    assert record['status']=='COMPLETE'
    assert record['n_independent_subjects']==1
    assert record['n_channel_epoch_rows']==8
    import csv
    with (tmp_path/'res'/'case_paired.csv').open(encoding='utf-8-sig') as f:
        paired=list(csv.DictReader(f))
    assert len(paired)==2
    assert all(float(r['ratio_rms_uv'])>2 for r in paired)
