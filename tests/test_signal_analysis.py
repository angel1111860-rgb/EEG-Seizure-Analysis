import numpy as np
import pytest
from signal_analysis import parse_annotation,select_epochs,overlaps,features,integrate_band,Epoch,extract_uv
from cohort_analysis import aggregate

SUMMARY='''File Name: a.edf\nNumber of Seizures in File: 2\nSeizure 1 Start Time: 300 seconds\nSeizure 1 End Time: 321 seconds\nSeizure 2 Start Time: 900 seconds\nSeizure 2 End Time: 930 seconds\nFile Name: b.edf\nNumber of Seizures in File: 0\n'''
def test_extract_intervals(): assert parse_annotation(SUMMARY,'a.edf')==[(300,321),(900,930)]
def test_zero_seizures(): assert parse_annotation(SUMMARY,'b.edf')==[]
def test_missing_file_fails():
    with pytest.raises(ValueError):parse_annotation(SUMMARY,'c.edf')
def test_bad_summary_rejected():
    with pytest.raises(ValueError):parse_annotation('File Name: a.edf\nNumber of Seizures in File: 1','a.edf')
def test_multiple_summary_names_dont_mix():
    assert parse_annotation(SUMMARY,'a.edf') != parse_annotation(SUMMARY,'b.edf')
def test_overlap_endpoint_semantics():
    assert not overlaps((1,3),(3,5))
    assert overlaps((1,3),(2.9,5))
def test_control_selection_count_spread():
    ee=select_epochs([(300,321),(900,930)],3600,window_s=10,n_controls=3,guard_s=120)
    assert len(ee)==4 and ee[0].label=='Seizure'
    assert ee[0].start_s>=300 and ee[0].end_s<=321
    for e in ee[1:]:
        assert e.label=='Control'
        for a,b in [(300,321),(900,930)]:
            assert not overlaps((e.start_s,e.end_s),(a-120,b+120))
    assert all(not overlaps((a.start_s,a.end_s),(b.start_s,b.end_s)) for i,a in enumerate(ee[1:]) for b in ee[2+i:])
def test_too_short_seizure_fails():
    with pytest.raises(ValueError): select_epochs([(100,106)],400)
def test_too_few_controls_fails():
    with pytest.raises(ValueError): select_epochs([(5,65)],90,window_s=10,guard_s=30)
def test_sine_rms_approx():
    t=np.arange(10*256)/256
    y=80*np.sin(2*np.pi*10*t)
    d=features(y,256)
    assert abs(d['rms_uv']-80/np.sqrt(2))<1e-6
    assert 0.90 < d['alpha_relative_power'] < 1.001
    assert d['delta_relative_power']<.01
def test_sine_frequency_delta():
    t=np.arange(10*256)/256
    d=features(12*np.sin(2*np.pi*2*t),256)
    assert d['delta_relative_power']>.9
    assert d['rms_uv']>8
    assert d['total_0_5_40_power_uv2']>0
def test_zero_signal_rejected():
    with pytest.raises(ValueError):features(np.zeros(10*256),256)
def test_nonfinite_rejected():
    x=np.zeros(10*256);x[22]=np.nan
    with pytest.raises(ValueError):features(x,256)
def test_invalid_short_rejected():
    with pytest.raises(ValueError):features(np.zeros(2*256),256)
def test_channel_extract_units():
    class Fake:
        ch_names=['FP1-F7'];info={'sfreq':256.};n_times=10000
        def get_data(self,picks,start,stop):return np.full((1,stop-start),10e-6)
    x=extract_uv(Fake(),'FP1-F7',Epoch('Seizure',10,20))
    assert len(x)==2560 and np.allclose(x,10)
def test_channel_missing_fails():
    class Fake:
        ch_names=['X'];info={'sfreq':256.};n_times=10000
    with pytest.raises(ValueError):extract_uv(Fake(),'FP1-F7',Epoch('Seizure',10,20))
def test_integrate_constant_spectrum():
    x=np.linspace(0,50,101);y=np.ones(len(x))
    assert abs(integrate_band(x,y,2,12)-10)<1e-9
def test_aggregate_three_controls_not_three_subjects():
    arr=[]
    base={'case_id':'chb01','edf_file':'chb01_03.edf','channel':'FP1-F7'}
    vals=[30,10,20,30]
    for i,amp in enumerate(vals):
        d={'segment':'Seizure' if i==0 else 'Control','rms_uv':amp,'peak_to_peak_uv':amp,
           'total_0_5_40_power_uv2':amp}
        for band in ['delta','theta','alpha','beta','gamma']:
            d[f'{band}_power_uv2']=amp;d[f'{band}_relative_power']=0.2
        arr.append({**base,**d})
    out=aggregate(arr,['chb01'],['FP1-F7'])
    assert len(out)==1 and out[0]['n_controls']==3
    assert out[0]['control_mean_rms_uv']==20 and out[0]['ratio_rms_uv']==1.5
