"""Independent-data EEG extension (CHB-MIT + Siena): annotated 10-s matched windows.

IMPORTANT: This program refuses to report new real results without local EDF and
annotation files. Each database is analysed *separately*, never silently pooled.
"""
from __future__ import annotations
import argparse
import csv
import json
import re
import urllib.request
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
import mne
import numpy as np
from config import CASES as ORIGINAL_CASES, BANDS, WINDOW_SECONDS, CONTROLS_PER_CASE, GUARD_SECONDS
from signal_analysis import parse_annotation, select_epochs, features, extract_uv
from cohort_analysis import aggregate, save_csv, plot_cohort

CHB_URL='https://physionet.org/files/chbmit/1.0.0'
SIENA_URL='https://physionet.org/files/siena-scalp-eeg/1.0.0'
SIENA_SUBJECTS=('PN00','PN01','PN03','PN05','PN06','PN07','PN09','PN10',
                'PN11','PN12','PN13','PN14','PN16','PN17')
# chb21 is an additional recording of the individual already represented by chb01.
NEW_CHB_CASES=tuple(f'chb{i:02d}' for i in range(1,25)
                    if i!=21 and f'chb{i:02d}' not in ORIGINAL_CASES)
CHANNELS=('FP1-F7','FP2-F8')


def hours(s: str) -> int:
    """Siena times use HH.MM.SS (and sometimes times after midnight)."""
    m=re.fullmatch(r'\s*(\d{1,2})\.(\d{2})\.(\d{2})\s*',s)
    if not m: raise ValueError(f'Bad HH.MM.SS time: {s!r}')
    h,mi,sec=map(int,m.groups())
    if mi>=60 or sec>=60 or h>48: raise ValueError(f'Invalid clock: {s!r}')
    return h*3600+mi*60+sec


def siena_events(text: str) -> tuple[dict[str,list[tuple[float,float]]],list[dict]]:
    """Parse official Siena seizure lists using per-file registration start time.

    Malformed/out-of-record events are recorded and excluded, NOT auto-corrected.
    """
    anchors=list(re.finditer(r'(?im)^\s*Seizure\s+n\s+\d+\s*$',text))
    grouped=defaultdict(list)
    rejected=[]
    for i,match in enumerate(anchors):
        block=text[match.end():anchors[i+1].start() if i+1<len(anchors) else len(text)]
        def field(name):
            m=re.search(r'(?im)^\s*'+re.escape(name)+r'\s*:\s*(.*?)\s*$',block)
            if not m: raise ValueError(f'Missing {name} for {match.group().strip()}')
            return m.group(1)
        edf=field('File name')
        if not re.fullmatch(r'PN\d{2}-\d+\.edf',edf,re.I):
            raise ValueError(f'Unexpected EDF name: {edf}')
        start=hours(field('Registration start time'))
        end=hours(field('Registration end time'))
        event_s=hours(field('Seizure start time'))
        event_e=hours(field('Seizure end time'))
        # Times can wrap at midnight; only roll forward when the source clock is
        # earlier than the registration start; never invent a different seizure.
        if end<start: end+=86400
        if event_s<start: event_s+=86400
        if event_e<event_s: event_e+=86400
        rel=(float(event_s-start),float(event_e-start))
        duration=end-start
        if duration<=0 or rel[0]<0 or rel[1]>duration or rel[1]<=rel[0]:
            rejected.append({'file':edf,'interval':rel,'reason':'outside official recording limits'})
            continue
        grouped[edf].append(rel)
    if not anchors: raise ValueError('No recognized seizure blocks in Siena annotation')
    for edf,ints in grouped.items():
        ints.sort()
        if any(ints[i][1]>ints[i+1][0] for i in range(len(ints)-1)):
            raise ValueError(f'Overlapping official seizure intervals: {edf}')
    return dict(grouped),rejected


def chb_candidates(text:str) -> list[tuple[str,list[tuple[float,float]]]]:
    """Select seizure-containing EDF files in *annotation order*, not result order."""
    names=re.findall(r'File Name:\s*([^\s]+)',text)
    return [(name,iv) for name in names
            if (iv:=parse_annotation(text,name)) and any(e-s>=WINDOW_SECONDS for s,e in iv)]


def download(url:str,dest:Path):
    if dest.exists() and dest.stat().st_size>100:
        return 'already present'
    dest.parent.mkdir(parents=True,exist_ok=True)
    partial=dest.with_suffix(dest.suffix+'.partial')
    try:
        req=urllib.request.Request(url,headers={'User-Agent':'Biology-EEG-education-extension/1.0'})
        with urllib.request.urlopen(req,timeout=180) as response,partial.open('wb') as f:
            import shutil
            shutil.copyfileobj(response,f,length=1024*1024)
        if partial.stat().st_size<100: raise ValueError(f'Download too small: {url}')
        if dest.suffix.lower()=='.edf':
            with partial.open('rb') as f:
                if f.read(8).strip()!=b'0': raise ValueError(f'Invalid EDF header {url}')
        partial.replace(dest)
        return 'downloaded'
    except BaseException:
        partial.unlink(missing_ok=True)
        raise


def prepare_one(dataset:str,subject:str,root:Path) -> dict:
    base=CHB_URL if dataset=='chbmit' else SIENA_URL
    folder=root/subject
    ann_name=(f'{subject}-summary.txt' if dataset=='chbmit'
              else f'Seizures-list-{subject}.txt')
    ann=folder/ann_name
    status={'subject':subject,'status':'incomplete'}
    try:
        download(f'{base}/{subject}/{ann_name}',ann)
        content=ann.read_text(encoding='utf-8-sig')
        candidates=(chb_candidates(content) if dataset=='chbmit'
                    else [(edf,iv) for edf,iv in siena_events(content)[0].items()
                          if any(e-s>=WINDOW_SECONDS for s,e in iv)])
        if not candidates: raise ValueError('No annotated eligible seizure')
        # One EDF per distinct subject. No selection based on measured RMS.
        edf=candidates[0][0]
        dest=folder/edf
        status.update(edf=edf,download=download(f'{base}/{subject}/{edf}',dest),status='ready')
    except (OSError,ValueError,RuntimeError,Exception) as exc:
        status.update(status='error',reason=str(exc))
    return status


def siena_uv(raw, channel:str, start_s:float, end_s:float) -> np.ndarray:
    """Derive identical bipolar montage from Siena's referential electrodes.

    CHB EDF already stores FP1-F7 / FP2-F8 as bipolar channels. Siena stores
    Fp1, F7, Fp2 and F8 as separate channels: subtract before feature calc.
    """
    up,down=channel.upper().split('-')
    def normalize(x):
        return re.sub(r'[^a-zA-Z0-9]','',x).upper().removeprefix('EEG')
    names={normalize(name):name for name in raw.ch_names}
    if up not in names or down not in names:
        raise ValueError(f'Cannot construct {channel}: required electrodes {up}, {down} absent')
    sf=float(raw.info['sfreq'])
    a,b=round(start_s*sf),round(end_s*sf)
    if a<0 or b>raw.n_times or b<=a: raise ValueError('Truncated Siena epoch')
    samples=raw.get_data(picks=[names[up],names[down]],start=a,stop=b)
    if samples.shape!=(2,b-a) or not np.isfinite(samples).all():
        raise ValueError('Invalid Siena samples')
    return (samples[0]-samples[1])*1e6


def analyze_one(dataset:str,subject:str,folder:Path) -> tuple[list[dict],dict]:
    ann=folder/(f'{subject}-summary.txt' if dataset=='chbmit' else f'Seizures-list-{subject}.txt')
    status={'subject':subject,'status':'incomplete'}
    if not ann.exists(): return [],dict(status,status='missing_annotation')
    source=ann.read_text(encoding='utf-8-sig')
    if dataset=='chbmit':
        candidates=chb_candidates(source)
        rejected=[]
    else:
        groups,rejected=siena_events(source)
        candidates=[(edf,ivs) for edf,ivs in groups.items()
                    if any(e-s>=WINDOW_SECONDS for s,e in ivs)]
    if not candidates: return [],dict(status,status='no_eligible_seizure',rejected=rejected)
    # Prefer the first *available* EDF among annotated candidates. Each subject
    # contributes at most one recording, and no choices are made from EEG values.
    choices=[(edf,ivs) for edf,ivs in candidates if (folder/edf).is_file()]
    if not choices: return [],dict(status,status='missing_edf',candidates=[c[0] for c in candidates])
    edf,intervals=choices[0]
    raw=mne.io.read_raw_edf(str(folder/edf),preload=False,verbose='ERROR')
    try:
        fs=float(raw.info['sfreq'])
        selected=select_epochs(intervals,raw.n_times/fs,WINDOW_SECONDS,
                               CONTROLS_PER_CASE,GUARD_SECONDS)
        rows=[]
        for ch in CHANNELS:
            for i,ep in enumerate(selected):
                x=(extract_uv(raw,ch,ep) if dataset=='chbmit'
                   else siena_uv(raw,ch,ep.start_s,ep.end_s))
                if len(x)!=round(WINDOW_SECONDS*fs):
                    raise ValueError('Unexpected epoch length')
                row=dict(dataset=dataset,case_id=subject,edf_file=edf,channel=ch,
                         segment=ep.label,window_id=(0 if ep.label=='Seizure' else i),
                         start_s=ep.start_s,end_s=ep.end_s,sfreq_hz=fs,
                         n_samples=len(x),**features(x,fs))
                rows.append(row)
        status.update(status='ok',edf_file=edf,n_epochs=len(rows),
                      seizure_intervals=len(intervals),rejected_annotations=rejected,
                      montage=('existing bipolar EDF' if dataset=='chbmit' else 'Fp1-F7 / Fp2-F8 electrode subtraction'))
        return rows,status
    finally:
        raw.close()


def run(dataset:str,subjects:list[str],root:Path,out:Path,fetch:bool=False)->dict:
    out.mkdir(parents=True,exist_ok=True)
    audit=[];rows=[]
    if len(subjects)!=len(set(subjects)):raise ValueError('Duplicate subject IDs')
    if dataset=='chbmit' and 'chb01' in subjects and 'chb21' in subjects:
        raise ValueError('chb01 and chb21 are the same person. Do not double-count.')
    for subject in subjects:
        if fetch:
            res=prepare_one(dataset,subject,root)
            if res['status']!='ready':
                audit.append(res);continue
        try:
            rr,status=analyze_one(dataset,subject,root/subject)
            rows.extend(rr);audit.append(status)
        except (OSError,ValueError,RuntimeError,KeyError) as e:
            audit.append({'subject':subject,'status':'error','reason':str(e)})
        print(dataset,subject,audit[-1]['status'],audit[-1].get('reason',''),flush=True)
    done=[a['subject'] for a in audit if a['status']=='ok']
    state=('COMPLETE' if len(done)==len(subjects) else 'PARTIAL' if done else 'INCOMPLETE')
    record=dict(status=state,dataset=dataset,dataset_source=(CHB_URL if dataset=='chbmit' else SIENA_URL),
                requested=subjects,completed=done,n_independent_subjects=len(done),
                n_channel_epoch_rows=len(rows),channels=list(CHANNELS),
                created_utc=datetime.now(timezone.utc).isoformat(),
                control_policy='3 same-file 10s nonictal controls; exclude all seizure +/-120s',
                subject_unit='One annotated recording per unique subject, two channels',
                limitations=['Source cohorts analysed separately; never pool unadjusted groups',
                             'No artifact/sleep state filtering, no diagnosis or causality',
                             'Siena referential channels are subtracted to form bipolar FP1-F7 and FP2-F8'],
                audit=audit)
    (out/'audit.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
    if rows:
        paired=aggregate(rows,done,list(CHANNELS))
        save_csv(out/'epoch_features.csv',rows)
        save_csv(out/'case_paired.csv',paired)
        plot_cohort(paired,out)
    if state!='COMPLETE':
        print('NOT FINAL: incomplete inputs or exclusions. See audit.json. New counts may not be claimed.',flush=True)
    else:
        print(f'COMPLETE: {len(done)} subjects; {len(rows)} 10-s channel epochs.',flush=True)
    return record


def summarize(root:Path,out:Path):
    """Report each data source independently and flag missing results."""
    out.parent.mkdir(parents=True,exist_ok=True)
    results=[]
    for name,sub in [('CHB-MIT baseline',root/'results_real'),
                     ('CHB-MIT additional',root/'results_chb_expanded'),
                     ('Siena additional',root/'results_siena')]:
        audit=sub/'audit.json'; paired=sub/'case_paired.csv'
        if not audit.exists() or not paired.exists():
            results.append(dict(name=name,status='NOT RUN',subjects=0));continue
        a=json.loads(audit.read_text(encoding='utf-8-sig'))
        with paired.open(encoding='utf-8-sig',newline='') as f:
            prs=list(csv.DictReader(f))
        per_ch={}
        for ch in CHANNELS:
            items=[p for p in prs if p['channel']==ch]
            if items:
                rs=np.array([float(p['ratio_rms_uv']) for p in items])
                per_ch[ch]={'n_subjects':len(items),'rms_increase':int((rs>1).sum()),
                            'median_rms_ratio':float(np.median(rs))}
        subjects=len({p['case_id'] for p in prs})
        status=a.get('status','UNKNOWN')
        results.append(dict(name=name,status=status,subjects=subjects,channels=per_ch))
    out.write_text(json.dumps({'datasets':results,
       'warning':'No independent patient count is inferred by summing controls, channels or epochs. CHB and Siena results are not pooled.'},
       ensure_ascii=False,indent=2),encoding='utf-8')
    print(out.read_text(encoding='utf-8'))


def main():
    p=argparse.ArgumentParser(description='REAL two-database extension; no fabricated EEG data')
    p.add_argument('command',choices=['chbmit','siena','summary'])
    p.add_argument('--subjects',nargs='+')
    p.add_argument('--download',action='store_true',help='Fetch only one EDF per requested patient; may be large')
    p.add_argument('--data-dir',type=Path)
    p.add_argument('--out',type=Path)
    args=p.parse_args()
    here=Path(__file__).resolve().parent
    if args.command=='summary':
        summarize(here,args.out or here/'results_expansion_summary.json');return
    subjects=args.subjects or (list(NEW_CHB_CASES) if args.command=='chbmit' else list(SIENA_SUBJECTS))
    if args.command=='siena' and any(s not in SIENA_SUBJECTS for s in subjects):
        p.error('Unknown Siena patient; use official PN IDs')
    if args.command=='chbmit' and any(not re.fullmatch(r'chb(?:0[1-9]|1\d|2[0-4])',s) or s=='chb21' for s in subjects):
        p.error('Invalid CHB patient ID or duplicate chb21')
    data=args.data_dir or here/'data'/args.command
    out=args.out or here/('results_chb_expanded' if args.command=='chbmit' else 'results_siena')
    run(args.command,subjects,data,out,args.download)

if __name__=='__main__':main()
