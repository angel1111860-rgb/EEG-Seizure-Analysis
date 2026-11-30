"""Cohort matched-control EEG analysis: eight *distinct* CHB-MIT cases.

Not a seizure detector; epoch labels come only from official annotations.
Results are observational and not diagnostic. Never treat 3 controls as 3 people.
"""
from __future__ import annotations
import argparse
import csv
import json
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import mne
import numpy as np
from config import (CASES,CHANNELS,WINDOW_SECONDS,CONTROLS_PER_CASE,
                    GUARD_SECONDS,DATASET_URL,BASE_DIR,BANDS)
from signal_analysis import parse_annotation,select_epochs,extract_uv,features


def save_csv(path:Path,rows:list[dict]):
    if not rows:
        raise ValueError('Refusing to save empty results')
    with path.open('w',newline='',encoding='utf-8-sig') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)


def aggregate(epochs:list[dict],case_ids:list[str],channels:list[str]) -> list[dict]:
    out=[]
    for case in case_ids:
        for ch in channels:
            group=[r for r in epochs if r['case_id']==case and r['channel']==ch]
            s=[r for r in group if r['segment']=='Seizure']
            c=[r for r in group if r['segment']=='Control']
            if len(s)!=1 or len(c)!=CONTROLS_PER_CASE:
                raise ValueError(f'Matched group not complete: {case}/{ch} ictal={len(s)}, controls={len(c)}')
            row={'case_id':case,'edf_file':s[0]['edf_file'],'channel':ch,
                 'n_ictal':len(s),'n_controls':len(c)}
            keys=['rms_uv','peak_to_peak_uv','total_0_5_40_power_uv2']+[
                f'{b}_{kind}' for b in BANDS for kind in ['power_uv2','relative_power']]
            for key in keys:
                ictal=float(s[0][key]);control=float(np.mean([float(r[key]) for r in c]))
                row[f'seizure_{key}']=ictal
                row[f'control_mean_{key}']=control
                row[f'difference_{key}']=ictal-control
                row[f'ratio_{key}']=float(ictal/control) if control>0 else float('nan')
            out.append(row)
    return out


def plot_cohort(paired:list[dict],out:Path):
    colors=('#246b9c','#d67146')
    channels=sorted(set(r['channel'] for r in paired))
    fig,axes=plt.subplots(1,len(channels),figsize=(6*len(channels),5),squeeze=False)
    for ax,ch in zip(axes[0],channels):
        rows=[r for r in paired if r['channel']==ch]
        for r in rows:
            a=r['control_mean_rms_uv']; b=r['seizure_rms_uv']
            ax.plot([0,1],[a,b],color='#8c99a6',alpha=.75,lw=1.2)
            ax.scatter([0,1],[a,b],color=colors,s=38,zorder=3)
            ax.annotate(r['case_id'],(.5,np.sqrt(a*b) if a>0 and b>0 else (a+b)/2),fontsize=8,ha='center')
        ax.set_xticks([0,1],['Matched controls (mean)','Seizure'])
        ax.set_yscale('log');ax.set_ylabel('RMS amplitude (uV, log scale)')
        ax.set_title(ch);ax.grid(alpha=.2,which='both')
    fig.suptitle('Within-record matched amplitude comparisons (case is unit)')
    fig.tight_layout()
    fig.savefig(out/'case_paired_rms.png',dpi=160);plt.close(fig)

    fig,axes=plt.subplots(1,len(channels),figsize=(6*len(channels),4.5),squeeze=False)
    for ax,ch in zip(axes[0],channels):
        rs=[r for r in paired if r['channel']==ch]
        x=np.arange(len(rs));ratios=[r['ratio_rms_uv'] for r in rs]
        ax.bar(x,ratios,color=['#cb724b' if n>=1 else '#387f96' for n in ratios])
        ax.axhline(1,color='#555',lw=1,linestyle='--');ax.set_xticks(x,[r['case_id'] for r in rs],rotation=45)
        ax.set_ylabel('Seizure / mean control RMS');ax.set_title(ch);ax.grid(axis='y',alpha=.18)
    fig.suptitle('Per-case RMS ratio; 1 means equal amplitude')
    fig.tight_layout();fig.savefig(out/'case_rms_ratios.png',dpi=160);plt.close(fig)

    fig,axes=plt.subplots(1,len(channels),figsize=(6*len(channels),5),squeeze=False)
    for ax,ch in zip(axes[0],channels):
        rows=[r for r in paired if r['channel']==ch]
        mat=np.array([[r[f'difference_{band}_relative_power'] for band in BANDS] for r in rows])
        lim=max(.05,float(np.max(np.abs(mat))))
        im=ax.imshow(mat,aspect='auto',cmap='coolwarm',vmin=-lim,vmax=lim)
        ax.set_xticks(range(len(BANDS)),list(BANDS))
        ax.set_yticks(range(len(rows)),[r['case_id'] for r in rows]);ax.set_title(ch)
        fig.colorbar(im,ax=ax,shrink=.75,label='Seizure - control relative power')
    fig.suptitle('Frequency composition change (not raw power magnitude)')
    fig.tight_layout();fig.savefig(out/'case_relative_band_heatmap.png',dpi=160);plt.close(fig)


def analyze(data_dir:Path,out_dir:Path,case_ids:list[str],channels:list[str],allow_partial:bool=False):
    out_dir.mkdir(parents=True,exist_ok=True)
    audit=[];epoch_rows=[];complete=[]
    for case in case_ids:
        edf=CASES[case]
        f=data_dir/case/edf
        summary=data_dir/case/f'{case}-summary.txt'
        status={'case_id':case,'edf_file':edf,'status':'not_started','reason':''}
        if not f.is_file() or not summary.is_file():
            status.update(status='missing_input',reason=f'Need {f} and {summary}')
            audit.append(status)
            continue
        try:
            intervals=parse_annotation(summary.read_text(encoding='utf-8-sig'),edf)
            raw=mne.io.read_raw_edf(str(f),preload=False,verbose='ERROR')
            try:
                sf=float(raw.info['sfreq'])
                epochs=select_epochs(intervals,raw.n_times/sf,WINDOW_SECONDS,CONTROLS_PER_CASE,GUARD_SECONDS)
                missing=[ch for ch in channels if ch.upper() not in {x.upper() for x in raw.ch_names}]
                if missing:
                    raise ValueError(f'Missing requested channels {missing}; no silent substitution')
                case_rows=[]
                for ch in channels:
                    for i,ep in enumerate(epochs):
                        x=extract_uv(raw,ch,ep)
                        expected=int(round(WINDOW_SECONDS*sf))
                        if len(x)!=expected:
                            raise ValueError(f'Expected {expected} samples, got {len(x)}')
                        d=features(x,sf)
                        case_rows.append({'case_id':case,'edf_file':edf,'channel':ch,
                                'segment':ep.label,'window_id':0 if ep.label=='Seizure' else i,
                                'start_s':ep.start_s,'end_s':ep.end_s,'sfreq_hz':sf,
                                'n_samples':len(x),**d})
                epoch_rows.extend(case_rows)
                status.update(status='ok',n_seizure_intervals=len(intervals),
                              official_intervals=intervals,n_epoch_rows=len(case_rows),
                              channels=channels,edf_bytes=f.stat().st_size)
                complete.append(case)
            finally:
                raw.close()
        except (OSError,ValueError,RuntimeError,KeyError) as exc:
            status.update(status='error',reason=str(exc))
        audit.append(status)
        print(f"{case}: {status['status']} {status.get('reason','')}",flush=True)
    record={'status':'INCOMPLETE','data_type':'REAL_CHB_MIT_EEG',
        'dataset_url':DATASET_URL,'processed_at_utc':datetime.now(timezone.utc).isoformat(),
        'required_cases':case_ids,'completed_cases':complete,'channels':channels,
        'window_seconds':WINDOW_SECONDS,'controls_per_case':CONTROLS_PER_CASE,
        'seizure_margin_seconds':GUARD_SECONDS,
        'selection':'Central 10s of first eligible annotated seizure; three evenly spread eligible control windows per EDF; same channels and lengths',
        'annotation':'Labels from official published summary, not model predictions',
        'signal_processing':'Raw signal, no filtering, Welch PSD Hann 4s 50% overlap; uV for amplitude, uV^2 band power',
        'unit_of_analysis':'One distinct CHB case per channel; controls averaged within case. Multiple controls are NOT independent participants.',
        'packages':{p:version(p) for p in ['numpy','scipy','mne','matplotlib']},
        'audit':audit,
        'limitations':['Same-patient nonictal controls, not healthy subjects',
                       'Observational differences do not establish causation or diagnosis',
                       'No artifact rejection; sleep and movement state not controlled',
                       'Case chb21 not included as it duplicates a person from chb01']}
    if not complete:
        (out_dir/'audit.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
        raise RuntimeError('No cases analyzed. See results_real/audit.json; download data first.')
    paired=aggregate(epoch_rows,complete,channels)
    save_csv(out_dir/'epoch_features.csv',epoch_rows)
    save_csv(out_dir/'case_paired.csv',paired)
    plot_cohort(paired,out_dir)
    record['status']=('COMPLETE' if (len(complete)==len(case_ids)==len(CASES) and set(case_ids)==set(CASES))
                      else 'PILOT_SUBSET' if len(complete)==len(case_ids)
                      else 'PARTIAL')
    (out_dir/'audit.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
    if record['status']=='PARTIAL' and not allow_partial:
        print('PARTIAL dataset; graphics generated but NOT a completed submission.',flush=True)
        raise RuntimeError('Missing or failed required cases; see audit.json; rerun after fixing. Use --allow-partial only to inspect interim outputs.')
    from report_generator import make_report
    make_report(out_dir,paired,record)
    print(f"DONE: {len(complete)}/{len(case_ids)} cases, {len(channels)} channels, "
          f"{len(epoch_rows)} epochs, {len(paired)} patient-channel pairs. {record['status']}")
    return record


def main():
    p=argparse.ArgumentParser(description='Within-case matched CHB-MIT EEG comparisons')
    p.add_argument('--cases',nargs='+',choices=list(CASES),default=list(CASES))
    p.add_argument('--channels',nargs='+',default=list(CHANNELS))
    p.add_argument('--data-dir',type=Path,default=BASE_DIR/'data')
    p.add_argument('--out',type=Path,default=BASE_DIR/'results_real')
    p.add_argument('--allow-partial',action='store_true',help='Only for inspection, never completed final cohort')
    a=p.parse_args()
    analyze(a.data_dir,a.out,a.cases,a.channels,a.allow_partial)
if __name__=='__main__':main()
