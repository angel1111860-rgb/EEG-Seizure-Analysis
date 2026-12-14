#!/usr/bin/env python3
"""Validate and visualize the uploaded completed EEG cohort results.

This script intentionally DOES NOT simulate EDFs, infer seizure labels, or pool
CHB-MIT and Siena statistics. It checks a completed baseline (8 CHB cases),
an additional CHB group (2 cases), and a Siena group (2 cases) from saved real
CSV outputs, then regenerates four figures offline for a short presentation.
"""
from __future__ import annotations
import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path
from statistics import mean, median
import math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager

CHANNELS=('FP1-F7','FP2-F8')
SOURCE_FOLDERS=(('CHB-MIT 기존','results_real'),('CHB-MIT 추가','results_chb_expanded'),('Siena','results_siena'))
BANDS=('delta','theta','alpha','beta','gamma')


def load_csv(path: Path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        rows=list(csv.DictReader(f))
    if not rows: raise ValueError('Empty results: '+str(path))
    return rows


def verify_group(folder:Path, expected_n:int):
    audit=json.loads((folder/'audit.json').read_text(encoding='utf-8-sig'))
    if audit.get('status')!='COMPLETE':
        raise ValueError(f'{folder.name}: status != COMPLETE: {audit.get("status")}')
    paired=load_csv(folder/'case_paired.csv')
    epochs=load_csv(folder/'epoch_features.csv')
    cases=sorted({r['case_id'] for r in paired})
    if len(cases)!=expected_n: raise ValueError(f'{folder.name}: {len(cases)} subjects; expected {expected_n}')
    if len(paired)!=expected_n*2 or len(epochs)!=expected_n*2*4:
        raise ValueError(f'{folder.name}: invalid pair or epoch counts')
    completed=set(audit.get('completed_cases',audit.get('completed',[])))
    if completed!=set(cases): raise ValueError('Audit and CSV subject mismatch')
    by_key=defaultdict(list)
    checks=0
    for row in epochs:
        key=(row['case_id'],row['channel'])
        if key[1] not in CHANNELS or key[0] not in cases: raise ValueError('Unexpected subject/channel')
        by_key[key].append(row)
        fs=float(row['sfreq_hz'])
        assert math.isfinite(fs) and fs>0
        if int(row['n_samples'])!=round(10*fs): raise ValueError(f'{key}: wrong number of samples')
        if not math.isclose(float(row['end_s'])-float(row['start_s']),10,abs_tol=1e-5):
            raise ValueError(f'{key}: wrong epoch length')
        if any(not 0<=float(row[f'{b}_relative_power'])<=1 for b in BANDS):
            raise ValueError(f'{key}: invalid relative power')
        if not math.isfinite(float(row['rms_uv'])): raise ValueError('Nonfinite RMS')
        checks+=4
    for row in paired:
        key=(row['case_id'],row['channel'])
        source=by_key[key]
        seiz=[r for r in source if r['segment']=='Seizure']
        contr=[r for r in source if r['segment']=='Control']
        if (len(seiz),len(contr))!=(1,3) or int(row['n_ictal'])!=1 or int(row['n_controls'])!=3:
            raise ValueError(f'{key}: wrong seizure/control numbers')
        controls=[float(x['rms_uv']) for x in contr]
        act=float(seiz[0]['rms_uv'])
        control_mean=mean(controls)
        def eq(a,b): return math.isclose(float(a),float(b),rel_tol=1e-9,abs_tol=1e-9)
        if not all((eq(row['seizure_rms_uv'],act),eq(row['control_mean_rms_uv'],control_mean),
                    eq(row['ratio_rms_uv'],act/control_mean),
                    eq(row['difference_rms_uv'],act-control_mean))):
            raise ValueError(f'{key}: inconsistent RMS calculations')
        checks+=4
        for b in BANDS:
            field=f'{b}_relative_power'
            sa=float(seiz[0][field]);co=mean(float(x[field]) for x in contr)
            if not all((eq(row['seizure_'+field],sa),eq(row['control_mean_'+field],co),
                        eq(row['difference_'+field],sa-co))):
                raise ValueError(f'{key}: inconsistent {b} relative-power calculations')
            checks+=3
        # Same 10-s data windows must not overlap each other within one channel.
        intervals=sorted((float(r['start_s']),float(r['end_s'])) for r in source)
        for prev,nxt in zip(intervals,intervals[1:]):
            if prev[1] > nxt[0]+1e-6: raise ValueError(f'{key}: overlapping windows')
        checks+=3
    for cid in cases:
        def slots(ch):
            return sorted((r['segment'],float(r['start_s']),float(r['end_s'])) for r in by_key[(cid,ch)])
        if slots(CHANNELS[0])!=slots(CHANNELS[1]):
            raise ValueError(f'{cid}: two channels selected different times')
        checks+=1
    return dict(audit=audit,paired=paired,epochs=epochs,cases=cases,checks=checks)


def counts(rows):
    out={}
    for ch in CHANNELS:
        r=[x for x in rows if x['channel']==ch]
        ratios=[float(x['ratio_rms_uv']) for x in r]
        d=[100*float(x['difference_delta_relative_power']) for x in r]
        out[ch]={'n':len(r),'rms_increase':sum(x>1 for x in ratios),
                 'median_rms_ratio':median(ratios),'delta_relative_increase':sum(x>0 for x in d)}
    return out


def configure_fonts():
    found={x.name for x in font_manager.fontManager.ttflist}
    for font in ('NanumSquare','NanumGothic','Noto Sans CJK KR','AppleGothic'):
        if font in found: plt.rcParams['font.family']=font;break
    plt.rcParams['axes.unicode_minus']=False
    plt.rcParams['figure.facecolor']='white'
    plt.rcParams['axes.spines.top']=False
    plt.rcParams['axes.spines.right']=False


def save_rms_chart(rows,order,out,title,limit=None):
    fig,ax=plt.subplots(figsize=(9.1,4.55))
    y=np.arange(len(order),dtype=float)
    h=.36
    colors=['#008e9b','#f18c56']
    for j,ch in enumerate(CHANNELS):
        lookup={r['case_id']:float(r['ratio_rms_uv']) for r in rows if r['channel']==ch}
        vals=np.array([lookup[c] for c in order])
        pos=y+(j-.5)*h
        ax.barh(pos,vals,height=h*.93,color=colors[j],label=ch,zorder=3)
        for yy,v in zip(pos,vals):
            ax.text(v+.065,yy,f'{v:.2f}',va='center',fontsize=8,color='#223147')
    ax.axvline(1,ls='--',lw=1.2,color='#55647b',alpha=.85,label='발작/비발작 동일')
    ax.set_yticks(y,order)
    ax.invert_yaxis()
    ax.set_xlabel('발작 RMS / 같은 사례의 비발작 RMS 평균  (1보다 크면 증가)',fontsize=10)
    ax.grid(axis='x',color='#a5b4c3',alpha=.28,zorder=0)
    if limit: ax.set_xlim(0,limit)
    else: ax.set_xlim(0,max(float(r['ratio_rms_uv']) for r in rows)*1.22)
    ax.set_title(title,loc='left',fontsize=15,fontweight='bold',pad=12)
    ax.legend(frameon=False,ncol=3,loc='lower right',fontsize=9)
    fig.tight_layout(pad=1.1)
    fig.savefig(out,dpi=185,facecolor='white')
    plt.close(fig)


def save_delta_chart(chb,siena,out):
    fig,axes=plt.subplots(1,2,figsize=(12.2,4.7),gridspec_kw={'width_ratios':[2.5,1]})
    for ax, rows, order, name in [
            (axes[0],chb,sorted({r['case_id'] for r in chb}),'CHB-MIT | 10개 사례'),
            (axes[1],siena,['PN00','PN03'],'Siena | 2개 사례')]:
        x=np.arange(len(order));w=.36
        for j,ch in enumerate(CHANNELS):
            lookup={r['case_id']:100*float(r['difference_delta_relative_power']) for r in rows if r['channel']==ch}
            ys=[lookup[c] for c in order]
            ax.bar(x+(j-.5)*w,ys,width=w,color=['#008e9b','#f18c56'][j],label=ch,zorder=3)
        ax.axhline(0,lw=1.1,color='#364d63')
        ax.set_xticks(x,order,rotation=30 if len(order)>6 else 0,fontsize=8)
        ax.set_title(name,fontsize=13,fontweight='bold',loc='left')
        ax.set_ylim(-70,45)
        ax.grid(axis='y',alpha=.18,zorder=0)
        if ax is axes[0]:ax.set_ylabel('델타 상대 파워 변화  (발작 - 비발작, %p)')
        if ax is axes[1]:ax.legend(frameon=False,fontsize=9,loc='upper right')
    fig.suptitle('진폭 증가와 델타파 상대 비중 증가는 같은 현상이 아니다',fontsize=15,fontweight='bold',y=1.03)
    fig.tight_layout()
    fig.savefig(out,dpi=185,bbox_inches='tight',facecolor='white')
    plt.close(fig)


def save_sensitivity(existing_epochs,out):
    key=('chb13','FP2-F8')
    rows=[r for r in existing_epochs if (r['case_id'],r['channel'])==key]
    ictal=[float(r['rms_uv']) for r in rows if r['segment']=='Seizure'][0]
    control=[float(r['rms_uv']) for r in rows if r['segment']=='Control']
    ratios=[ictal/mean(control),ictal/median(control)]
    fig,ax=plt.subplots(figsize=(7.4,3.7))
    bars=ax.bar(['평균을 기준으로','중앙값을 기준으로'],ratios,width=.5,color=['#008e9b','#f18c56'])
    ax.axhline(1,color='#4b5d70',ls='--',lw=1.1)
    for b,v in zip(bars,ratios):
        ax.text(b.get_x()+b.get_width()/2,v+.08,f'{v:.2f}배',ha='center',fontsize=16,fontweight='bold')
    ax.set_ylim(0,2.6)
    ax.set_ylabel('발작 RMS / 비발작 대표값')
    ax.set_title('chb13 · FP2-F8 | 같은 신호, 다른 비교 기준',loc='left',fontsize=14,fontweight='bold')
    ax.grid(axis='y',alpha=.18)
    fig.tight_layout()
    fig.savefig(out,dpi=185,facecolor='white')
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description='결과 CSV 검산 및 발표 그래프 재생성; EDF 재다운로드 없음')
    parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parent)
    parser.add_argument('--out',type=Path,default=None)
    parser.add_argument('--verify-only',action='store_true')
    args=parser.parse_args()
    root=args.root.resolve();out=(args.out or (root/'figures_final')).resolve()
    baseline=verify_group(root/'results_real',8)
    extra=verify_group(root/'results_chb_expanded',2)
    siena=verify_group(root/'results_siena',2)
    if set(baseline['cases'])&set(extra['cases']):raise ValueError('Overlap between CHB old/additional subjects')
    chb=baseline['paired']+extra['paired']
    if len({r['case_id'] for r in chb})!=10:raise ValueError('CHB case count != 10')
    summary={
      'status':'VERIFIED_FROM_UPLOADED_CSV',
      'note':'Original EDF files were not independently reprocessed by this report script.',
      'data_sources':2,'case_ids_total':12,'n_channel_epochs':sum(len(g['epochs']) for g in [baseline,extra,siena]),
      'n_channel_seizure_epochs':24,'n_channel_control_epochs':72,
      'checks_passed':sum(g['checks'] for g in [baseline,extra,siena]),
      'chbmit':{'n_cases':10,'channels':counts(chb),'case_ids':sorted({r['case_id'] for r in chb})},
      'siena':{'n_cases':2,'channels':counts(siena['paired']),'case_ids':siena['cases']},
      'baseline':{'n_cases':8,'channels':counts(baseline['paired'])},
      'chb_added':{'n_cases':2,'channels':counts(extra['paired'])},
      'source_dirs':['results_real','results_chb_expanded','results_siena'],
      'exclude':'results_siena_backup (PARTIAL; duplicate PN00)',
      'limitations':['Unfiltered artifacts and sleep states','One annotated recording and one seizure epoch per selected case',
                     'CHB-MIT and Siena analysed separately, not pooled',
                     'No prediction, causal inference, or diagnostic performance assessment']}
    print('검산 통과:',summary['checks_passed'],'개 계산·구조 확인')
    print('실제 결과:',summary['case_ids_total'],'개 사례 /',summary['data_sources'],'개 공개 DB /',summary['n_channel_epochs'],'개 채널별 EEG 구간')
    for label,rows in [('CHB-MIT (10)',chb),('Siena (2)',siena['paired'])]:
        print(label,counts(rows))
    if not args.verify_only:
        out.mkdir(parents=True,exist_ok=True)
        configure_fonts()
        order=sorted({r['case_id'] for r in chb})
        save_rms_chart(chb,order,out/'01_CHB10_RMS.png','CHB-MIT 10개 사례의 발작 / 비발작 RMS 비율',limit=5.4)
        save_rms_chart(siena['paired'],siena['cases'],out/'02_Siena2_RMS.png','Siena 데이터 2개 사례의 RMS 비율',limit=6.1)
        save_delta_chart(chb,siena['paired'],out/'03_델타상대비중_분리비교.png')
        save_sensitivity(baseline['epochs'],out/'04_평균중앙값_민감도.png')
        (root/'final_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
        print('그래프 생성:',out)
    return summary

if __name__=='__main__':main()
