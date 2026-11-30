"""Reproduce all three figures embedded in the final PDF from analyzed CSV outputs.

Run on macOS / VS Code:
    ./.venv/bin/python plot_report_figures.py

No EDF download is needed for this step: it reads the actual computed CSVs.
The diagnostic or clinical validity of the signals is not inferred from figures.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np

ROOT = Path(__file__).resolve().parent
CHANNELS = ('FP1-F7', 'FP2-F8')


def load_csv(path: Path) -> list[dict]:
    if not path.is_file():
        raise FileNotFoundError(f'Missing analysis output: {path}')
    with path.open(encoding='utf-8-sig', newline='') as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError(f'Empty results: {path}')
    return rows


def choose_korean_font() -> None:
    installed = {item.name for item in font_manager.fontManager.ttflist}
    for family in ('AppleGothic', 'NanumGothic', 'Malgun Gothic', 'Noto Sans CJK KR'):
        if family in installed:
            plt.rcParams['font.family'] = family
            break
    plt.rcParams['axes.unicode_minus'] = False


def draw_figures(results_dir: Path, figures_dir: Path) -> None:
    paired = load_csv(results_dir / 'case_paired.csv')
    epochs = load_csv(results_dir / 'epoch_features.csv')
    ids = list(dict.fromkeys(row['case_id'] for row in paired))
    if len(ids) != 8 or len(paired) != 16 or len(epochs) != 64:
        raise ValueError('Expected the finished 8-case analysis: 16 paired rows and 64 epoch rows')
    paired_lookup = {(r['case_id'], r['channel']): r for r in paired}
    epoch_lookup = {}
    for row in epochs:
        epoch_lookup.setdefault((row['case_id'], row['channel']), []).append(row)
    if len(paired_lookup) != 16:
        raise ValueError('Duplicate/missing case-channel pairs detected')

    ratios = {}
    median_ratios = {}
    delta_change = {}
    for case_id in ids:
        for channel in CHANNELS:
            key = case_id, channel
            if key not in paired_lookup or key not in epoch_lookup:
                raise ValueError(f'Missing {case_id}/{channel}')
            r = paired_lookup[key]
            rows = epoch_lookup[key]
            controls = [float(x['rms_uv']) for x in rows if x['segment'] == 'Control']
            seizures = [float(x['rms_uv']) for x in rows if x['segment'] == 'Seizure']
            if len(controls) != 3 or len(seizures) != 1:
                raise ValueError(f'Expected 3 control and 1 seizure epoch: {key}')
            seizure = seizures[0]
            control_mean = float(np.mean(controls))
            recorded_ratio = float(r['ratio_rms_uv'])
            if not np.isclose(seizure / control_mean, recorded_ratio, rtol=1e-8):
                raise ValueError(f'Paired value inconsistent with epoch data: {key}')
            ratios[key] = recorded_ratio
            median_ratios[key] = seizure / float(np.median(controls))
            delta_change[key] = 100.0 * float(r['difference_delta_relative_power'])

    choose_korean_font()
    figures_dir.mkdir(parents=True, exist_ok=True)
    y = np.arange(len(ids))
    width = .34
    r1 = np.array([ratios[(case, CHANNELS[0])] for case in ids])
    r2 = np.array([ratios[(case, CHANNELS[1])] for case in ids])

    # Figure 1 in the PDF: eight case-level matched RMS ratios, both channels.
    fig, ax = plt.subplots(figsize=(10.2, 4.6))
    ax.barh(y - width / 2, r1, height=width, label=CHANNELS[0])
    ax.barh(y + width / 2, r2, height=width, label=CHANNELS[1])
    ax.axvline(1, color='0.30', ls='--', lw=1.4)
    ax.set_yticks(y, ids)
    ax.invert_yaxis()
    ax.set_xlabel('발작 RMS / 동일 사례 대조구간 평균 RMS (배)')
    ax.set_title('8개 사례의 발작·비발작 RMS 진폭 비율')
    ax.legend(loc='lower right')
    ax.grid(axis='x', alpha=.18)
    ax.set_xlim(0, max(r1.max(), r2.max()) * 1.14)
    for i, (a, b) in enumerate(zip(r1, r2)):
        ax.text(a + .05, i - width / 2, f'{a:.2f}', va='center', fontsize=8)
        ax.text(b + .05, i + width / 2, f'{b:.2f}', va='center', fontsize=8)
    fig.tight_layout()
    fig.savefig(figures_dir / '01_사례별_RMS비율.png', dpi=190, bbox_inches='tight')
    plt.close(fig)

    # Figure 3 in the PDF: sensitivity to controls' mean versus median.
    fig, ax = plt.subplots(figsize=(10, 4.5))
    x = np.arange(len(ids))
    w = .19
    for j, ch in enumerate(CHANNELS):
        mean_data = [ratios[(case, ch)] for case in ids]
        median_data = [median_ratios[(case, ch)] for case in ids]
        ax.bar(x + (j - 1) * 2 * w, mean_data, width=w, label=ch + ' (평균 대조)')
        ax.bar(x + (j - 1) * 2 * w + w, median_data, width=w, alpha=.55,
               label=ch + ' (중앙값 대조)')
    ax.axhline(1, color='0.35', ls='--')
    ax.set_xticks(x, ids)
    ax.set_ylabel('RMS 비율')
    ax.set_title('탐색적 민감도 분석: 대조구간 평균 vs 중앙값')
    ax.legend(ncol=2, fontsize=8)
    ax.grid(axis='y', alpha=.16)
    fig.tight_layout()
    fig.savefig(figures_dir / '02_대조군_민감도분석.png', dpi=190, bbox_inches='tight')
    plt.close(fig)

    # Figure 2 in the PDF: percentage-point change in relative delta power.
    heat = np.array([[delta_change[(case, ch)] for ch in CHANNELS] for case in ids])
    fig, ax = plt.subplots(figsize=(9.4, 4.6))
    im = ax.imshow(heat, cmap='coolwarm', vmin=-65, vmax=65, aspect='auto')
    ax.set_yticks(range(len(ids)), ids)
    ax.set_xticks(range(len(CHANNELS)), CHANNELS)
    ax.set_title('상대 델타파 비중의 발작-대조 변화 (퍼센트포인트)')
    for i in range(len(ids)):
        for j in range(len(CHANNELS)):
            ax.text(j, i, f'{heat[i, j]:+.1f}', ha='center', va='center', fontsize=9, color='black')
    fig.colorbar(im, ax=ax, label='발작 상대 파워 - 대조 평균 상대 파워 (%p)')
    fig.tight_layout()
    fig.savefig(figures_dir / '03_델타파_상대파워_변화.png', dpi=190, bbox_inches='tight')
    plt.close(fig)
    print('PDF 그림 3종 재생성 완료:')
    for name in ('01_사례별_RMS비율.png', '02_대조군_민감도분석.png', '03_델타파_상대파워_변화.png'):
        print(' ', figures_dir / name)


def main() -> None:
    parser = argparse.ArgumentParser(description='Reproduce the PDF figures from real analysis CSV files.')
    parser.add_argument('--results', type=Path, default=ROOT / 'results_real')
    parser.add_argument('--figures', type=Path, default=ROOT / 'figures')
    args = parser.parse_args()
    draw_figures(args.results, args.figures)


if __name__ == '__main__':
    main()
