# EEG 3분 최종 발표 · 확대된 두 공개 데이터베이스 분석

## 이번에 실측한 데이터

- CHB-MIT: 기존 8개 사례(chb01, chb02, chb03, chb05, chb08, chb11, chb13, chb14)에 **chb04, chb06 추가** = 10개 사례.
- Siena: **PN00, PN03** = 2개 사례. Siena는 CHB와 **분리 분석**.
- 총 12개 사례, 사례별 두 채널(FP1-F7, FP2-F8)에서 발작 10초 1개·비발작 10초 3개 = 96개 채널별 epoch(발작 24, 비발작 72).
- 각 사례에서 한 개의 공식 주석 발작과 같은 파일의 비발작 대조를 선택. 두 데이터베이스의 수치는 결합 통계를 만들지 않음.
- 백업 폴더 `results_siena_backup/`은 일부만 실행된 작업으로 **최종 집계에서 제외**.

## 빠른 재현 시연 (EDF 다운로드 필요 없음)

Mac 또는 다른 Python 환경에서:

```bash
python3 -m pip install -r requirements.txt
python3 -m pytest -q
python3 final_eeg_report.py
```

결과:
- `final_summary.json`: 계산과 구조를 검산한 요약표.
- `figures_final/01_CHB10_RMS.png`
- `figures_final/02_Siena2_RMS.png`
- `figures_final/03_델타상대비중_분리비교.png`
- `figures_final/04_평균중앙값_민감도.png`

`python3 final_eeg_report.py --verify-only`는 CSV 검산만 수행합니다.

**주의:** 이 명령은 저장된 실제 EEG 결과 CSV를 검증하고 시각화합니다. 원본 EDF를 다시 내려받아 전체 신호 분석을 수행하는 시연이 아닙니다.

## EDF 원본에서 전체 재실행하기

기존 코드 `prepare_data.py`, `cohort_analysis.py` 및 추가 코드 `expanded_eeg.py`를 사용합니다. 원본 EDF 파일은 대용량이라 이 ZIP에 포함하지 않았습니다.

```bash
python3 prepare_data.py
python3 cohort_analysis.py
python3 expanded_eeg.py chbmit --subjects chb04 chb06 --download
python3 expanded_eeg.py siena --subjects PN00 PN03 --download
python3 final_eeg_report.py
```

**주의:** 처음부터 EDF를 다시 분석하면 충분한 디스크 공간과 인터넷 연결이 필요합니다. EDF와 이벤트 목록이 이미 로컬에 존재하면 `--download`가 기존 파일을 이용하도록 작성되어 있습니다. 원본 데이터 처리에서 오류가 나면 실행 기록을 확인하세요.

## 업로드 결과에 대한 확인 범위

- 세 결과 폴더(`results_real`, `results_chb_expanded`, `results_siena`)의 `audit.json`에 COMPLETE 기록.
- 독립적으로 구성한 `final_eeg_report.py`에서 **CSV 산술·구조 항목 924개 통과**.
- 원본 Python 프로젝트의 **pytest 29개 통과**.
- 이는 공개된 원본 EDF를 같은 환경에서 완전히 재처리해 독립 검산한 것과는 구별해야 합니다.

## 주요 결과

- **CHB-MIT 10개 사례:** FP1-F7 RMS 증가 7/10, FP2-F8 6/10. RMS 발작/비발작 비율 중앙값 각각 1.69배·1.44배.
- **추가 CHB-MIT 2개 사례:** chb04, chb06에서 두 채널 모두 비발작 평균 대비 발작 RMS가 감소.
- **Siena 2개 사례:** FP1-F7 증가 1/2, FP2-F8 증가 2/2. 사례가 적어 일반화 불가.
- **델타 상대 파워:** CHB-MIT에서 FP1-F7 증가 5/10, FP2-F8 증가 4/10. Siena에서는 두 채널 모두 0/2 증가.
- **방향이 반대인 예:** CHB chb05의 FP1-F7 RMS는 4.50배 증가, 델타 상대 비중은 62.4%p 감소.
- **평균 대 중앙값:** chb13 FP2-F8의 발작/비발작 RMS 비율은 평균 기준 0.47배 vs 중앙값 기준 2.18배.

## 과학적 해석과 제한

EEG의 RMS는 측정 신호의 크기, PSD의 상대 파워는 각 주파수 영역의 **비율**을 나타냅니다. 델타 상대 비중 감소는 절대 델타 파워 감소 또는 뉴런 발화 속도 증가를 직접 증명하지 않습니다. 아티팩트와 수면 상태를 제거·통제하지 않았고, 지정된 소수의 EEG 구간만 분석했습니다. 진단·예측 성능이나 인과관계까지 주장할 수 없습니다.

## 자료 출처

- [CHB-MIT Scalp EEG Database v1.0.0](https://physionet.org/content/chbmit/1.0.0/)
- [Siena Scalp EEG Database v1.0.0](https://physionet.org/content/siena-scalp-eeg/1.0.0/)
- 이전 코드 저장소: https://github.com/angel1111860-rgb/EEG-Seizure-Analysis

GitHub 최종 제출 전에는 이 ZIP의 업데이트된 Python 코드와 `results_*` 및 `figures_final` 결과, `README_3분발표_최종.md`가 해당 저장소에 반영되었는지 확인해야 합니다. 지금 기존 온라인 저장소를 자동 수정한 것은 아닙니다.
