# CHB-MIT EEG 발작·비발작 비교 분석

**기초생명과학 개념 복습과 LLM 활용 검증형 바이브 코딩** 과제의 최종 저장소입니다. 공개 EEG 8개 사례를 Python으로 분석했습니다.

## 핵심 결론
- 발작 RMS 진폭 증가: **FP1-F7 7/8개**, **FP2-F8 6/8개** 사례.
- 발작/비발작 RMS 비율 중앙값: **2.29배**, **1.69배**.
- chb05 사례: **4.50배**, **3.10배**.
- 델타파 상대 비중 증가: FP1-F7 **3/8**, FP2-F8 **4/8**. 진폭과 주파수 구성 변화는 구별해야 함.
- chb14에서 두 채널의 발작 RMS가 더 작았고, chb13의 FP2-F8은 대조 요약법에 민감했습니다.

**[최종 분석보고서 PDF 열기](docs/뇌전증_EEG_최종보고서.pdf)**

## 폴더 및 코드
- `prepare_data.py`: 공식 EEG EDF 및 발작 주석 다운로드
- `signal_analysis.py`: 발작 구간 선택, RMS·Welch PSD 계산
- `cohort_analysis.py`: 8개 사례 비교, 결과 CSV/중간 그래프 생성
- `report_generator.py`: 프로그램 분석 HTML 생성
- `plot_report_figures.py`: 최종 보고서의 **그래프 3개** 생성
- `config.py`: 사례·채널·구간 설정
- `tests/`: 기능 검증 테스트 (20개)
- `results_real/`: 실제 결과 `epoch_features.csv`(64행), `case_paired.csv`(16행), `audit.json`, 산술 교차검사 기록
- `figures/`: 최종 보고서 그래프 3개
- `docs/`: 최종 보고서 PDF, 데이터 선정, 코드·AI 사용 기록

## 공개 데이터 및 분석 설계
- [PhysioNet CHB-MIT Scalp EEG v1.0.0](https://physionet.org/content/chbmit/1.0.0/), [DOI: 10.13026/C2K01R](https://doi.org/10.13026/C2K01R)
- 사례: chb01, chb02, chb03, chb05, chb08, chb11, chb13, chb14. 채널: FP1-F7, FP2-F8.
- 사례별 발작 중심부 **10초 1개**와 동일 파일의 비발작 **10초 3개**(발작 전후 120초 제외).
- 비발작 대조 3개는 같은 사례 내 평균으로 요약하며, 독립적인 환자 3명으로 계산하지 않습니다.
- NumPy RMS, SciPy Welch PSD(0.5–40 Hz), MNE EEG 판독, Matplotlib 시각화.

## Mac / VS Code 재현 방법
```bash
python3 -m venv .venv
./.venv/bin/python -m pip install -r requirements.txt
./.venv/bin/python -m pytest -q
```

**저장된 분석 CSV로 최종 그림만 재생성** (원본 EDF 불필요):
```bash
./.venv/bin/python plot_report_figures.py
```

**EDF를 내려받아 전체 분석을 처음부터 재실행** (인터넷·용량 필요):
```bash
./.venv/bin/python prepare_data.py
./.venv/bin/python cohort_analysis.py
./.venv/bin/python plot_report_figures.py
```

새 결과는 `results_real/`, 최종 그래프는 `figures/`에 저장됩니다. 원본 EDF는 대용량이어서 저장소에 넣지 않았습니다.

## 검증 및 해석 범위
사용자 Mac 실행 기록(`audit.json`)에 8개 사례 분석 COMPLETE가 남아 있습니다. 64개 구간과 16개 짝 비교 행에 대한 산술·구조 검증 **982개 통과**, 과제 개발 환경에서 자동 테스트 **20개 통과**를 확인했습니다. 이 결과는 지정 구간의 탐색적 관찰이며, 발작 진단·예측·인과 관계를 증명하지 않습니다. 아티팩트 제거와 수면 상태 통제는 하지 않았습니다.

AI는 Python 라이브러리 연결, 코드 초안과 디버깅, 데이터 검산, 그래프와 설명 작성에 활용했습니다. 실제 측정값과 임의 생성값은 구분했습니다.

참고: [MNE-Python](https://mne.tools/) · [SciPy Welch PSD](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.welch.html)
