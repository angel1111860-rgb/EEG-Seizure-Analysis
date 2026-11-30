# CHB-MIT EEG 발작/비발작 비교 · 최종 과제

기초생명과학의 신경세포 집단 전기활동을 EEG로 살펴본 **LLM 활용·검증형 Python 분석 프로젝트**입니다. 8개 공개 사례에서 발작 구간과 같은 사례의 비발작 대조 구간을 비교했습니다.

## 연구 질문과 확인된 결론
**질문:** 뇌전증 발작 구간의 EEG RMS 진폭과 주파수대별 상대 파워는 비발작 구간과 어떻게 다른가?

- **FP1-F7:** 발작 RMS가 대조구간 평균보다 큰 사례 **7/8**, 비율의 사례별 중앙값 **2.29배**.
- **FP2-F8:** 발작 RMS가 더 큰 사례 **6/8**, 비율 중앙값 **1.69배**.
- **chb05:** 발작/대조 RMS 비율 FP1-F7 **4.50배**, FP2-F8 **3.10배**.
- **델타파 상대 비중:** 증가 사례 FP1-F7 **3/8**, FP2-F8 **4/8**. 진폭 증가가 델타파 상대 비중 증가를 의미하지는 않았습니다.
- **예외 및 민감도:** chb14에서는 두 채널 모두 RMS가 감소했고, chb13/FP2-F8은 대조구간 평균·중앙값 중 무엇을 쓰느냐에 따라 비교 방향이 달라졌습니다.

이 결론은 선택된 EEG 구간에서 관찰된 수치에 대한 **기술적 비교**입니다. 원인 입증, 진단 모델 또는 통계적 일반화 결과가 아닙니다.

## 공개 데이터 및 설계
- 공개 데이터: [PhysioNet CHB-MIT Scalp EEG Database v1.0.0](https://physionet.org/content/chbmit/1.0.0/) ([DOI: 10.13026/C2K01R](https://doi.org/10.13026/C2K01R))
- 사례: `chb01`, `chb02`, `chb03`, `chb05`, `chb08`, `chb11`, `chb13`, `chb14` (8개)
- 채널: `FP1-F7`, `FP2-F8`.
- 사례당 공식 발작 주석의 중심 10초 한 구간, 동일 EDF의 비발작 10초 3개 구간을 추출.
- 발작 주위 최소 120초를 비발작 대조 후보에서 제외.
- 동일 사례의 비발작 3개 구간 평균과 비교하였으며, 대조 3개를 독립 환자로 간주하지 않음.
- MNE의 EDF 판독, NumPy RMS, SciPy Welch PSD (0.5–40 Hz), Matplotlib 시각화.

## 파일 배치 (현재 GitHub 저장소)
현재 GitHub에서는 자료가 **저장소 최상위 폴더**에 놓여 있습니다.

| 파일 | 역할 |
|---|---|
| `prepare_data.py` | 공식 EDF와 발작 시점 요약 파일 다운로드 |
| `signal_analysis.py` | 발작 주석 파싱, 구간 선정, RMS/PSD 계산 |
| `cohort_analysis.py` | 사례별 짝 비교, CSV 및 요약 그래프 생성 |
| `report_generator.py` | 분석 CSV에서 HTML 요약 보고서 생성 |
| `plot_report_figures.py` | 제출 보고서의 비교 그림 3종을 CSV로 재생성 |
| `config.py`, `requirements.txt` | 대상 선정과 실행 환경 |
| `epoch_features.csv`, `case_paired.csv`, `audit.json` | 실제 실행에서 얻은 보관 결과 |
| `test_signal_analysis.py`, `test_pipeline.py` | 계산 및 오류 조건에 대한 테스트 |

최종 그래프 PNG 파일 3종과 보고서 PDF도 저장소에 있습니다. **원본 EDF는 용량 문제로 미포함**이며 별도 다운로드합니다.

## 재현 방법 (Mac / VS Code)
저장소를 다운로드·압축 해제한 폴더에서:

```bash
python3 -m venv .venv
./.venv/bin/python -m pip install -r requirements.txt
./.venv/bin/python -m pytest -q
```

현재 GitHub 최상위에 포함된 **이미 계산된 CSV**로 최종 그림 3종만 다시 그릴 때:

```bash
./.venv/bin/python plot_report_figures.py
```

원본 EDF에서 8개 사례를 **처음부터 재분석**할 때는 인터넷 연결과 EDF 저장 공간이 필요합니다.

```bash
./.venv/bin/python prepare_data.py
./.venv/bin/python cohort_analysis.py
./.venv/bin/python plot_report_figures.py --results results_real --figures figures
```

전체 재분석 결과는 `results_real/`에 만들어집니다. 기존 보관 CSV는 루트에 남으며, 새로 계산된 결과는 `results_real/`에서 확인합니다.

## 검증과 AI 활용
- 사용자 Mac 실행 기록: 지정한 **8개 사례 모두 완료** (`audit.json`).
- 보관 CSV: 구간별 **64행** 및 사례·채널별 집계 **16행**.
- 산술 및 구조 교차 검증 **982개 통과**, 과제 제작 환경의 pytest **20개 통과**.
- LLM은 기존 라이브러리 연결, 코드 작성/수정, 테스트 구성, 데이터 검산과 설명 초안에 활용함. 결론의 수치는 공개 EEG를 처리한 결과 CSV와 대조함.
- 한계: 동일 사례 비발작 시점을 대조로 사용, 주석 기반 발작 라벨, 아티팩트 자동 제거 없음, 수면·움직임 상태 미통제. 의료적 판단에 사용하지 않음.

## 출처
- CHB-MIT Scalp EEG Database, PhysioNet, https://physionet.org/content/chbmit/1.0.0/
- MNE-Python: https://mne.tools/
- SciPy Welch PSD: https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.welch.html
