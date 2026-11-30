# EEG Seizure vs Non-Seizure Analysis

기초생명과학의 **신경세포 전기적 신호 전달** 개념을 바탕으로, 공개 EEG 자료에서 발작 구간과 같은 환자의 비발작 대조 구간을 비교한 교육용 바이브 코딩 프로젝트입니다.

## 연구 질문
뇌전증 발작 구간과 비발작 구간에서 **EEG RMS 진폭과 주파수별 파워**는 어떻게 다른가?

## 데이터와 대조군
- 출처: [PhysioNet CHB-MIT Scalp EEG Database v1.0.0](https://physionet.org/content/chbmit/1.0.0/)
- CHB 사례 8개: chb01, chb02, chb03, chb05, chb08, chb11, chb13, chb14
- 채널: FP1-F7, FP2-F8
- 사례별 공식 발작 주석 안쪽 **10초 1개**와 같은 EDF 파일의 **비발작 10초 3개**를 비교
- 비발작 대조군은 **건강한 사람**이 아닌, 동일 사례의 비발작 시점입니다.
- 원본 EDF(의료 신호) 파일은 저장소에 포함하지 않습니다.

## 분석 및 재현
Python / MNE / NumPy / SciPy / Matplotlib을 이용하여 EDF 읽기 → 공식 발작 구간 파싱 → 구간 선택 → RMS 및 Welch PSD 분석 → CSV/그래프 저장 과정을 수행합니다.

```bash
python3 -m venv .venv
./.venv/bin/python -m pip install -r requirements.txt
./.venv/bin/python -m pytest -q
./.venv/bin/python prepare_data.py
./.venv/bin/python cohort_analysis.py
./.venv/bin/python plot_report_figures.py
```

원본 데이터 다운로드는 인터넷 연결이 필요합니다.

## 관찰 결과
전달받은 8개 사례의 계산 결과에서 발작 RMS 진폭이 비발작 대조 평균보다 큰 사례는 FP1-F7 7/8, FP2-F8 6/8이었습니다. 일부 사례에서는 증가하지 않았습니다. 같은 환자의 여러 대조 구간은 **독립 참가자로 세지 않습니다**.

이 비교는 관찰적 탐색이며, EEG 잡음/수면·움직임 상태가 통제되지 않았습니다. **발작 진단이나 예측**에 사용할 수 없습니다.

## 과제 방법 및 AI 활용
LLM은 기존 Python 라이브러리 연계, 코드 초안 및 오류 분석에 활용했습니다. 계산은 알려진 인공 신호와 테스트로 점검했고, 공개 주석의 발작 시점과 비교하였습니다. 일부 수치는 사용자 Mac의 실행 결과를 이용해 정리했습니다. 세부 코드와 결과는 저장소 파일을 참조하세요.

## 자료 출처
- CHB-MIT Scalp EEG Database. PhysioNet. [DOI: 10.13026/C2K01R](https://doi.org/10.13026/C2K01R)
- [MNE-Python](https://mne.tools/stable/index.html)
- [SciPy Welch PSD](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.welch.html)
