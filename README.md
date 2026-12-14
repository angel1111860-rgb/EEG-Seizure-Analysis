# 뇌전증 발작·비발작 EEG 비교 분석

**기초생명과학 × Python × LLM 검증형 바이브 코딩 프로젝트**

공개 뇌파(EEG) 데이터에서 **발작 구간과 같은 사례의 비발작 구간**을 비교해 신호 크기(RMS)와 주파수 구성(PSD)이 어떻게 달라지는지 분석했습니다. LLM은 Python 코드 작성과 디버깅을 보조했으며, 실제 결과는 공식 발작 주석, 저장된 분석 CSV, 자동 테스트 및 계산 재검증을 통해 점검했습니다.

## 1. 연구 질문과 데이터

> 발작 시 EEG 진폭이 커지는 경향이 있는가? 진폭 변화와 느린 델타파의 상대 비중 변화는 같은 방향으로 나타나는가?

| 데이터베이스 | 분석 사례 | 분석 방식 |
| --- | ---: | --- |
| [CHB-MIT Scalp EEG](https://physionet.org/content/chbmit/1.0.0/) | 10개 (기존 8개 + chb04·chb06) | 사례 내 발작·비발작 비교 |
| [Siena Scalp EEG](https://physionet.org/content/siena-scalp-eeg/1.0.0/) | 2개 (PN00·PN03) | 사례 내 발작·비발작 비교 |
| **전체** | **12개 사례** | **공개 데이터베이스 2개를 각각 분석** |

- 각 사례에서 **발작 중심부 10초 1구간 + 비발작 10초 3구간**, 두 채널 **FP1-F7 / FP2-F8**를 분석했습니다.
- **총 96개 채널별 10초 구간**(발작 24개, 비발작 72개)입니다. 96명의 환자 또는 96회의 독립적인 발작을 뜻하지 않습니다.
- 비발작 구간은 해당 발작 전후 ±120초를 피하고, 같은 사례·기록에서 선택했습니다.
- 발작 시점은 **공식 데이터의 발작 주석**을 사용했습니다. AI가 발작을 예측하거나 탐지한 프로젝트가 아닙니다.
- Siena의 참조형 채널은 대응 전극 간 차이를 계산해 위 두 양극성 채널을 구성했습니다. **두 데이터베이스의 수치를 무보정으로 합산하지 않았습니다.**

## 2. 분석과 구현

1. 공개 EDF 및 공식 발작 기록을 읽고 비교 가능한 10초 구간을 선택했습니다.
2. **NumPy**로 RMS(뇌파 신호의 전체적인 크기), **SciPy Welch PSD**로 주파수별 파워 분포를 계산했습니다.
3. 0.5–40 Hz의 전체 분석 파워 중 델타파(0.5–4 Hz)가 차지하는 **상대 비중**을 비교했습니다.
4. 사례별 결과를 CSV로 저장하고 **Matplotlib**으로 시각화했습니다.
5. Python 테스트와 별도의 CSV 산술·구조 검산으로 결과를 점검했습니다.

### 주요 파일

| 파일 또는 폴더 | 역할 |
| --- | --- |
| `config.py` | 기존 CHB-MIT 사례와 분석 조건 |
| `prepare_data.py` | 기존 CHB-MIT EDF와 주석 준비 |
| `signal_analysis.py` | 구간 선택, RMS 및 Welch PSD 특성 계산 |
| `cohort_analysis.py` | 기존 CHB-MIT 8개 사례 분석 |
| `expanded_eeg.py` | CHB-MIT 추가 사례와 Siena 데이터 분석 및 감사 기록 |
| `final_eeg_report.py` | 실제 결과 CSV 재검증, 전체 결과 요약, 발표 그래프 생성 |
| `tests/` | 기능 및 예외 조건 자동 테스트 |
| `results_real/` | 기존 CHB-MIT 8개 사례의 CSV·감사 결과 |
| `results_chb_expanded/` | CHB-MIT 추가 2개 사례의 CSV·감사 결과 |
| `results_siena/` | Siena 2개 사례의 CSV·감사 결과 |
| `docs/` | 보고서와 프로젝트 기록 |

원본 EDF는 크기가 커서 GitHub에 포함하지 않았습니다. **`figures_final/`은 아래 그래프 생성 명령을 실행하면 만들어지는 출력 폴더**이며, 현재 저장소에 미리 포함된 폴더가 아닙니다.

## 3. 실제 결과 요약

| 비교 | CHB-MIT 10개 사례 | Siena 2개 사례 |
| --- | --- | --- |
| FP1-F7 RMS 증가 | 7/10 | 1/2 |
| FP2-F8 RMS 증가 | 6/10 | 2/2 |
| FP1-F7 델타 상대 비중 증가 | 5/10 | 0/2 |
| FP2-F8 델타 상대 비중 증가 | 4/10 | 0/2 |

- CHB-MIT에서 발작/비발작 RMS 비율의 **사례별 중앙값**은 FP1-F7 **1.69배**, FP2-F8 **1.44배**였습니다.
- 추가 분석한 **chb04·chb06은 두 채널 모두 RMS가 감소**했습니다. 따라서 기존 8개 사례만 보았을 때보다 진폭 증가 경향의 예외가 더 분명해졌습니다.
- chb05의 FP1-F7에서는 RMS가 **4.50배 증가**했지만 델타파 상대 비중은 **62.4%p 감소**했습니다. 신호 크기와 주파수 구성을 같은 현상으로 볼 수 없습니다.
- chb13의 FP2-F8에서는 비발작 대조구간의 **평균**으로 비교하면 RMS 비율이 **0.47배**, **중앙값**으로 비교하면 **2.18배**였습니다. 대조구간의 대표값 선택에 따라 증가·감소 판단이 달라졌습니다.

**해석 범위:** 델타파의 *상대 비중* 감소가 델타파의 절대 파워 감소를 뜻하지는 않습니다. 수면 상태나 움직임 아티팩트를 별도 통제하지 않았고, 사례별로 선택된 일부 구간만 분석했습니다. 모든 발작에 대한 일반화, 신경학적 인과관계, 진단 정확도나 발작 예측 성능을 주장하지 않습니다.

## 4. 코드 실행과 검증 재현

프로젝트 폴더에서 Python 3 환경을 준비한 뒤 실행합니다.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pytest -q
python final_eeg_report.py --verify-only
python final_eeg_report.py
```

- 프로젝트에서 보고한 기능 테스트: **29개 통과**.
- 실제 분석 CSV를 읽어 계산 및 구조를 다시 확인하는 검사: **924개 통과**.
- `--verify-only`: CSV 결과의 검증만 수행합니다.
- 마지막 명령: 검증 후 `final_summary.json`과 `figures_final/`의 그래프 4장을 만듭니다.

생성되는 그래프:

1. `figures_final/01_CHB10_RMS.png`
2. `figures_final/02_Siena2_RMS.png`
3. `figures_final/03_델타상대비중_분리비교.png`
4. `figures_final/04_평균중앙값_민감도.png`

**주의:** 이 시연은 **이미 저장된 실제 분석 CSV를 검증하고 시각화**하는 과정입니다. 새로운 원본 EDF를 다시 다운로드하거나 전체 EEG 신호를 처음부터 분석하는 작업은 아닙니다.

### 원본 EDF로 분석 재실행하기 (선택)

인터넷 연결과 충분한 저장 공간이 필요합니다. 새 환경에서는 공식 데이터를 다시 받아 분석합니다.

```bash
python prepare_data.py
python cohort_analysis.py
python expanded_eeg.py chbmit --subjects chb04 chb06 --download
python expanded_eeg.py siena --subjects PN00 PN03 --download
python final_eeg_report.py
```

실행 시 원본 EDF와 공식 주석, Python·라이브러리 버전 및 분석 설정이 결과에 영향을 줄 수 있습니다. 각 `audit.json`의 처리 상태를 확인해야 합니다. `final_eeg_report.py`의 검산은 저장된 CSV를 대상으로 하며, **원본 EDF를 독립적으로 재처리한 검증과는 구분**됩니다.

## 5. 학습 목표와 AI 활용

수업에서 학습한 **함수·모듈, 반복문, 리스트·딕셔너리, 파일 입출력과 CSV, 외부 라이브러리, 패키지 의존성 관리, 테스트, 재현성**을 실제 EEG 분석에 적용했습니다. LLM의 도움으로 분석 코드를 구성했지만 생물학적 질문, 구간 선택 조건, 검증 방법과 결과의 해석 범위는 명시적으로 관리했습니다.

## 출처

- PhysioNet: [CHB-MIT Scalp EEG Database v1.0.0](https://physionet.org/content/chbmit/1.0.0/)
- PhysioNet: [Siena Scalp EEG Database v1.0.0](https://physionet.org/content/siena-scalp-eeg/1.0.0/)
- [MNE-Python 공식 문서](https://mne.tools/stable/index.html)
- [SciPy의 Welch PSD 문서](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.welch.html)

최종 발표자료(PDF)는 수업의 발표자료 제출란에 별도로 제출합니다.
