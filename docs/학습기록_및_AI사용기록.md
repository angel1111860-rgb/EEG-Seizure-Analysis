# 생명과학 복습 및 LLM 활용 기록

## 1. 질문과 출발 개념
- 질문: 뇌전증 발작 시점과 같은 환자의 비발작 시점에서 EEG RMS 진폭 및 주파수별 파워가 어떻게 다른가?
- 기초 개념: 신경세포 막전위, 이온 이동, 신경세포 집단의 전기 활동, EEG 신호의 진폭과 주파수.
- 가설: 발작 시 진폭이나 주파수 구성에 차이가 있을 수 있으나, 모든 사례가 같은 방향으로 변화하지는 않을 수 있다.

## 2. LLM 사용과 수정 과정
- 처음에는 단일 EDF 기록의 40초 비교였으나, 다수 사례와 사례별 비발작 대조군이 필요하다는 피드백을 반영해 8개 CHB-MIT 사례로 확장했다.
- LLM은 공개 데이터 처리 절차, Python 라이브러리(MNE·NumPy·SciPy·Matplotlib) 연계, 분석 코드 초안·수정, 테스트, 그래프 및 보고서 작성에 활용했다.
- 각 사례에서 공식 발작 주석에 포함된 10초와 같은 기록의 비발작 10초 세 개를 선택하고 대조 구간을 사례별 평균으로 집계했다.
- 결과에서 예외(chb13·chb14)를 삭제하지 않았고, 사후 민감도 분석을 통해 평균과 중앙값 대조의 차이를 살펴봤다.
- 건강인 대조군을 만들어 냈거나 AI가 발작 시점을 진단·예측했다고 주장하지 않는다.

## 3. 실제로 확인된 결과
- 사용자가 Mac에서 실행해 제공한 `audit.json`: 지정한 8개 사례 모두 `ok`, 전체 `COMPLETE`.
- `results_real/epoch_features.csv` 64행(발작 16, 비발작 48), `results_real/case_paired.csv` 16행.
- 산술과 구조에 관한 982개 교차검사는 `crosscheck_summary.json`에 기록됨.
- 과제 개발 환경에서 `python -m pytest -q`를 실행해 20개 테스트 통과.
- 원본 CHB-MIT EDF 전체를 본 문서 작성 환경에서 새로 다운로드해 독립 재분석한 것은 아니다.
- 그래프 3종은 저장된 실제 계산 CSV를 읽어 `plot_report_figures.py`로 재생성한다.

## 4. 결론과 남은 한계
대부분의 사례에서 발작 RMS 진폭이 증가했지만, 주파수별 상대 파워 비중의 변화는 일정하지 않았다. 같은 환자의 반복 구간을 독립 환자로 세지 않았고, 잡음과 수면 상태를 별도 통제하지 않았으므로 관찰된 차이를 의료 진단이나 인과 관계로 확대하지 않는다.

**기록의 범위:** 확인되지 않은 개인 경험이나 Mac 환경 세부 사항을 임의로 작성하지 않았다.

## 5. 재현 방법
```bash
python3 -m venv .venv
./.venv/bin/python -m pip install -r requirements.txt
./.venv/bin/python -m pytest -q
./.venv/bin/python prepare_data.py
./.venv/bin/python cohort_analysis.py
./.venv/bin/python plot_report_figures.py
```

공개 데이터: https://physionet.org/content/chbmit/1.0.0/
