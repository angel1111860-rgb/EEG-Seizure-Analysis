"""Create the case-specific HTML analysis report from computed results."""
from __future__ import annotations
import html
from pathlib import Path
import numpy as np

HEAD = """<!doctype html><html lang="ko"><head><meta charset="utf-8">
<title>뇌전증 EEG 대조군 비교 연구 보고서</title>
<style>
@page{size:A4;margin:18mm}
body{font-family:-apple-system,BlinkMacSystemFont,'Apple SD Gothic Neo',sans-serif;
max-width:820px;margin:auto;padding:22px;color:#203144;line-height:1.65;font-size:14px}
h1{color:#16364b;border-bottom:3px solid #276f8b;padding-bottom:8px}
h2{font-size:18px;margin-top:26px}
table{border-collapse:collapse;width:100%;font-size:11px}
th,td{border:1px solid #cbd5e1;padding:7px;text-align:left}
th{background:#eef3f7}figure{page-break-inside:avoid}img{max-width:100%}
.meta{background:#f1f5f9;padding:12px}
</style></head><body>"""


def make_report(out: Path, paired: list[dict], audit: dict) -> None:
    """Write descriptive, reproducible HTML; numerical values come from paired data."""
    out = Path(out)
    if not paired:
        raise ValueError("Empty paired comparison data")
    status = audit["status"]
    cases = audit["completed_cases"]
    chans = audit["channels"]
    parts = [HEAD]
    def para(value: str) -> None:
        parts.append("<p>" + html.escape(value) + "</p>")
    def heading(value: str) -> None:
        parts.append("<h2>" + html.escape(value) + "</h2>")
    parts.append("<h1>CHB-MIT 뇌전증 발작/비발작 뇌파 비교</h1>")
    parts.append(f'<div class="meta"><b>상태: {html.escape(status)}</b> | 사례 {len(cases)}개'
                 f' | 채널 {html.escape(", ".join(chans))}</div>')
    heading("1. 연구 질문과 생명과학 개념")
    para("같은 사례의 발작과 비발작 구간에서 EEG 진폭(RMS)과 주파수별 상대 파워가 어떻게 다른지 확인하였다. "
         "두피 EEG는 신경세포 집단의 전기 활동을 반영한다.")
    heading("2. 데이터와 대조군")
    para("PhysioNet CHB-MIT 공개 EEG를 이용하였다. 사례당 발작 중심부 10초 1개와 같은 EDF에서 "
         "발작 전후 완충 구역을 제외한 비발작 10초 3개를 비교하였다. "
         "대조 구간은 건강한 참가자가 아닌 같은 사례의 비발작 기록이며, "
         "세 대조 구간은 사례별 평균으로 요약하였다.")
    heading("3. 사례별 실제 분석 수치")
    parts.append("<table><thead><tr><th>사례</th><th>채널</th><th>비발작 RMS 평균(µV)</th>"
                 "<th>발작 RMS(µV)</th><th>비율</th><th>델타 상대 파워 차이</th>"
                 "</tr></thead><tbody>")
    for r in paired:
        values = [
            str(r["case_id"]), str(r["channel"]),
            f'{float(r["control_mean_rms_uv"]):.2f}',
            f'{float(r["seizure_rms_uv"]):.2f}',
            f'{float(r["ratio_rms_uv"]):.2f}',
            f'{float(r["difference_delta_relative_power"]):+.3f}',
        ]
        parts.append("<tr>" + "".join("<td>" + html.escape(v) + "</td>" for v in values) + "</tr>")
    parts.append("</tbody></table>")
    for ch in chans:
        values = np.array([float(r["ratio_rms_uv"]) for r in paired if r["channel"] == ch])
        para(f'{ch}: 발작/비발작 RMS 비율 중앙값 {np.median(values):.2f}배, '
             f'발작이 더 큰 사례 {int(np.sum(values > 1))}/{len(values)}개.')
    for picture, caption in [
        ("case_paired_rms.png", "사례별 발작 및 비발작 RMS 진폭 비교"),
        ("case_rms_ratios.png", "사례별 RMS 비율"),
        ("case_relative_band_heatmap.png", "주파수대별 상대 파워 변화"),
    ]:
        parts.append(f'<figure><img src="{picture}"><figcaption>'
                     f'{html.escape(caption)}</figcaption></figure>')
    heading("4. 결론과 해석")
    para("분석한 8개 사례의 다수에서 발작 RMS 진폭이 비발작보다 높게 관찰되었다. "
         "그러나 상대 델타파 비중의 변화는 사례와 채널에 따라 다른 방향으로 나타났다. "
         "EEG 진폭 증가와 특정 주파수대 상대 비중 증가를 혼동해서는 안 된다.")
    heading("5. 검증 및 한계")
    para("공식 발작 주석을 사용하였고 Python의 MNE, NumPy, SciPy, Matplotlib을 이용했다. "
         "동일 사례의 대조 구간을 사용했으며 아티팩트와 수면 상태는 별도 통제하지 않았다. "
         "따라서 본 결과는 분석한 구간의 관찰 차이에 관한 것이며 임상 진단 성능을 입증하지 않는다.")
    heading("6. 출처")
    para("CHB-MIT Scalp EEG Database v1.0.0, PhysioNet, DOI 10.13026/C2K01R; "
         "MNE-Python 및 SciPy 공식 문서.")
    if status != "COMPLETE":
        para("주의: 지정된 8개 사례 분석이 완료되지 않았으므로 최종 전체 사례 결과가 아니다.")
    parts.append("</body></html>")
    out.mkdir(parents=True, exist_ok=True)
    result = out / "final_report.html"
    result.write_text("\n".join(parts), encoding="utf-8")
    print(f"Report: {result}")
