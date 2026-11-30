"""Securely download only the eight selected CHB-MIT recordings and summaries.

Original EDFs are excluded from this student project ZIP; they remain hosted by
PhysioNet, and a local download is necessary for clinical-data output.
"""
from __future__ import annotations
import argparse
import re
import ssl
import urllib.request
from pathlib import Path
import certifi
from config import BASE_URL, CASES, BASE_DIR
from signal_analysis import parse_annotation


def fetch(url: str, dest: Path, overwrite: bool = False) -> str:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.stat().st_size > 100 and not overwrite:
        return f"ALREADY_PRESENT {dest} ({dest.stat().st_size:,} bytes)"
    tmp = dest.with_suffix(dest.suffix + '.part')
    if tmp.exists():
        tmp.unlink()
    ctx = ssl.create_default_context(cafile=certifi.where())
    req = urllib.request.Request(url, headers={'User-Agent': 'CHBMIT-educational-case-control/1.0'})
    try:
        with urllib.request.urlopen(req, context=ctx, timeout=90) as src, tmp.open('wb') as dst:
            while True:
                b = src.read(1024*1024)
                if not b:
                    break
                dst.write(b)
        if tmp.stat().st_size < 100:
            raise ValueError(f'Downloaded file suspiciously small: {tmp.stat().st_size}')
        # EDF header begins with ASCII version field '0       '. Verify extension and header.
        if dest.suffix.lower() == '.edf':
            with tmp.open('rb') as f:
                if f.read(8).strip() != b'0':
                    raise ValueError('EDF header invalid (possible error page/partial download)')
        tmp.replace(dest)
    except Exception:
        tmp.unlink(missing_ok=True)
        raise
    return f"DOWNLOADED {dest} ({dest.stat().st_size:,} bytes)"


def run(cases: list[str], root: Path, overwrite: bool = False, annotations_only: bool = False) -> None:
    failed=[]
    for case in cases:
        edf_name=CASES[case]
        folder=root/case
        summary=folder/f'{case}-summary.txt'
        try:
            print(fetch(f'{BASE_URL}/{case}/{case}-summary.txt', summary, overwrite),flush=True)
            intervals=parse_annotation(summary.read_text(encoding='utf-8-sig'), edf_name)
            if not intervals:
                raise ValueError(f'official summary lists no seizure for {edf_name}')
            print(f'  Official annotation: {edf_name}: {intervals}',flush=True)
            if not annotations_only:
                print(f'  EDF download: {edf_name} (tens of MB; may take time)',flush=True)
                print(fetch(f'{BASE_URL}/{case}/{edf_name}', folder/edf_name, overwrite),flush=True)
        except Exception as exc:
            failed.append((case,str(exc)))
            print(f'FAILED {case}: {exc}',flush=True)
    if failed:
        raise SystemExit('Incomplete download; rerun command to resume. Failed: '+', '.join(c for c,_ in failed))
    print('Data preparation complete. All requested files are present.')


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cases',nargs='+',choices=list(CASES),default=list(CASES))
    p.add_argument('--data-dir',type=Path,default=BASE_DIR/'data')
    p.add_argument('--overwrite',action='store_true')
    p.add_argument('--annotations-only',action='store_true')
    a=p.parse_args()
    run(a.cases,a.data_dir,a.overwrite,a.annotations_only)
if __name__=='__main__':main()
