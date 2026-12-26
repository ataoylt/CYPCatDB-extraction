"""Locked, resumable original-PDF AI review of remaining P1 events.

One paper per Codex process; launchd starts this runner at load and checks hourly.
Only validated JSONL science decisions count. The runner never writes formal SQLite.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import fcntl
import hashlib
import json
import os
import re
import subprocess
import sys
import time
import pymupdf
from concurrent.futures import ThreadPoolExecutor, as_completed
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MASTER = Path('/Users/yangliantao/Desktop/程序设计报告/deliverables/PCYPCatDB_DUAL_SMILES_2124_EVIDENCE_01/CORE_2124/P1_1907_EVENT_QUOTE_DETAIL.tsv')
OUT = ROOT / 'work/P1_evidence_review_20261118'
RUN = OUT / 'runner'
CODEX = Path('/Applications/ChatGPT.app/Contents/Resources/codex-cli/CodexCLI.app/Contents/MacOS/codex')
BASELINE_PMIDS = {'27703160', '30472753', '28165039', '26801524', '36818367', '10681464', '22215681', '40435688', '20843794'}
VALID_VERDICTS = {'VERIFIED', 'PARTIAL', 'MISATTRIBUTED', 'SECONDARY', 'NEGATIVE', 'UNRESOLVED'}
REQUIRED = {'event_id', 'candidate_id', 'pmid', 'enzyme', 'substrate', 'product', 'primary_quote_sha256',
            'primary_quote_preserved_in_master', 'p1_ai_review_verdict', 'p1_ai_review_basis',
            'p1_ai_source_locator', 'p1_ai_recommended_action', 'p1_ai_local_pdf_sha256',
            'p1_ai_limitation', 'p1_human_verdict', 'auto_admit', 'formal_db_written',
            'reviewer_type', 'review_status'}


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def atomic_json(path: Path, value) -> None:
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(value, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    os.replace(tmp, path)


def source_rows():
    with MASTER.open(encoding='utf-8-sig', newline='') as f:
        all_rows = list(csv.DictReader(f, delimiter='\t'))
    assert len(all_rows) == len({r['event_id'] for r in all_rows}) == 1907
    remaining = [r for r in all_rows if r['pmid_assigned'] not in BASELINE_PMIDS]
    assert len(remaining) == 1755
    by_pmid = defaultdict(list)
    for row in remaining:
        by_pmid[row['pmid_assigned']].append(row)
    return by_pmid


def output_for(pmid: str) -> Path:
    return OUT / f'P1_REVIEW_PMID{pmid}_AI独立复核.jsonl'


def existing_output_for(pmid: str) -> Path:
    if pmid == '37186600':
        return OUT / 'P1_BATCH02_PMID37186600_AI独立复核.jsonl'
    if pmid == '16359558':
        return OUT / 'P1_BATCH02_PMID16359558_AI独立复核.jsonl'
    if pmid == '26220670':
        return OUT / 'P1_BATCH02_PMID26220670_AI独立复核.jsonl'
    if pmid in {'11463295', '12228585', '14617078', '15271351', '18230623'}:
        return OUT / 'P1_BATCH02_NEW5_PDF_11_AI独立复核.jsonl'
    return output_for(pmid)


def validate(pmid: str, source: list[dict], path: Path, strict: bool) -> tuple[bool, str]:
    if not path.is_file():
        return False, 'missing output'
    try:
        data = [json.loads(line) for line in path.read_text(encoding='utf-8').splitlines() if line.strip()]
        if not strict:  # The original 11-row file contains five distinct PMIDs.
            data = [r for r in data if r.get('pmid') == pmid]
        ids = {r['event_id'] for r in data}
        if len(data) != len(ids) or ids != {r['event_id'] for r in source}:
            return False, 'event-ID set/count mismatch'
        pdf = ROOT / 'output/pdfs' / f'{pmid}.pdf'
        pdfhash = sha(pdf) if pdf.is_file() else ''
        source_pdf = pymupdf.open(pdf) if pdf.is_file() and any(r.get('p1_ai_original_pdf_excerpt') for r in data) else None
        by_id = {r['event_id']: r for r in source}
        for r in data:
            s = by_id[r['event_id']]
            # Six legacy result files use the blank-field alias
            # `p1_ai_human_verdict`.  It is accepted only when blank and only
            # as a read compatibility alias: it is never treated as a human
            # decision or written back over the source result.
            missing = REQUIRED - set(r)
            legacy_blank_human_alias = (
                missing == {'p1_human_verdict'}
                and r.get('p1_ai_human_verdict') == ''
            )
            if strict and missing and not legacy_blank_human_alias:
                return False, 'missing required keys'
            if r['candidate_id'] != s['candidate_id'] or r['pmid'] != pmid:
                return False, 'identity mismatch'
            if r['p1_ai_review_verdict'] not in VALID_VERDICTS:
                return False, 'invalid verdict'
            if r['primary_quote_sha256'] != hashlib.sha256(s['primary_quote'].encode()).hexdigest():
                return False, 'quote hash mismatch'
            if r['p1_ai_local_pdf_sha256'] != pdfhash:
                return False, 'PDF hash mismatch'
            human_verdict = r.get('p1_human_verdict', r.get('p1_ai_human_verdict'))
            if human_verdict != '' or r['auto_admit'] != 'N' or r['formal_db_written'] != 'N':
                return False, 'admission/human boundary changed'
            if not str(r.get('p1_ai_review_basis', '')).strip() or not str(r.get('p1_ai_source_locator', '')).strip():
                return False, 'missing scientific basis/locator'
            excerpt = r.get('p1_ai_original_pdf_excerpt', '')
            if excerpt:
                page = r.get('p1_ai_original_pdf_page')
                if not isinstance(page, int) or page < 1 or source_pdf is None or page > len(source_pdf):
                    return False, 'invalid original PDF excerpt page'
                if re.sub(r'\s+', ' ', excerpt).strip().casefold() not in re.sub(r'\s+', ' ', source_pdf[page - 1].get_text()).strip().casefold():
                    return False, 'original PDF excerpt not replayed'
            elif r.get('p1_ai_original_pdf_page') not in (None, ''):
                return False, 'original PDF excerpt page without excerpt'
        if source_pdf is not None:
            source_pdf.close()
        return True, 'ok'
    except Exception as exc:
        return False, repr(exc)


def completed(by_pmid):
    done = {}
    for pmid, rows in by_pmid.items():
        path = existing_output_for(pmid)
        ok, reason = validate(pmid, rows, path, strict=path == output_for(pmid))
        if ok:
            done[pmid] = {'rows': len(rows), 'path': str(path), 'sha256': sha(path)}
    return done


def finalize_when_complete(by_pmid, done):
    """Assemble review-only deliverables only when all 1,907 IDs are covered."""
    if len(done) != len(by_pmid):
        return
    batch01 = OUT / 'P1_BATCH01_152_AI独立复核_原样保存.tsv'
    with batch01.open(encoding='utf-8-sig', newline='') as f:
        first = list(csv.DictReader(f, delimiter='\t'))
    assert len(first) == 152
    assembled = []
    for r in first:
        assembled.append({
            'event_id': r['event_id'], 'candidate_id': r['candidate_id'],
            'pmid': r['pmid_assigned'], 'enzyme': r['enzyme'],
            'substrate': r['substrate'], 'product': r['product'],
            'primary_quote_sha256': hashlib.sha256(r['primary_quote'].encode()).hexdigest(),
            'p1_ai_review_verdict': r['p1_ai_review_verdict'],
            'p1_ai_review_basis': r['p1_ai_review_basis'],
            'p1_ai_source_locator': r['p1_ai_source_locator'],
            'p1_ai_recommended_action': r['p1_ai_recommended_action'],
            'p1_ai_limitation': r['p1_ai_limitation'],
            'p1_human_verdict': '', 'auto_admit': 'N', 'formal_db_written': 'N',
            'review_origin': 'BATCH01_HUMAN_REPORT_LEVEL_APPROVED',
        })
    for pmid in sorted(by_pmid):
        path = existing_output_for(pmid)
        for line in path.read_text(encoding='utf-8').splitlines():
            r = json.loads(line)
            if r['pmid'] != pmid:
                continue
            r['review_origin'] = 'AI_PENDING_HUMAN_REVIEW'
            assembled.append(r)
    assert len(assembled) == len({r['event_id'] for r in assembled}) == 1907
    assert all(r['p1_ai_review_verdict'] in VALID_VERDICTS for r in assembled)
    assert all(r['p1_human_verdict'] == '' and r['formal_db_written'] == 'N' for r in assembled)
    assembled.sort(key=lambda r: (r['pmid'], r['event_id']))
    dest = OUT / 'P1_ALL1907_AI_REVIEW_FOR_HUMAN.jsonl'
    tmp = dest.with_suffix('.jsonl.tmp')
    tmp.write_text(''.join(json.dumps(r, ensure_ascii=False) + '\n' for r in assembled), encoding='utf-8')
    os.replace(tmp, dest)
    counts = dict(Counter(r['p1_ai_review_verdict'] for r in assembled))
    atomic_json(OUT / 'P1_ALL1907_REVIEW_READY.json', {
        'state': 'AI_EVIDENCE_REVIEW_COMPLETE_HUMAN_REVIEW_PENDING',
        'events': len(assembled), 'batch01_human_report_approved': 152,
        'human_row_verdicts_blank': 1907,
        'verdict_counts': counts,
        'formal_admissions': 0, 'source_master_sha256': sha(MASTER),
        'review_jsonl_sha256': sha(dest),
        'completed_utc': dt.datetime.now(dt.timezone.utc).isoformat(),
    })
    report = [
        '# PCYPCatDB P1 全量 AI 原文证据复核', '',
        '状态：1,907 条 AI 证据工作层复核输出齐全，等待用户逐条或批次审核。', '',
        '本报告不代表正式 Event/Claim 准入，不改变 A/B、Gold/G6，也不代表逐条人工签核。', '',
        '| 分类 | 条数 |', '|---|---:|',
    ]
    report += [f'| {key} | {counts.get(key, 0)} |' for key in
               ('VERIFIED', 'PARTIAL', 'MISATTRIBUTED', 'SECONDARY', 'NEGATIVE', 'UNRESOLVED')]
    report += ['', f'逐条结果：`{dest}`', f'结果 SHA256：`{sha(dest)}`',
               f'原始总表 SHA256：`{sha(MASTER)}`', '',
               '第一批 152 条具备用户对 AI 报告的批次级认可；全部逐条 `p1_human_verdict` 保持空白。',
               '各条结果保留原始引文哈希、PDF 哈希、原文页码/图表位置、判断依据和具体限制。', '']
    (OUT / 'P1_ALL1907_审阅摘要.md').write_text('\n'.join(report), encoding='utf-8')
    try:
        subprocess.run(['osascript', '-e',
                        'display notification "1,907 条 AI 证据复核已完成，审阅包已生成" with title "PCYPCatDB P1"'],
                       check=False, timeout=10, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    except Exception:
        pass  # Notification failure never changes scientific completion state.


def run_one(pmid, rows, attempts):
    pdf = ROOT / 'output/pdfs' / f'{pmid}.pdf'
    if not pdf.is_file():
        return {'code': 'PDF_MISSING', 'pmid': pmid}
    inp = RUN / f'input_PMID{pmid}.json'
    atomic_json(inp, {'pmid': pmid, 'pdf': str(pdf), 'pdf_sha256': sha(pdf),
                      'events': rows, 'event_count': len(rows)})
    dest = output_for(pmid)
    log = RUN / f'PMID{pmid}_attempt{attempts}.jsonl'
    prompt = (ROOT / 'scripts/p1_review_prompt.md').read_text(encoding='utf-8')
    prompt += f'\nInput JSON: {inp}\nOriginal PDF: {pdf}\nOutput JSONL: {dest}\nPMID: {pmid}\nExpected rows: {len(rows)}\n'
    cmd = [str(CODEX), 'exec', '--skip-git-repo-check', '--approve-for-me', '--json', '-C', str(ROOT), '-']
    atomic_json(RUN / 'status.json', {'state': 'RUNNING_PAPER', 'pmid': pmid, 'rows': len(rows),
                                      'pid': os.getpid(), 'log': str(log), 'started_utc': dt.datetime.now(dt.timezone.utc).isoformat()})
    try:
        with log.open('w') as f:
            proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=f, stderr=subprocess.STDOUT, cwd=ROOT)
            try:
                proc.communicate(prompt.encode(), timeout=7200)
            except subprocess.TimeoutExpired:
                proc.terminate()
                try:
                    proc.wait(timeout=30)
                except subprocess.TimeoutExpired:
                    proc.kill()
                    proc.wait()
                return {'code': 'TIMEOUT', 'pmid': pmid, 'log': str(log)}
            code = proc.returncode
    except Exception as exc:
        return {'code': 'PROCESS_ERROR', 'pmid': pmid, 'error': repr(exc), 'log': str(log)}
    ok, reason = validate(pmid, rows, dest, strict=True)
    if not ok and code != 0:
        tail = log.read_text(encoding='utf-8', errors='replace')[-8000:]
        if 'usage limit' in tail or 'purchase more credits' in tail:
            return {'code': 'QUOTA_LIMIT', 'pmid': pmid,
                    'process_returncode': code, 'validation': reason, 'log': str(log)}
        if 'request timed out' in tail or 'Reconnecting...' in tail or 'backend-api/ps/mcp' in tail:
            return {'code': 'SERVICE_UNAVAILABLE', 'pmid': pmid,
                    'process_returncode': code, 'validation': reason, 'log': str(log)}
        if 'workspace routing discovery failed' in tail:
            return {'code': 'SERVICE_UNAVAILABLE', 'pmid': pmid,
                    'process_returncode': code, 'validation': reason, 'log': str(log)}
    return {'code': 'OK' if ok else 'INVALID_OUTPUT', 'pmid': pmid,
            'process_returncode': code, 'validation': reason, 'log': str(log)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--status', action='store_true')
    parser.add_argument('--once', action='store_true')
    parser.add_argument('--workers', type=int, default=5,
                        help='Independent original-PDF papers to review concurrently (default: 5).')
    args = parser.parse_args()
    RUN.mkdir(parents=True, exist_ok=True)
    by_pmid = source_rows()
    done = completed(by_pmid)
    if args.status:
        print(json.dumps({'total_pmids': len(by_pmid), 'completed_pmids': len(done),
                          'completed_events': sum(x['rows'] for x in done.values()),
                          'remaining_events': sum(len(v) for k, v in by_pmid.items() if k not in done)}, ensure_ascii=False))
        return
    lock = (RUN / 'runner.lock').open('a+')
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        print('Another live P1 runner holds the lock')
        return
    lock.seek(0)
    lock.truncate()
    lock.write(str(os.getpid()))
    lock.flush()
    attempts_path = RUN / 'attempts.json'
    attempts = json.loads(attempts_path.read_text()) if attempts_path.exists() else {}
    pending = sorted(((pmid, rows) for pmid, rows in by_pmid.items() if pmid not in done),
                     key=lambda x: (-len(x[1]), x[0]))
    worker_count = max(1, min(args.workers, 5))
    for batch_start in range(0, len(pending), worker_count):
        if (RUN / 'STOP').exists():
            break
        batch = pending[batch_start:batch_start + worker_count]
        work = {}
        with ThreadPoolExecutor(max_workers=len(batch), thread_name_prefix='p1-pdf') as pool:
            for pmid, rows in batch:
                attempt_num = attempts.get(pmid, {}).get('attempt_count', 0) + 1
                work[pool.submit(run_one, pmid, rows, attempt_num)] = (pmid, attempt_num)
            outcomes = {}
            for future in as_completed(work):
                pmid, attempt_num = work[future]
                try:
                    outcomes[pmid] = (attempt_num, future.result())
                except Exception as exc:
                    outcomes[pmid] = (attempt_num, {'code': 'PROCESS_ERROR', 'pmid': pmid,
                                                    'error': repr(exc)})
        stop_after_batch = False
        for pmid, rows in batch:
            attempt_num, result = outcomes[pmid]
            attempts[pmid] = {'attempt_count': attempt_num, 'last_result': result,
                              'last_attempt_utc': dt.datetime.now(dt.timezone.utc).isoformat()}
            if result['code'] in {'SERVICE_UNAVAILABLE', 'QUOTA_LIMIT'}:
                stop_after_batch = True
        atomic_json(attempts_path, attempts)
        done = completed(by_pmid)
        atomic_json(RUN / 'checkpoint.json', {'total_pmids': len(by_pmid), 'completed_pmids': len(done),
                                              'completed_events': sum(x['rows'] for x in done.values()),
                                              'remaining_events': sum(len(v) for k, v in by_pmid.items() if k not in done),
                                              'completed': done, 'last_result': outcomes[batch[-1][0]][1],
                                              'updated_utc': dt.datetime.now(dt.timezone.utc).isoformat()})
        atomic_json(OUT / 'P1_CONTINUATION.json', {
            'master_events': 1907, 'batch01_approved_work_layer_events': 152,
            'other_events_with_validated_ai_review': sum(x['rows'] for x in done.values()),
            'remaining_without_validated_ai_review': sum(len(v) for k, v in by_pmid.items() if k not in done),
            'review_complete': len(done) == len(by_pmid),
            'formal_event_claim_changes_by_review_process': 0,
            'formal_source_sync_receipt': str(OUT / 'P1_FORMAL_SYNC_RECEIPT.json'),
            'updated_utc': dt.datetime.now(dt.timezone.utc).isoformat(),
        })
        if stop_after_batch:
            break  # Hourly launchd check retries after quota/service recovery.
        if args.once:
            break
    done = completed(by_pmid)
    finalize_when_complete(by_pmid, done)
    # The initial review and literal-excerpt repair are deliberately separate:
    # a valid six-tier judgment is never discarded just because its old quote
    # was not replayable.  Once all ordinary P1 papers are covered, continue
    # with the 573-row repair queue before declaring the evidence layer ready.
    if len(done) == len(by_pmid):
        repair = subprocess.run(
            [sys.executable, str(ROOT / 'scripts' / 'p1_quote_remediation_runner.py'), '--workers', '5'],
            cwd=ROOT, capture_output=True, text=True, timeout=14 * 24 * 3600,
        )
        with (RUN / 'quote_remediation.log').open('a', encoding='utf-8') as log:
            log.write(json.dumps({'returncode': repair.returncode,
                                  'stdout': repair.stdout[-4000:], 'stderr': repair.stderr[-4000:],
                                  'utc': dt.datetime.now(dt.timezone.utc).isoformat()},
                                 ensure_ascii=False) + '\n')
    sync_ok = True
    for script in ('p1_prepare_formal_routes.py', 'p1_sync_formal_routes.py'):
        result = subprocess.run([sys.executable, str(ROOT / 'scripts' / script)], cwd=ROOT,
                                capture_output=True, text=True, timeout=900)
        with (RUN / 'formal_source_sync.log').open('a', encoding='utf-8') as log:
            log.write(json.dumps({'script': script, 'returncode': result.returncode,
                                  'stdout': result.stdout[-3000:], 'stderr': result.stderr[-3000:],
                                  'utc': dt.datetime.now(dt.timezone.utc).isoformat()}, ensure_ascii=False) + '\n')
        if result.returncode:
            sync_ok = False
            break
    state = 'ALL_P1_AI_REVIEW_OUTPUTS_VALIDATED_PENDING_HUMAN_REVIEW' if len(done) == len(by_pmid) else ('WAITING_FOR_QUOTA_OR_SERVICE' if attempts and list(attempts.values())[-1]['last_result']['code'] in {'QUOTA_LIMIT', 'SERVICE_UNAVAILABLE'} else 'RUN_ENDED_WITH_PENDING_PAPERS')
    if not sync_ok:
        state = 'FORMAL_SOURCE_SYNC_RETRY_REQUIRED'
    atomic_json(RUN / 'status.json', {'state': state, 'pid': os.getpid(), 'completed_pmids': len(done),
                                      'remaining_pmids': len(by_pmid) - len(done),
                                      'remaining_events': sum(len(v) for k, v in by_pmid.items() if k not in done),
                                      'updated_utc': dt.datetime.now(dt.timezone.utc).isoformat()})
    print(state)


if __name__ == '__main__':
    main()
