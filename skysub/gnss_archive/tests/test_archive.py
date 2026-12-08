"""gnss_archive against a fake local HTTP host: planning, transitions, missing files, retries, resume after a kill."""

import json
import os
import signal
import sqlite3
import subprocess
import sys
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import pytest

from skysub.gnss_archive import archive, monitor
from skysub.gnss_archive.cli import parse_nights, read_nights_csv

LVMSKY = Path(__file__).resolve().parents[3]
BODY = b'\x1f\x8b' + bytes(range(256)) * 800  # gzip magic + 204,800 bytes


class FakeHost(BaseHTTPRequestHandler):
    files, fail_first, slow, log = {}, {}, set(), []

    def do_GET(self):  # noqa: N802
        rng = self.headers.get('Range')
        self.log.append((self.path, rng))
        if self.fail_first.get(self.path, 0) > 0:
            self.fail_first[self.path] -= 1
            return self.send_error(503)
        if self.path.startswith('/ramsac/') and self.path not in self.files:
            return self.send_error(403)
        if self.path not in self.files:
            return self.send_error(404)
        body, start = self.files[self.path], 0
        if rng:
            start = int(rng.split('=')[1].split('-')[0])
            self.send_response(206)
            self.send_header('Content-Range', f'bytes {start}-{len(body) - 1}/{len(body)}')
        else:
            self.send_response(200)
        self.send_header('Content-Length', str(len(body) - start))
        self.end_headers()
        for k in range(start, len(body), 10_000):
            self.wfile.write(body[k : k + 10_000])
            if self.path in self.slow:
                time.sleep(0.1)

    def log_message(self, *a):
        pass


@pytest.fixture
def host(monkeypatch):
    FakeHost.files, FakeHost.fail_first, FakeHost.slow, FakeHost.log = {}, {}, set(), []
    server = ThreadingHTTPServer(('127.0.0.1', 0), FakeHost)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    base = f'http://127.0.0.1:{server.server_port}'
    monkeypatch.setattr(archive, 'MISSING_403_HOSTS', {f'127.0.0.1:{server.server_port}'})
    yield base
    server.shutdown()


def rows(base):
    """Three fake stations: an IGS-like long name with an _S_ fallback, a plain one, a RAMSAC-like one (403)."""
    return [
        {
            'station': 'AAAA00CHL',
            'source': 'IGS',
            'dest': 'obs/{yyyy}/{doy}/{name}',
            'url_pattern': f'{base}/igs/{{sta9}}_R_{{yyyy}}{{doy}}0000_01D_30S_MO.crx.gz|'
            f'{base}/igs/{{sta9}}_S_{{yyyy}}{{doy}}0000_01D_30S_MO.crx.gz',
        },
        {
            'station': 'BBBB',
            'source': 'SONEL',
            'dest': 'obs/{yyyy}/{doy}/{name}',
            'url_pattern': f'{base}/sonel/{{sta4}}{{doy}}0.{{yy}}d.Z',
        },
        {
            'station': 'CCCC',
            'source': 'RAMSAC',
            'dest': 'obs/{yyyy}/{doy}/{name}',
            'url_pattern': f'{base}/ramsac/{{sta4}}{{doy}}0.{{yy}}d.Z',
        },
    ]


def statuses(root):
    con = sqlite3.connect(Path(root) / archive.DB_NAME)
    out = {(s, d): (st, n) for s, d, st, n in con.execute('SELECT station, day, status, attempts FROM tasks')}
    con.close()
    return out


def test_nights_input(tmp_path):
    assert parse_nights(['60941-60943', '61000']) == [60941, 60942, 60943, 61000]
    (tmp_path / 'a.csv').write_text('x,night_mjd\n1,60941.0\n2,60941\n3,60950\n')
    (tmp_path / 'b.txt').write_text('60941\n60950\n')
    assert read_nights_csv(tmp_path / 'a.csv') == read_nights_csv(tmp_path / 'b.txt') == [60941, 60950]


def test_plan_days_reuse_and_missing_list(tmp_path, host):
    old = tmp_path / 'old'  # WP2-style cache: other file name, own missing.txt
    (old / 'obs/2025/266').mkdir(parents=True)
    (old / 'obs/2025/266/AAAA00CHL_2025266_01D_30S_MO.crx.gz').write_bytes(BODY)
    (old / 'missing.txt').write_text('obs/2025/267/bbbb2670.25d.Z\n')
    root = tmp_path / 'root'
    out = archive.plan(root, [60941, 60942], reuse=[old], station_rows=rows(host))
    assert out == {'nights': 2, 'days': 3, 'added': 9, 'reused': 1, 'missing_listed': 1, 'tasks_total': 9}
    s = statuses(root)
    assert s[('AAAA00CHL', 60941)] == ('done', 0) and s[('BBBB', 60942)] == ('missing', 0)
    assert archive.plan(root, [60942], station_rows=rows(host))['added'] == 0  # idempotent
    assert not (old / 'obs/2025/266/AAAA00CHL_R_20252660000_01D_30S_MO.crx.gz').exists()  # reuse never copies


def test_run_done_missing_fallback_and_retry(tmp_path, host):
    FakeHost.files = {'/igs/AAAA00CHL_S_20252660000_01D_30S_MO.crx.gz': BODY, '/sonel/bbbb2660.25d.Z': BODY}
    FakeHost.fail_first = {'/sonel/bbbb2660.25d.Z': 2}
    root = tmp_path / 'root'
    archive.plan(root, [60941], station_rows=rows(host))
    with sqlite3.connect(root / archive.DB_NAME) as con:  # keep the test to UT day 60941
        con.execute('DELETE FROM tasks WHERE day != 60941')
    result = archive.Archive(root, min_interval=0, backoff=0.05, log=lambda m: None).run()
    assert result == {'done': 2, 'missing': 1}
    s = statuses(root)
    assert s[('AAAA00CHL', 60941)] == ('done', 0)  # _R_ 404, then the _S_ fallback
    assert s[('BBBB', 60941)] == ('done', 2)  # two 503 answers, then success
    assert s[('CCCC', 60941)] == ('missing', 0)  # RAMSAC-style 403
    assert (root / 'obs/2025/266/AAAA00CHL_R_20252660000_01D_30S_MO.crx.gz').read_bytes() == BODY
    assert not list(root.rglob('*.part'))
    n = len(FakeHost.log)
    assert archive.Archive(root, min_interval=0, log=lambda m: None).run() == {'done': 2, 'missing': 1}
    assert len(FakeHost.log) == n  # nothing is asked again
    snap = monitor.snapshot(root)
    assert snap['day_status'] == 'a' and snap['cells']['CCCC'] == 'm' and snap['totals']['done'] == 2


def test_failed_after_max_attempts_and_retry_failed(tmp_path, host, monkeypatch):
    monkeypatch.setattr(archive, 'MAX_ATTEMPTS', 2)
    FakeHost.files = {'/sonel/bbbb2660.25d.Z': BODY}
    FakeHost.fail_first = {'/sonel/bbbb2660.25d.Z': 5}
    root = tmp_path / 'root'
    archive.plan(root, [60941], station_rows=rows(host)[1:2])
    with sqlite3.connect(root / archive.DB_NAME) as con:
        con.execute('DELETE FROM tasks WHERE day != 60941')
    assert archive.Archive(root, min_interval=0, backoff=0.05, log=lambda m: None).run() == {'failed': 1}
    assert monitor.snapshot(root)['day_status'] == 'f'
    assert archive.reset(root) == 1
    FakeHost.fail_first = {}
    assert archive.Archive(root, min_interval=0, backoff=0.05, log=lambda m: None).run() == {'done': 1}


def test_resume_after_kill(tmp_path, host):
    path = '/sonel/bbbb2660.25d.Z'
    FakeHost.files, FakeHost.slow = {path: BODY}, {path}
    root = tmp_path / 'root'
    archive.plan(root, [60941], station_rows=rows(host)[1:2])
    with sqlite3.connect(root / archive.DB_NAME) as con:
        con.execute('DELETE FROM tasks WHERE day != 60941')
    part = root / 'obs/2025/266/bbbb2660.25d.Z.part'
    proc = subprocess.Popen(
        [
            sys.executable,
            '-m',
            'skysub.gnss_archive',
            'run',
            '--root',
            str(root),
            '--no-monitor',
            '--min-interval',
            '0',
        ],
        cwd=LVMSKY,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    t0 = time.time()
    while not (part.exists() and part.stat().st_size >= 50_000) and time.time() - t0 < 30:
        time.sleep(0.05)
    proc.send_signal(signal.SIGTERM)  # as `kill PID`; the laptop lid closing leaves the same state
    proc.wait(30)
    got = part.stat().st_size
    assert 0 < got < len(BODY)
    assert statuses(root)[('BBBB', 60941)][0] in ('pending', 'running')
    FakeHost.slow = set()
    assert archive.Archive(root, min_interval=0, log=lambda m: None).run() == {'done': 1}
    assert (root / 'obs/2025/266/bbbb2660.25d.Z').read_bytes() == BODY
    assert FakeHost.log[-1] == (path, f'bytes={got}-')  # resumed with a range request, not from zero
    assert os.path.getsize(root / 'obs/2025/266/bbbb2660.25d.Z') == len(BODY)


@pytest.mark.parametrize(
    'cells, expected',
    [
        ('', 'n'),
        ('pp', 'n'),
        ('pq', 'i'),
        ('dp', 's'),
        ('dr', 'i'),
        ('dd', 'd'),
        ('dm', 'a'),
        ('mm', 'm'),
        ('df', 'f'),
        ('fp', 's'),
        ('fr', 'i'),
    ],
)
def test_day_status(cells, expected):
    assert monitor.day_status(cells) == expected


def test_cell_retrying_is_in_progress():
    assert monitor.cell('pending', 0) == 'p' and monitor.cell('pending', 1) == 'q' and monitor.cell('done', 0) == 'd'


def test_run_only_some_nights(tmp_path, host):
    root = tmp_path / 'root'
    archive.plan(root, [60941, 60950], station_rows=rows(host)[1:2])
    job = archive.Archive(root, min_interval=0, fetch=lambda url, part: part.write_bytes(BODY), nights=[60950])
    job.log = lambda m: None
    assert job.run() == {'done': 2, 'pending': 2}
    assert {d for (_, d), (st, _) in statuses(root).items() if st == 'done'} == {60950, 60951}


def test_publish_static_monitor_and_relative_paths(tmp_path, host):
    root = tmp_path / 'root'
    archive.plan(root, [60941], station_rows=rows(host)[1:2])
    archive.Archive(root, min_interval=0, fetch=lambda url, part: part.write_bytes(BODY), log=lambda m: None).run()
    with sqlite3.connect(root / archive.DB_NAME) as con:
        assert {p for (p,) in con.execute('SELECT path FROM tasks')} == {
            'obs/2025/266/bbbb2660.25d.Z',
            'obs/2025/267/bbbb2670.25d.Z',
        }
    monitor.publish(root, root / 'monitor')
    state = json.loads((root / 'monitor/api/state').read_text())
    assert state['totals']['done'] == 2 and (root / 'monitor/index.html').read_bytes() == monitor.PAGE.read_bytes()


def test_replan_imports_moved_files_and_misses(tmp_path, host):
    """Files copied into the root from another machine count as done, also over a row marked missing."""
    root, other = tmp_path / 'root', tmp_path / 'import'
    archive.plan(root, [60941], station_rows=rows(host)[1:3])
    with sqlite3.connect(root / archive.DB_NAME) as con:
        con.execute("UPDATE tasks SET status='missing' WHERE station='BBBB' AND day=60941")
    (root / 'obs/2025/266').mkdir(parents=True)
    (root / 'obs/2025/266/bbbb2660.25d.Z').write_bytes(BODY)
    other.mkdir()
    (other / 'missing.txt').write_text('obs/2025/266/cccc2660.25d.Z\n')
    out = archive.plan(root, [60941], reuse=[other], station_rows=rows(host)[1:3])
    assert out['reused'] == 1 and out['missing_listed'] == 1
    s = statuses(root)
    assert s[('BBBB', 60941)][0] == 'done' and s[('CCCC', 60941)][0] == 'missing' and s[('BBBB', 60942)][0] == 'pending'
