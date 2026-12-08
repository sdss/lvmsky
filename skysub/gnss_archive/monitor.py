"""Live progress page of a GNSS archive: ``/`` is the page, ``/api/state`` the JSON it polls (read-only on the DB)."""

from __future__ import annotations

import json
import os
import shutil
import threading
import time
from collections import defaultdict
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from .archive import DB_NAME, MAX_ATTEMPTS, connect, ymd

PAGE = Path(__file__).resolve().parent / 'monitor.html'
RATE_WINDOW = 1800  # s of finished downloads used for rates and ETA
CELL = {'pending': 'p', 'running': 'r', 'done': 'd', 'missing': 'm', 'failed': 'f'}


def cell(status, attempts):
    """One task as a calendar letter: p not started, q retrying (counts as in progress), r, d, m, f."""
    return 'q' if status == 'pending' and attempts else CELL[status]


def day_status(cells):
    """Calendar colour of a day from its task letters.

    n not started (all p), i in progress (a file running or retrying), s started (some files settled, the rest
    waiting, nothing active), f failed, m missing (all settled, nothing on disk), a partial (some missing on the
    host), d done (every file on disk).
    """
    s = set(cells)
    if not s or s == {'p'}:
        return 'n'
    if s & {'q', 'r'}:
        return 'i'
    if 'p' in s:
        return 's'
    if 'f' in s:
        return 'f'
    if s == {'m'}:
        return 'm'
    return 'a' if 'm' in s else 'd'


def snapshot(root):
    root = Path(root)
    if not (root / DB_NAME).exists():
        return {'error': f'no {DB_NAME} under {root}: run plan first'}
    con = connect(root, readonly=True)
    now = time.time()
    rows = con.execute(
        'SELECT id, source, station, day, host, status, attempts, bytes, origin, finished, seconds, '
        'rel, started FROM tasks ORDER BY day'
    ).fetchall()
    meta = dict(con.execute('SELECT key, value FROM meta').fetchall())
    # rates over the last 30 min, or since the run started if that is shorter (a fresh run is not diluted)
    since = max(now - RATE_WINDOW, float(meta.get('run_started', 0) or 0))
    window = max(60.0, now - since)
    errors = [
        dict(r)
        for r in con.execute(
            'SELECT e.ts, e.host, e.message, t.station, t.day FROM errors e '
            'LEFT JOIN tasks t ON t.id = e.task ORDER BY e.ts DESC LIMIT 25'
        )
    ]
    nights = [r[0] for r in con.execute('SELECT night FROM nights ORDER BY night')]
    con.close()

    days = sorted({r['day'] for r in rows})
    col = {d: k for k, d in enumerate(days)}
    station_cells, station_info = {}, {}
    by_day = defaultdict(list)
    zero = dict.fromkeys(('pending', 'running', 'done', 'missing', 'failed'), 0)
    totals, per_source, per_host = dict(zero), defaultdict(lambda: dict(zero, bytes=0)), {}
    recent = defaultdict(lambda: [0, 0])  # host -> [files, bytes] downloaded in the rate window
    running = []
    for r in rows:
        c = cell(r['status'], r['attempts'])
        st = r['station']
        if st not in station_cells:
            station_cells[st] = ['.'] * len(days)
            station_info[st] = {'station': st, 'source': r['source'], 'host': r['host'], 'bytes': 0, **zero}
        station_cells[st][col[r['day']]] = c
        by_day[r['day']].append(c)
        info = station_info[st]
        info[r['status']] += 1
        info['bytes'] += r['bytes'] or 0
        totals[r['status']] += 1
        src = per_source[r['source']]
        src[r['status']] += 1
        src['bytes'] += r['bytes'] or 0
        h = per_host.setdefault(r['host'], {'host': r['host'], 'left': 0, 'running': 0, 'done_dl': 0, 'bytes_dl': 0})
        if r['status'] in ('pending', 'running'):
            h['left'] += 1
        if r['status'] == 'running':
            h['running'] += 1
            part = root / (r['rel'] + '.part')
            running.append(
                {
                    'station': st,
                    'date': ymd(r['day'])['date'],
                    'host': r['host'],
                    'bytes': part.stat().st_size if part.exists() else 0,
                    'seconds': round(now - (r['started'] or now)),
                }
            )
        if r['origin'] == 'download' and r['status'] == 'done':
            h['done_dl'] += 1
            h['bytes_dl'] += r['bytes'] or 0
            if r['finished'] and r['finished'] >= since:
                recent[r['host']][0] += 1
                recent[r['host']][1] += r['bytes'] or 0
    eta = 0.0
    for host, h in per_host.items():
        files, nbytes = recent[host]
        h['files_per_h'] = round(files * 3600 / window, 1)
        h['mb_per_min'] = round(nbytes / 1e6 * 60 / window, 2)
        h['eta_h'] = round(h['left'] / h['files_per_h'], 1) if h['files_per_h'] else None
        if h['left']:
            eta = max(eta, h['eta_h'] if h['eta_h'] is not None else float('inf'))
    # expected volume of what is left: mean file size and hit rate of the finished tasks of each source
    for src in per_source.values():
        tried = src['done'] + src['missing']
        mean = src['bytes'] / src['done'] if src['done'] else 0
        src['bytes_left_est'] = round((src['pending'] + src['running']) * mean * (src['done'] / tried if tried else 1))
    heartbeat = float(meta.get('heartbeat', 0) or 0)
    return {
        'root': str(root),
        'now': now,
        'planned': meta.get('planned'),
        'nights': len(nights),
        'run_alive': now - heartbeat < 20,
        'run_pid': meta.get('run_pid'),
        'limits': meta.get('limits'),
        'max_attempts': MAX_ATTEMPTS,
        'totals': totals,
        'sources': dict(per_source),
        'hosts': sorted(per_host.values(), key=lambda h: h['host']),
        'eta_h': None if eta == float('inf') else round(eta, 1),
        'running': running,
        'errors': errors,
        'stations': list(station_info.values()),
        'days': [ymd(d)['date'] for d in days],
        'night_days': sorted({ymd(n)['date'] for n in nights}),
        'day_status': ''.join(day_status(by_day[d]) for d in days),
        'cells': {st: ''.join(v) for st, v in station_cells.items()},
    }


class _Handler(BaseHTTPRequestHandler):
    root = None

    def do_GET(self):  # noqa: N802 - http.server API
        if self.path.startswith('/api/state'):
            body, kind = json.dumps(snapshot(self.root)).encode(), 'application/json'
        elif self.path in ('/', '/index.html'):
            body, kind = PAGE.read_bytes(), 'text/html; charset=utf-8'
        else:
            self.send_error(404)
            return
        self.send_response(200)
        self.send_header('Content-Type', kind)
        self.send_header('Cache-Control', 'no-store')
        self.send_header('Content-Length', str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def log_message(self, *args):
        pass


def publish(root, out_dir):
    """Write the page and its state as static files (out/index.html, out/api/state) for any web server."""
    out = Path(out_dir)
    (out / 'api').mkdir(parents=True, exist_ok=True)
    if not (out / 'index.html').exists() or (out / 'index.html').read_bytes() != PAGE.read_bytes():
        shutil.copyfile(PAGE, out / 'index.html')
    tmp = out / 'api' / 'state.tmp'
    tmp.write_text(json.dumps(snapshot(root)))
    os.replace(tmp, out / 'api' / 'state')


def publish_loop(root, out_dir, stop, every=15.0):
    while True:
        try:
            publish(root, out_dir)
        except Exception as e:  # noqa: BLE001 - a full disk or a locked DB must not stop the download
            print(f'publish failed: {e!r}', flush=True)
        if stop.wait(every):
            publish(root, out_dir)
            return


def serve(root, host='127.0.0.1', port=8787, background=False):
    handler = type('Handler', (_Handler,), {'root': Path(root)})
    server = ThreadingHTTPServer((host, port), handler)
    server.daemon_threads = True
    if background:
        threading.Thread(target=server.serve_forever, daemon=True).start()
    else:
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass
    return server
