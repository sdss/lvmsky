"""Resumable, polite, per-host parallel download of raw GNSS station-days for LVM corpus nights.

A task is one file: (source, station, UT day). ``plan`` writes the tasks to ``ROOT/archive.sqlite``; ``Archive.run``
downloads them with one small thread pool per host. Every state change is committed at once, so killing the process
loses at most the bytes of the files in flight, and those are resumed from their ``.part`` files.
"""

from __future__ import annotations

import csv
import datetime as dt
import fcntl
import json
import os
import sqlite3
import subprocess
import threading
import time
from pathlib import Path
from urllib.parse import urlsplit

HERE = Path(__file__).resolve().parent
STATIONS_CSV = HERE / 'stations.csv'
USER_AGENT = 'lvmsky-research/1.0 (curl)'
DB_NAME = 'archive.sqlite'
HOST_LIMITS = {'igs.bkg.bund.de': 2, 'ramsac.ign.gob.ar': 2}  # every other host: 1 stream
MISSING_403_HOSTS = {'ramsac.ign.gob.ar'}  # RAMSAC answers 403 for a station-day it does not have
MAGIC = (b'\x1f\x8b', b'\x1f\x9d', b'PK\x03\x04')  # gzip, Unix compress, zip: every product here is one of them
MAX_ATTEMPTS = 8
NETWORK_DOWN = {5, 6, 7}  # curl: cannot resolve proxy / host, cannot connect (laptop asleep or offline)
TERMINAL = ('done', 'missing', 'failed')
CHILDREN = set()  # running curl processes, killed when a run stops so no orphan keeps writing a .part file

SCHEMA = """
CREATE TABLE IF NOT EXISTS tasks (
  id INTEGER PRIMARY KEY, source TEXT, station TEXT, day INTEGER, host TEXT, rel TEXT UNIQUE, urls TEXT,
  status TEXT DEFAULT 'pending', origin TEXT, path TEXT, url TEXT, part_url TEXT, bytes INTEGER DEFAULT 0,
  attempts INTEGER DEFAULT 0, next_try REAL DEFAULT 0, error TEXT, started REAL, finished REAL, seconds REAL,
  UNIQUE (source, station, day));
CREATE INDEX IF NOT EXISTS tasks_pick ON tasks (host, status, day);
CREATE TABLE IF NOT EXISTS nights (night INTEGER PRIMARY KEY);
CREATE TABLE IF NOT EXISTS errors (ts REAL, task INTEGER, host TEXT, message TEXT);
CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT);
"""


def ymd(mjd):
    d = dt.date(1858, 11, 17) + dt.timedelta(days=int(mjd))
    return {
        'yyyy': f'{d.year}',
        'yy': f'{d.year % 100:02d}',
        'doy': f'{d.timetuple().tm_yday:03d}',
        'week': str((int(mjd) - 44244) // 7),
        'date': d.isoformat(),
    }


def stations(path=STATIONS_CSV):
    with open(path) as f:
        return [r for r in csv.DictReader(f) if not r['station'].startswith('#')]


def connect(root, readonly=False):
    db = Path(root) / DB_NAME
    if readonly:
        con = sqlite3.connect(f'file:{db}?mode=ro', uri=True, timeout=30, check_same_thread=False)
    else:
        Path(root).mkdir(parents=True, exist_ok=True)
        con = sqlite3.connect(db, timeout=60, check_same_thread=False)
        con.execute('PRAGMA journal_mode=WAL')
        con.executescript(SCHEMA)
    con.row_factory = sqlite3.Row
    return con


def day_tasks(day, station_rows):
    """(source, station, rel, urls) of every file of one UT day; rel is the row's dest pattern under the root."""
    p = ymd(day)
    out = []
    for s in station_rows:
        urls = [u.format(sta9=s['station'], sta4=s['station'][:4].lower(), **p) for u in s['url_pattern'].split('|')]
        out.append((s['source'], s['station'], s['dest'].format(name=urls[0].rsplit('/', 1)[1], **p), urls))
    return out


def aliases(rel):
    """Names the same file has in the older WP2 cache (``<STA9>_<yyyy><doy>_01D_30S_MO.crx.gz``)."""
    head, name = rel.rsplit('/', 1)
    if name[9:12] in ('_R_', '_S_') and name.endswith('_01D_30S_MO.crx.gz'):
        return [rel, f'{head}/{name[:9]}_{name[12:19]}_01D_30S_MO.crx.gz']
    return [rel]


def _stored(path, root):
    """Path as stored in the state: relative inside the root (so the root can move), absolute outside it."""
    try:
        return str(path.resolve().relative_to(Path(root).resolve()))
    except ValueError:
        return str(path.resolve())


def _missing_lists(roots):
    out = set()
    for r in roots:
        p = Path(r) / 'missing.txt'
        if p.exists():
            out |= set(p.read_text().split())
    return out


def plan(root, nights, reuse=(), station_rows=None):
    """Add the tasks of UT days N and N+1 of every night; mark files already on disk and listed misses. Idempotent."""
    station_rows = stations() if station_rows is None else station_rows
    roots = [Path(root), *map(Path, reuse)]
    missing = _missing_lists(roots)
    con = connect(root)
    added = reused = known_missing = 0
    with con:
        con.executemany('INSERT OR IGNORE INTO nights VALUES (?)', [(int(n),) for n in nights])
        days = sorted({int(n) + k for n in nights for k in (0, 1)})
        for day in days:
            for source, station, rel, urls in day_tasks(day, station_rows):
                cur = con.execute(
                    'INSERT OR IGNORE INTO tasks (source, station, day, host, rel, urls) VALUES (?,?,?,?,?,?)',
                    (source, station, day, urlsplit(urls[0]).netloc, rel, '|'.join(urls)),
                )
                added += cur.rowcount
    # Look at the disk outside any transaction (a running download keeps writing), then apply in one short one.
    # A file on disk always wins, also over a row marked missing or failed; missing.txt only fills pending rows.
    rows = con.execute("SELECT id, rel, status FROM tasks WHERE status IN ('pending', 'missing', 'failed')").fetchall()
    found_rows, missing_rows = [], []
    for t in rows:
        found = next((r / a for r in roots for a in aliases(t['rel']) if (r / a).is_file()), None)
        if found is not None:
            found_rows.append((_stored(found, roots[0]), found.stat().st_size, time.time(), t['id']))
        elif t['status'] == 'pending' and any(a in missing for a in aliases(t['rel'])):
            missing_rows.append((time.time(), t['id']))
    with con:
        con.executemany(
            "UPDATE tasks SET status='done', origin='reused', path=?, bytes=?, finished=?, error=NULL "
            "WHERE id=? AND status IN ('pending', 'missing', 'failed')",
            found_rows,
        )
        con.executemany(
            "UPDATE tasks SET status='missing', origin='missing.txt', finished=? WHERE id=? AND status='pending'",
            missing_rows,
        )
        reused, known_missing = len(found_rows), len(missing_rows)
        con.execute("INSERT OR REPLACE INTO meta VALUES ('planned', ?)", (dt.datetime.now(dt.UTC).isoformat(),))
    total = con.execute('SELECT COUNT(*) FROM tasks').fetchone()[0]
    con.close()
    return {
        'nights': len(set(nights)),
        'days': len(days),
        'added': added,
        'reused': reused,
        'missing_listed': known_missing,
        'tasks_total': total,
    }


def reset(root, statuses=('failed',)):
    con = connect(root)
    with con:
        n = con.execute(
            f"UPDATE tasks SET status='pending', attempts=0, next_try=0, error=NULL "
            f"WHERE status IN ({','.join('?' * len(statuses))})",
            statuses,
        ).rowcount
    con.close()
    return n


class Missing(Exception):
    """The host answered that the file does not exist (HTTP 404/410, RAMSAC 403, FTP 550)."""


class Transient(Exception):
    def __init__(self, message, network_down=False):
        super().__init__(message)
        self.network_down = network_down


def curl_fetch(url, part, timeout=1800):
    """Download url into part, resuming a non-empty part with a range request. Raise Missing or Transient."""
    resume = part.exists() and part.stat().st_size > 0
    cmd = [
        'curl',
        '-sS',
        '-f',
        '-L',
        '--connect-timeout',
        '60',
        '-m',
        str(timeout),
        '--speed-limit',
        '500',
        '--speed-time',
        '180',
        '-A',
        USER_AGENT,
        '-w',
        '%{http_code}',
        '-o',
        str(part),
        *(['-C', '-'] * resume),
        url,
    ]
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True) as proc:
        CHILDREN.add(proc)
        try:
            out, err = proc.communicate()
        finally:
            CHILDREN.discard(proc)
    r = subprocess.CompletedProcess(cmd, proc.returncode, out, err)
    code, err = r.stdout.strip()[-3:], r.stderr.strip()
    if r.returncode == 0:
        return
    host = urlsplit(url).netloc
    if (
        (r.returncode == 22 and code in ('404', '410'))
        or r.returncode == 78
        or (r.returncode == 9 and '550' in err)
        or (r.returncode == 22 and code == '403' and host in MISSING_403_HOSTS)
    ):
        part.unlink(missing_ok=True)
        raise Missing(f'{code or r.returncode} {url}')
    if resume and (r.returncode == 33 or code == '416'):  # the host does not do ranges: start again from zero
        part.unlink(missing_ok=True)
        return curl_fetch(url, part, timeout)
    raise Transient(f'curl exit {r.returncode} http {code}: {err[:300]}', r.returncode in NETWORK_DOWN)


class Archive:
    def __init__(
        self, root, host_limits=None, min_interval=1.0, fetch=curl_fetch, log=print, backoff=30.0, nights=None
    ):
        self.root = Path(root)
        self.limits = HOST_LIMITS | (host_limits or {})
        self.min_interval, self.fetch, self.log, self.backoff = min_interval, fetch, log, backoff
        self.con = connect(root)
        bundle = self.root / 'ca-bundle.pem'  # system CAs plus intermediates a host fails to send (README)
        if bundle.is_file():
            os.environ['CURL_CA_BUNDLE'] = str(bundle)
        self.lock = threading.Lock()
        self.host_next = {}  # host -> earliest time of the next request start
        self.host_fails = {}  # host -> consecutive transient failures (cool-down)
        self.stop = threading.Event()
        # optional restriction to the UT days N, N+1 of some nights (a pilot inside a larger plan)
        days = sorted({int(n) + k for n in nights for k in (0, 1)}) if nights else None
        self.only = f" AND day IN ({','.join(map(str, days))})" if days else ''

    # --- state store ---------------------------------------------------------------------------------------------
    def _sql(self, query, args=()):
        with self.lock, self.con:
            return self.con.execute(query, args).fetchall()

    def recover(self):
        """Tasks left 'running' by a killed process go back to the queue; their .part files are kept."""
        with self.lock, self.con:
            return self.con.execute("UPDATE tasks SET status='pending' WHERE status='running'").rowcount

    def claim(self, host):
        """Next due task of host (earliest day first), marked running; else (None, seconds to wait or None)."""
        now = time.time()
        with self.lock, self.con:
            row = self.con.execute(
                "SELECT * FROM tasks WHERE host=? AND status='pending' AND next_try<=?"
                + self.only
                + ' ORDER BY day, id LIMIT 1',
                (host, now),
            ).fetchone()
            if row is not None:
                self.con.execute("UPDATE tasks SET status='running', started=? WHERE id=?", (now, row['id']))
                return row, None
            nxt = self.con.execute(
                "SELECT MIN(next_try) FROM tasks WHERE host=? AND status='pending'" + self.only, (host,)
            ).fetchone()[0]
            return None, (None if nxt is None else max(1.0, nxt - now))

    def _error(self, task, message):
        self._sql('INSERT INTO errors VALUES (?,?,?,?)', (time.time(), task['id'], task['host'], message[:500]))

    # --- one task ------------------------------------------------------------------------------------------------
    def _wait_turn(self, host):
        with self.lock:
            now = time.time()
            start = max(now, self.host_next.get(host, 0.0))
            self.host_next[host] = start + self.min_interval
        if start > now:
            self.stop.wait(start - now)

    def do_task(self, task):
        dest = self.root / task['rel']
        if dest.is_file():  # put there by another process or an earlier run: never overwrite
            self._sql(
                "UPDATE tasks SET status='done', origin='reused', path=?, bytes=?, finished=? WHERE id=?",
                (task['rel'], dest.stat().st_size, time.time(), task['id']),
            )
            return 'done'
        dest.parent.mkdir(parents=True, exist_ok=True)
        part = dest.with_name(dest.name + '.part')
        t0 = time.time()
        for url in task['urls'].split('|'):
            if part.exists() and task['part_url'] != url:
                part.unlink()  # a partial file from another URL of the same task cannot be resumed with this one
            self._sql('UPDATE tasks SET part_url=? WHERE id=?', (url, task['id']))
            self._wait_turn(task['host'])
            try:
                self.fetch(url, part)
            except Missing:
                continue
            except Transient as e:
                if self.stop.is_set():  # killed by a stopping run: back to the queue, no attempt used
                    self._sql("UPDATE tasks SET status='pending' WHERE id=?", (task['id'],))
                    return 'stopped'
                return self._transient(task, str(e), e.network_down)
            with open(part, 'rb') as f:
                head = f.read(4)
            if not head.startswith(MAGIC):
                part.unlink()
                return self._transient(task, f'unexpected content {head!r} from {url}')
            size = part.stat().st_size
            os.replace(part, dest)
            self._sql(
                "UPDATE tasks SET status='done', origin='download', path=?, url=?, bytes=?, finished=?, "
                'seconds=?, error=NULL, part_url=NULL WHERE id=?',
                (task['rel'], url, size, time.time(), round(time.time() - t0, 2), task['id']),
            )
            self.host_fails[task['host']] = 0
            return 'done'
        self._sql(
            "UPDATE tasks SET status='missing', origin='host', finished=?, part_url=NULL WHERE id=?",
            (time.time(), task['id']),
        )
        self.host_fails[task['host']] = 0
        return 'missing'

    def _transient(self, task, message, network_down=False):
        host = task['host']
        fails = self.host_fails[host] = self.host_fails.get(host, 0) + 1
        attempts = task['attempts'] + (0 if network_down else 1)  # an offline laptop does not use up attempts
        status = 'failed' if attempts >= MAX_ATTEMPTS else 'pending'
        self._sql(
            'UPDATE tasks SET status=?, attempts=?, next_try=?, error=? WHERE id=?',
            (status, attempts, time.time() + min(self.backoff * 2**attempts, 3600), message[:500], task['id']),
        )
        self._error(task, message)
        self.log(f"  {task['station']} {task['day']}: {status} after attempt {attempts}: {message[:160]}")
        with self.lock:  # host cool-down: 30 s, 60 s, ... up to 30 min while the errors go on
            self.host_next[host] = max(
                self.host_next.get(host, 0), time.time() + min(self.backoff * 2 ** (fails - 1), 1800)
            )
        return status

    # --- scheduler -----------------------------------------------------------------------------------------------
    def _worker(self, host):
        while not self.stop.is_set():
            task, wait = self.claim(host)
            if task is None:
                if wait is None:
                    return
                self.stop.wait(min(wait, 60))
                continue
            try:
                status = self.do_task(task)
            except Exception as e:  # noqa: BLE001 - one broken task must not stop the host
                status = self._transient(task, f'{type(e).__name__}: {e}')
            if status == 'done':
                self.log(f"{task['source']:6s} {task['station']:10s} {ymd(task['day'])['date']} done")

    def heartbeat(self):
        while not self.stop.wait(5):
            self._sql("INSERT OR REPLACE INTO meta VALUES ('heartbeat', ?)", (str(time.time()),))

    def run(self):
        """Download every pending task; return when the queue is empty or stop is set."""
        lock = open(self.root / 'archive.lock', 'w')
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise SystemExit(f'another run holds {self.root / "archive.lock"}') from None
        self.log(f'recovered {self.recover()} interrupted tasks')
        self._sql("INSERT OR REPLACE INTO meta VALUES ('run_pid', ?)", (str(os.getpid()),))
        self._sql("INSERT OR REPLACE INTO meta VALUES ('run_started', ?)", (str(time.time()),))
        self._sql("INSERT OR REPLACE INTO meta VALUES ('limits', ?)", (json.dumps(self.limits),))
        hosts = [r[0] for r in self._sql("SELECT DISTINCT host FROM tasks WHERE status='pending'" + self.only)]
        threads = [threading.Thread(target=self.heartbeat, daemon=True)]
        threads += [
            threading.Thread(target=self._worker, args=(h,), daemon=True, name=f'{h}#{k}')
            for h in hosts
            for k in range(self.limits.get(h, 1))
        ]
        for t in threads:
            t.start()
        try:
            while any(t.is_alive() for t in threads[1:]):
                time.sleep(1)
        finally:
            self.stop.set()
            for proc in list(CHILDREN):
                proc.kill()
            self._sql("INSERT OR REPLACE INTO meta VALUES ('heartbeat', '0')")
            lock.close()
        return dict(self._sql('SELECT status, COUNT(*) FROM tasks GROUP BY status'))
