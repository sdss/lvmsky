"""``python -m skysub gnss-archive COMMAND``: plan, run, watch and repair the raw GNSS archive of the LVM corpus nights.

    python -m skysub gnss-archive plan  --root DATA --nights-csv experiments_external_data_v1/base/all_rows_table.csv \\
        --reuse external_cache/gnss
    python -m skysub gnss-archive run   --root DATA --open        # downloads; monitor on http://127.0.0.1:8787
    python -m skysub gnss-archive status --root DATA
    python -m skysub gnss-archive serve --root DATA               # monitor only (e.g. on a server, via ssh -L)
    python -m skysub gnss-archive retry-failed --root DATA

The data root may also come from ``LVMSKY_GNSS_ARCHIVE`` or from a JSON file given with ``--config`` whose keys are
the long option names (``{"root": "/data/gnss", "limit": ["ramsac.ign.gob.ar=2"], "port": 8787}``).
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import signal
import sys
import threading
import webbrowser
from pathlib import Path

from . import archive, monitor


def parse_nights(values):
    """'60941-60947 61000' -> [60941, ..., 60947, 61000]."""
    out = []
    for v in values:
        lo, _, hi = str(v).partition('-')
        out += range(int(lo), int(hi or lo) + 1)
    return out


def read_nights_csv(path, column='night_mjd'):
    """Distinct nights of a CSV column; a file of bare numbers (one per line) also works."""
    with open(path) as f:
        rows = list(csv.reader(f))
    if rows and column in rows[0]:
        k = rows[0].index(column)
        rows = [r[k] for r in rows[1:] if r and r[k].strip()]
    else:
        rows = [r[0] for r in rows if r and r[0].strip() and r[0].strip()[0].isdigit()]
    return sorted({int(float(x)) for x in rows})


def _limits(items):
    out = {}
    for item in items or ():
        host, _, n = item.partition('=')
        out[host] = int(n)
    return out


def _monitor(a):
    monitor.serve(a.root, a.bind, a.port, background=True)
    url = f'http://{a.bind}:{a.port}/'
    print(f'monitor: {url}', flush=True)
    if a.open:
        webbrowser.open(url)


def cmd_plan(a):
    nights = parse_nights(a.nights or [])
    if a.nights_csv:
        nights += read_nights_csv(a.nights_csv, a.column)
    if not nights:
        sys.exit('give --nights or --nights-csv')
    rows = archive.stations(a.stations_csv) if a.stations_csv else None
    print(json.dumps(archive.plan(a.root, sorted(set(nights)), a.reuse or (), rows), indent=1))


def cmd_run(a):
    signal.signal(signal.SIGTERM, lambda *_: (_ for _ in ()).throw(KeyboardInterrupt))  # kill -> clean stop
    if not a.no_monitor:
        _monitor(a)
    job = archive.Archive(
        a.root,
        _limits(a.limit),
        a.min_interval,
        log=lambda m: print(m, flush=True),
        nights=parse_nights(a.nights or []),
    )
    if a.publish:
        threading.Thread(target=monitor.publish_loop, args=(a.root, a.publish, job.stop), daemon=True).start()
        print(f'static monitor: {a.publish}/index.html (updated every 15 s)', flush=True)
    try:
        print(json.dumps(job.run()), flush=True)
    except KeyboardInterrupt:
        print('stopped; run again to continue', flush=True)
    finally:
        if a.publish:
            monitor.publish(a.root, a.publish)


def cmd_status(a):
    s = monitor.snapshot(a.root)
    if 'error' in s:
        sys.exit(s['error'])
    t, n = s['totals'], sum(s['totals'].values())
    print(f"{s['root']}  run {'alive (pid ' + str(s['run_pid']) + ')' if s['run_alive'] else 'not running'}")
    print(f"nights {s['nights']}, UT days {len(s['days'])}, files {n}: " + ', '.join(f'{k} {v}' for k, v in t.items()))
    print(f"{'source':8s} {'done':>6s} {'missing':>8s} {'failed':>7s} {'left':>6s} {'GB':>7s} {'GB left (est)':>14s}")
    for name, x in s['sources'].items():
        print(
            f"{name:8s} {x['done']:6d} {x['missing']:8d} {x['failed']:7d} {x['pending'] + x['running']:6d} "
            f"{x['bytes'] / 1e9:7.2f} {x['bytes_left_est'] / 1e9:14.2f}"
        )
    for h in s['hosts']:
        print(
            f"  {h['host']:28s} left {h['left']:6d}  {h['files_per_h']:6.1f} files/h  ETA "
            f"{h['eta_h'] if h['eta_h'] is not None else '-'} h"
        )
    days = s['day_status']
    print(
        'UT days: '
        + ', '.join(
            f'{monitor_name} {days.count(c)}'
            for c, monitor_name in (
                ('d', 'all files'),
                ('a', 'partial'),
                ('i', 'downloading'),
                ('s', 'partly on disk'),
                ('n', 'not started'),
                ('m', 'nothing'),
                ('f', 'failed'),
            )
        )
    )
    for e in s['errors'][:5]:
        print(f"  error {e['station']} {e['day']}: {e['message'][:120]}")


def cmd_serve(a):
    url = f'http://{a.bind}:{a.port}/'
    print(f'monitor: {url}  (Ctrl-C to stop)', flush=True)
    if a.open:
        webbrowser.open(url)
    monitor.serve(a.root, a.bind, a.port)


def cmd_retry(a):
    print(f'{archive.reset(a.root, tuple(a.status))} tasks back in the queue; start run again')


def build_parser():
    ap = argparse.ArgumentParser(
        prog='python -m skysub gnss-archive', description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = ap.add_subparsers(dest='command', required=True)
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument('--config', help='JSON file with defaults for the long options')
    common.add_argument(
        '--root',
        default=os.environ.get('LVMSKY_GNSS_ARCHIVE'),
        help='data root holding archive.sqlite and the files (env LVMSKY_GNSS_ARCHIVE)',
    )
    web = argparse.ArgumentParser(add_help=False)
    web.add_argument('--bind', default='127.0.0.1', help='monitor address (default 127.0.0.1: local only)')
    web.add_argument('--port', type=int, default=8787)
    web.add_argument('--open', action='store_true', help='open the monitor in the default browser')

    p = sub.add_parser('plan', parents=[common], help='add the tasks of nights (UT days N and N+1)')
    p.add_argument('--nights', nargs='*', help='MJD nights or ranges, e.g. 60941-60947 61000')
    p.add_argument('--nights-csv', help='CSV with a night column (e.g. the corpus all_rows_table.csv)')
    p.add_argument('--column', default='night_mjd')
    p.add_argument('--reuse', nargs='*', help='read-only caches whose files and missing.txt count as done / missing')
    p.add_argument('--stations-csv', help='station list (default: the bundled stations.csv)')
    p.set_defaults(func=cmd_plan)
    p = sub.add_parser('run', parents=[common, web], help='download every pending task; resumable')
    p.add_argument(
        '--limit', nargs='*', metavar='HOST=N', help=f'streams per host (defaults {archive.HOST_LIMITS}, others 1)'
    )
    p.add_argument('--min-interval', type=float, default=1.0, help='seconds between request starts per host')
    p.add_argument('--no-monitor', action='store_true', help='do not start the web monitor')
    p.add_argument('--nights', nargs='*', help='only the UT days of these planned nights (e.g. a pilot)')
    p.add_argument(
        '--publish', help='also write the monitor as static files to this directory (for a web server), every 15 s'
    )
    p.set_defaults(func=cmd_run)
    sub.add_parser('status', parents=[common], help='print progress').set_defaults(func=cmd_status)
    sub.add_parser('serve', parents=[common, web], help='web monitor only').set_defaults(func=cmd_serve)
    p = sub.add_parser('retry-failed', parents=[common], help='put failed tasks back in the queue')
    p.add_argument('--status', nargs='*', default=['failed'], help="statuses to reset (e.g. failed missing)")
    p.set_defaults(func=cmd_retry)
    return ap


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    ap = build_parser()
    config = next((argv[k + 1] for k, x in enumerate(argv[:-1]) if x == '--config'), None)
    if config:
        defaults = {k.replace('-', '_'): v for k, v in json.loads(Path(config).read_text()).items()}
        for action in ap._subparsers._group_actions[0].choices.values():
            action.set_defaults(**{k: v for k, v in defaults.items() if any(x.dest == k for x in action._actions)})
    a = ap.parse_args(argv)
    if not a.root:
        sys.exit('give --root DIR or set LVMSKY_GNSS_ARCHIVE')
    a.root = str(Path(a.root).expanduser().resolve())
    a.func(a)


if __name__ == '__main__':
    main()
