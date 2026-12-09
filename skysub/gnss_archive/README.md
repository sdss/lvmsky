# GNSS raw-data archive (`python -m skysub gnss-archive`)

Downloads the raw GNSS data of every station for every LVM corpus night, once: daily RINEX observations, merged
broadcast navigation and WHU satellite biases (OSB) for UT days N and N+1 of each night N. Files are kept exactly as
the hosts serve them (30-s IGS/SONEL, 15-s IBGE and RAMSAC). Nothing is decompressed, resampled or rewritten. The
download resumes after any stop, runs several hosts in parallel, and shows its progress on a local web page.
Modelling the data is not part of this step.

## Commands

Run from `lvmsky/` with `.venv/bin/python`. `python -m skysub.gnss_archive` is the same command.

```bash
# 1. Plan: one task per (station, UT day). Files already on disk (root, or a --reuse cache) count as done;
#    names in missing.txt count as missing on the host. Re-running plan with more nights only adds tasks.
python -m skysub gnss-archive plan --root skysub/external_cache/gnss_rays \
    --nights-csv skysub/experiments_external_data_v1/base/all_rows_table.csv --reuse skysub/external_cache/gnss

# 2. Download. Monitor on http://127.0.0.1:8787 (--open opens it; --no-monitor disables it).
python -m skysub gnss-archive run --root skysub/external_cache/gnss_rays --open
python -m skysub gnss-archive run --root ... --nights 60603 60604     # only these nights (a pilot)
python -m skysub gnss-archive run --root ... --limit ramsac.ign.gob.ar=1 igs.bkg.bund.de=1

# 3. Watch and repair
python -m skysub gnss-archive status --root ...      # summary in the terminal
python -m skysub gnss-archive serve  --root ...      # monitor only (another machine's run, or after run ended)
python -m skysub gnss-archive retry-failed --root ...
```

`--root` may also come from `LVMSKY_GNSS_ARCHIVE`, and any long option from a JSON file:
`--config archive.json` with `{"root": "/data/gnss_rays", "port": 8787, "limit": ["ramsac.ign.gob.ar=2"]}`.
The nights CSV needs a `night_mjd` column (`--column` for another name). A plain list of MJDs, one per line, also
works.

## How it behaves

- **State.** `ROOT/archive.sqlite` (SQLite in WAL mode) holds one row per file. The row has the source, station, UT
  day, host, relative path, candidate URLs and status. It also records the URL that served the file, bytes,
  attempts, last error and timestamps. The `errors` table keeps every transient error. Status moves
  `pending → running → done | missing | failed`. Every change is committed at once.
- **Files.** Data go to `ROOT/obs/<yyyy>/<doy>/`, `ROOT/nav/` and `ROOT/bias/`, with the names of
  `experiments_gnss_rays_v1` (`stations.csv` column `dest`). A file is written as `<name>.part` and renamed when it
  is complete and starts with a gzip, compress or zip header. An existing file is never fetched again or
  overwritten. A reused file in another cache is recorded by its path and not copied.
- **Missing vs. failed.** HTTP 404/410, FTP 550, and RAMSAC's 403 for a station-day it does not have mean
  `missing`: the file is never asked for again. The fallback URLs of a station are tried first (IGS `_R_` then
  `_S_`; RAMSAC `/15/` then `/5/`). Any other error is transient. The task waits 30 s · 2^attempt (at most 1 h)
  and becomes `failed` after 8 attempts. Its host pauses 30 s, 60 s, … (at most 30 min) while the errors go on.
  "Cannot resolve / connect" errors do not use up attempts, so a sleeping or offline laptop only pauses the work.
- **Resume.** Killing `run` (Ctrl-C, `kill`, closing the laptop) leaves `running` rows and `.part` files. The next
  `run` puts those rows back in the queue and resumes each `.part` with `curl -C -` (HTTP Range, FTP REST). It starts
  from zero only if the host refuses ranges. Only one `run` per root can hold `ROOT/archive.lock`.
- **Parallelism and politeness.** One thread per stream and host. Defaults: 2 streams for `igs.bkg.bund.de` and
  `ramsac.ign.gob.ar`, 1 for SONEL, IBGE and WHU. Each host gets at least `--min-interval` (1 s) between request
  starts. Each host takes its earliest UT day first, so nights complete in date order. All transfers go through
  curl, because Python's FTP passive mode is refused by WHU and RAMSAC's certificate chain only verifies with the
  system store.
- **Monitor.** It shows:
  - overall and per-source progress bars, with files on disk, missing, failed, volume, and the expected volume
    left (the mean file size times the hit rate of each source);
  - per-host streams, rate and ETA (from the last 30 min of the current run), and the files being downloaded now
    with their bytes so far;
  - a calendar of UT days, for all files or for one station: white not started, yellow downloading now,
    half-green part on disk with the rest waiting, green all files, light green partial (some missing on the
    host), grey nothing on the host, red failed;
  - a sortable station table and the recent errors.

  The page polls `/api/state` every 3 s. It reads the database read-only and binds to 127.0.0.1 unless `--bind`
  says otherwise.

## Running on a server

Nothing is Mac-specific. The package needs only Python >= 3.11, curl and SQLite (stdlib), so on a server no venv
is needed: `python3 -m skysub.gnss_archive` is the same command as `python -m skysub gnss-archive`. Run it from the
repository root `lvmsky/`.

```bash
cd lvmsky && git fetch && git switch oi-dedicated-mlp      # the branch that has skysub/gnss_archive
export LVMSKY_GNSS_ARCHIVE=/data/lvm/gnss_rays             # any directory with ~70 GB free
python3 -m skysub.gnss_archive plan --nights-csv skysub/gnss_archive/corpus_nights.csv
tmux new -s gnss 'python3 -m skysub.gnss_archive run'      # detach: Ctrl-b d; back: tmux attach -t gnss
# or: nohup python3 -m skysub.gnss_archive run > $LVMSKY_GNSS_ARCHIVE/run.log 2>&1 &
```

With `run --publish DIR` the monitor is also written as static files (`DIR/index.html`, `DIR/api/state`, every
15 s), so any web server that serves `DIR` shows it without a tunnel. On lumen the archive lives in the web-served
SAS user area:

```bash
R=/data/sas/sdsswork/users/u6058164/lvm_gnss_archive
tmux new -s gnss "python3 -m skysub.gnss_archive run --root $R --publish $R/monitor 2>&1 | tee -a $R/run.log"
# page: http://lumen.abudhabi.nyu.edu/sas/sdsswork/users/u6058164/lvm_gnss_archive/monitor/
```

Or forward the live monitor port and open http://127.0.0.1:8787:

```bash
ssh -N -L 8787:127.0.0.1:8787 user@server
```

After `run` has ended, `serve` shows the final state. `status` works over plain ssh. To continue on another machine,
copy or move the whole root including `archive.sqlite` (`rsync -a`). Paths of files inside the root are stored
relative to it, so they stay valid. Rows reused from another cache keep that cache's absolute path.

**Certificates.** RAMSAC sends only its own certificate, without the Let's Encrypt intermediate `YR1`. macOS curl
completes the chain itself; OpenSSL on Linux does not (`curl: (60) unable to get local issuer certificate`). If
`ROOT/ca-bundle.pem` exists, `run` hands it to curl (`CURL_CA_BUNDLE`), with full verification kept. Build it from
the system store plus the two intermediates named in the certificates (`YR1`, and `Root YR` cross-signed by ISRG
Root X1), and check the chain first:

```bash
curl -s http://yr1.i.lencr.org/ | openssl x509 -inform DER > yr1.pem
curl -s http://yr.i.lencr.org/  | openssl x509 -inform DER > yr.pem
openssl verify -CAfile /etc/ssl/certs/ca-certificates.crt -untrusted yr.pem yr1.pem     # must print OK
cat /etc/ssl/certs/ca-certificates.crt yr1.pem yr.pem > $LVMSKY_GNSS_ARCHIVE/ca-bundle.pem
```

## Module roles

| File | Role |
|---|---|
| `cli.py` | argparse front end: `plan`, `run`, `status`, `serve`, `retry-failed`; nights from ranges or a CSV |
| `archive.py` | task planning, SQLite state store, curl transfer with resume and error classes, per-host scheduler |
| `monitor.py` | `snapshot()` of the state (counts, rates, ETA, calendar codes) and the stdlib HTTP server |
| `monitor.html` | the single-page monitor (no external resources) |
| `corpus_nights.csv` | the 869 corpus nights (`night_mjd` of `experiments_external_data_v1/base/all_rows_table.csv`, 18,640 exposures, 2026-12-08), so a server needs no corpus table |
| `stations.csv` | the 60 stations (31 RAMSAC up to 781 km) plus `BRDC` (nav) and `WHU-OSB` (bias): source, position, URL patterns, local path |
| `tests/test_archive.py` | fake local HTTP host: planning and reuse, done / missing / fallback / retry, failed and retry-failed, resume after `kill`, calendar codes |

The station list is the anonymously reachable set of `experiments_gnss_rays_v1` (lat −45…−15, lon −80…−55, without
AGGO, AREG and MTV2). Sources, licences and acknowledgements are listed in
`skysub/external_cache/gnss_rays/MANIFEST.md`. Madrigal line-of-sight TEC and EarthScope are deliberately left out.
Madrigal is about 13 GB per UT day, and the EarthScope stations are more than 1000 km away. A station is added by
adding a row to `stations.csv` and running `plan` again.

Tests: `MPLBACKEND=Agg python -m pytest -q skysub/gnss_archive/tests` (needs curl).
