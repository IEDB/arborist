"""The ledger: one SQLite file recording runs, jobs, artifacts, metrics and publishes.

It is the single source for `arborist status`, reports and the dashboard.
It can be rebuilt from disk (`arborist ledger rebuild`): artifacts from the
store, runs from runs/<id>/manifest.json, jobs from runs/<id>/jobs.jsonl and
metrics from the metrics artifacts those jobs produced.
"""

import json
import sqlite3
from datetime import datetime, timezone
from pathlib import Path

SCHEMA = """
CREATE TABLE IF NOT EXISTS runs (
  id TEXT PRIMARY KEY, env TEXT, kind TEXT, targets TEXT, status TEXT,
  started TEXT, ended TEXT, pid INTEGER, manifest TEXT);
CREATE TABLE IF NOT EXISTS run_tags (
  run_id TEXT, tag TEXT, PRIMARY KEY (run_id, tag));
CREATE TABLE IF NOT EXISTS artifacts (
  key TEXT PRIMARY KEY, stage TEXT, item TEXT, files TEXT, code TEXT,
  params TEXT, inputs TEXT, run_id TEXT, created TEXT);
CREATE INDEX IF NOT EXISTS artifacts_stage_item ON artifacts (stage, item, created);
CREATE TABLE IF NOT EXISTS jobs (
  run_id TEXT, stage TEXT, item TEXT, key TEXT, status TEXT, reason TEXT,
  started TEXT, ended TEXT, seconds REAL, peak_rss_kb INTEGER, mem_gb REAL,
  log TEXT, error TEXT, PRIMARY KEY (run_id, stage, item));
CREATE TABLE IF NOT EXISTS metrics (
  run_id TEXT, schema INTEGER, species TEXT, metric TEXT, value REAL,
  PRIMARY KEY (run_id, species, metric));
CREATE TABLE IF NOT EXISTS published (
  env TEXT, slot TEXT, run_id TEXT, at TEXT, PRIMARY KEY (env, slot));
CREATE TABLE IF NOT EXISTS events (
  at TEXT, run_id TEXT, kind TEXT, detail TEXT);
CREATE TABLE IF NOT EXISTS fingerprints (
  path TEXT PRIMARY KEY, size INTEGER, mtime_ns INTEGER, sha256 TEXT);
CREATE TABLE IF NOT EXISTS gates (
  run_id TEXT PRIMARY KEY, baseline TEXT, level TEXT, findings TEXT, at TEXT);
CREATE TABLE IF NOT EXISTS watch (
  name TEXT PRIMARY KEY, state TEXT, at TEXT);
"""

NO_ITEM = ''


def now():
  return datetime.now(timezone.utc).astimezone().isoformat(timespec='seconds')


class Ledger:
  def __init__(self, home):
    self.path = Path(home) / 'state.db'
    self.db = sqlite3.connect(self.path, isolation_level=None, timeout=30)
    self.db.row_factory = sqlite3.Row
    self.db.execute('PRAGMA journal_mode=WAL')
    self.db.executescript(SCHEMA)

  def close(self):
    self.db.close()

  def q(self, sql, *args):
    return self.db.execute(sql, args).fetchall()

  def one(self, sql, *args):
    return self.db.execute(sql, args).fetchone()

  # runs ---------------------------------------------------------------
  def add_run(self, run_id, env, kind, targets, manifest, pid, tags):
    self.db.execute(
      'INSERT OR REPLACE INTO runs VALUES (?,?,?,?,?,?,?,?,?)',
      (run_id, env, kind, json.dumps(targets), 'running', now(), None, pid, json.dumps(manifest)))
    for tag in tags:
      self.db.execute('INSERT OR IGNORE INTO run_tags VALUES (?,?)', (run_id, tag))

  def set_run(self, run_id, status, pid=None, ended=True):
    self.db.execute('UPDATE runs SET status=?, ended=?, pid=COALESCE(?, pid) WHERE id=?',
                    (status, now() if ended else None, pid, run_id))

  def run(self, run_id):
    return self.one('SELECT * FROM runs WHERE id=?', run_id)

  def latest_run(self, statuses=None):
    if statuses:
      marks = ','.join('?' * len(statuses))
      return self.one(f'SELECT * FROM runs WHERE status IN ({marks}) ORDER BY started DESC, rowid DESC LIMIT 1',
                      *statuses)
    return self.one('SELECT * FROM runs ORDER BY started DESC, rowid DESC LIMIT 1')

  def tags(self, run_id):
    return [r['tag'] for r in self.q('SELECT tag FROM run_tags WHERE run_id=? ORDER BY tag', run_id)]

  # artifacts ----------------------------------------------------------
  def add_artifact(self, key, stage, item, files, code, params, inputs, run_id):
    self.db.execute(
      'INSERT OR REPLACE INTO artifacts VALUES (?,?,?,?,?,?,?,?,?)',
      (key, stage, item or NO_ITEM, json.dumps(files), code, json.dumps(params, sort_keys=True),
       json.dumps(inputs, sort_keys=True), run_id, now()))

  def artifact(self, key):
    return self.one('SELECT * FROM artifacts WHERE key=?', key)

  def previous_artifact(self, stage, item):
    return self.one('SELECT * FROM artifacts WHERE stage=? AND item=? ORDER BY created DESC LIMIT 1',
                    stage, item or NO_ITEM)

  # jobs ---------------------------------------------------------------
  def set_job(self, run_id, stage, item, **fields):
    row = self.one('SELECT 1 FROM jobs WHERE run_id=? AND stage=? AND item=?', run_id, stage, item or NO_ITEM)
    if row is None:
      self.db.execute('INSERT INTO jobs (run_id, stage, item) VALUES (?,?,?)', (run_id, stage, item or NO_ITEM))
    if fields:
      sets = ', '.join(f'{k}=?' for k in fields)
      self.db.execute(f'UPDATE jobs SET {sets} WHERE run_id=? AND stage=? AND item=?',
                      (*fields.values(), run_id, stage, item or NO_ITEM))

  def jobs(self, run_id):
    return self.q('SELECT * FROM jobs WHERE run_id=? ORDER BY started, stage, item', run_id)

  # metrics ------------------------------------------------------------
  def load_metrics(self, run_id, schema, rows):
    self.db.execute('BEGIN')
    try:
      for species, metric, value in rows:
        self.db.execute('INSERT OR REPLACE INTO metrics VALUES (?,?,?,?,?)',
                        (run_id, schema, species, metric, value))
      self.db.execute('COMMIT')
    except Exception:
      self.db.execute('ROLLBACK')
      raise

  def metrics(self, run_id, species=None):
    if species is None:
      return self.q('SELECT * FROM metrics WHERE run_id=? ORDER BY species, metric', run_id)
    return self.q('SELECT * FROM metrics WHERE run_id=? AND species=? ORDER BY metric', run_id, species)

  def metric_map(self, run_id):
    """({(species, metric): value}, schema) for one run; ({}, None) when it has none."""
    rows = self.metrics(run_id)
    schemas = {r['schema'] for r in rows}
    return {(r['species'], r['metric']): r['value'] for r in rows}, (max(schemas) if schemas else None)

  def baseline(self, run_id):
    """The run a new run is compared with: what is published for its env, else the
    last finished regular run (weekly or refresh, not tagged golden) before it."""
    run = self.run(run_id)
    latest = self.published(run['env']).get('latest')
    if latest and latest != run_id:
      return latest
    row = self.one(
      "SELECT r.id FROM runs r WHERE r.env=? AND r.status='done' AND r.id<>? AND r.started<=? "
      "AND r.kind IN ('weekly','refresh') "
      "AND NOT EXISTS (SELECT 1 FROM run_tags t WHERE t.run_id=r.id AND t.tag='golden') "
      "AND EXISTS (SELECT 1 FROM metrics m WHERE m.run_id=r.id) "
      "ORDER BY r.started DESC, r.rowid DESC LIMIT 1", run['env'], run_id, run['started'])
    return row['id'] if row else None

  def set_gate(self, run_id, baseline, level, findings):
    self.db.execute('INSERT OR REPLACE INTO gates VALUES (?,?,?,?,?)',
                    (run_id, baseline, level, json.dumps(findings), now()))

  def gate(self, run_id):
    row = self.one('SELECT * FROM gates WHERE run_id=?', run_id)
    if row is None:
      return None
    return {'baseline': row['baseline'], 'level': row['level'], 'findings': json.loads(row['findings'])}

  # publishing ---------------------------------------------------------
  def set_published(self, env, slot, run_id):
    self.db.execute('INSERT OR REPLACE INTO published VALUES (?,?,?,?)', (env, slot, run_id, now()))

  def published(self, env=None):
    if env is None:
      return self.q('SELECT * FROM published ORDER BY env, slot')
    return {r['slot']: r['run_id'] for r in self.q('SELECT * FROM published WHERE env=?', env)}

  def event(self, run_id, kind, detail):
    self.db.execute('INSERT INTO events VALUES (?,?,?,?)', (now(), run_id, kind, detail))

  # watches (the UniProt release watch keeps its state here) ----------
  def watch_state(self, name):
    row = self.one('SELECT state FROM watch WHERE name=?', name)
    return json.loads(row['state']) if row else {}

  def set_watch_state(self, name, state):
    self.db.execute('INSERT OR REPLACE INTO watch VALUES (?,?,?)', (name, json.dumps(state, sort_keys=True), now()))

  # file fingerprints (content hash of external input files, cached by size+mtime)
  def fingerprint(self, path, compute):
    path = Path(path).resolve()
    st = path.stat()
    row = self.one('SELECT * FROM fingerprints WHERE path=?', str(path))
    if row and row['size'] == st.st_size and row['mtime_ns'] == st.st_mtime_ns:
      return row['sha256']
    digest = compute(path)
    self.db.execute('INSERT OR REPLACE INTO fingerprints VALUES (?,?,?,?)',
                    (str(path), st.st_size, st.st_mtime_ns, digest))
    return digest


def rebuild(ledger, store, runs_dir):
  """Recreate runs, jobs, artifacts, metrics, gate verdicts and publish pointers from disk.

  The store is the truth for artifacts (a directory there is complete by
  construction); runs/<id>/manifest.json, result.json, jobs.jsonl and gate.json
  are the truth for run history; the published/<env>/latest and previous symlinks
  are the truth for what is live. Events are not rebuilt (they live only here).
  """
  from .store import file_manifest
  from .metrics import load_metrics_file

  db = ledger.db
  for table in ('runs', 'run_tags', 'jobs', 'artifacts', 'metrics', 'gates', 'published'):
    db.execute(f'DELETE FROM {table}')

  built = {}       # key -> the jobs.jsonl record that built it
  job_rows = []    # (run_id, record)
  run_count = 0
  for run_dir in sorted(p for p in Path(runs_dir).iterdir() if (p / 'manifest.json').is_file()):
    run_count += 1
    manifest = json.loads((run_dir / 'manifest.json').read_text())
    result_path = run_dir / 'result.json'
    result = json.loads(result_path.read_text()) if result_path.is_file() else {}
    db.execute('INSERT OR REPLACE INTO runs VALUES (?,?,?,?,?,?,?,?,?)', (
      manifest['id'], manifest['env'], manifest['kind'], json.dumps(manifest['stages']),
      result.get('status', 'interrupted'), manifest['started'], result.get('ended'), None,
      json.dumps(manifest)))
    for tag in manifest.get('tags', []):
      db.execute('INSERT OR IGNORE INTO run_tags VALUES (?,?)', (manifest['id'], tag))
    gate_path = run_dir / 'gate.json'
    if gate_path.is_file():
      gate = json.loads(gate_path.read_text())
      ledger.set_gate(manifest['id'], gate['baseline'], gate['level'], gate['findings'])
    jobs_path = run_dir / 'jobs.jsonl'
    if jobs_path.is_file():
      for line in jobs_path.read_text().splitlines():
        record = json.loads(line)
        job_rows.append((manifest['id'], record))
        if record['status'] == 'built':
          built[record['key']] = (manifest['id'], record)

  for run_id, rec in job_rows:
    ledger.set_job(run_id, rec['stage'], rec['item'], key=rec['key'], status=rec['status'],
                   reason=rec.get('reason'), started=rec.get('started'), ended=rec.get('ended'),
                   seconds=rec.get('seconds'), peak_rss_kb=rec.get('peak_rss_kb'),
                   log=rec.get('log'), error=rec.get('error'))

  artifacts = 0
  for stage, item, key, path in store.scan():
    run_id, rec = built.get(key, (None, {}))
    db.execute('INSERT OR REPLACE INTO artifacts VALUES (?,?,?,?,?,?,?,?,?)', (
      key, stage, item or NO_ITEM, json.dumps(file_manifest(path)), rec.get('code'),
      json.dumps(rec['params'], sort_keys=True) if 'params' in rec else None,
      json.dumps(rec['inputs'], sort_keys=True) if 'inputs' in rec else None,
      run_id, rec.get('ended') or now()))
    artifacts += 1

  metrics = 0
  for run_id, rec in job_rows:
    if rec['status'] in ('built', 'reused'):
      path = store.path(rec['stage'], rec['item'], rec['key']) / 'metrics.tsv'
      if path.is_file():
        metrics += load_metrics_file(ledger, run_id, path)

  pointers = 0
  published = Path(runs_dir).parent / 'published'
  for link in sorted(published.glob('*/*')) if published.is_dir() else ():
    if link.name in ('latest', 'previous') and link.is_symlink():
      ledger.set_published(link.parent.name, link.name, link.resolve().name)
      pointers += 1
  return {'runs': run_count, 'jobs': len(job_rows), 'artifacts': artifacts, 'metric rows': metrics,
          'gates': db.execute('SELECT COUNT(*) FROM gates').fetchone()[0], 'publish pointers': pointers}
