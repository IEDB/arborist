"""Publish (gate rules, atomic symlinks, publish-time files), rollback and gc on the toy pipeline."""

import os
import sqlite3


def _runs(ws):
  db = sqlite3.connect(ws.home / 'state.db')
  return [r[0] for r in db.execute('SELECT id FROM runs ORDER BY rowid')]


def test_publish_rollback_and_the_gate(ws):
  assert ws.cli('run', 'weekly')[0] == 0
  first = _runs(ws)[-1]
  code, out = ws.cli('publish', first, '--to', 'test')
  assert code == 0 and 'published' in out
  latest = ws.home / 'published' / 'test' / 'latest'
  assert latest.is_symlink() and latest.resolve().name == first
  assert (latest / 'new.tsv').read_text() == (latest / 'all.tsv').read_text()   # nothing was live before
  assert not os.access(latest / 'all.tsv', os.W_OK)                             # published files are read-only

  taxa = ws.root / 'taxa.tsv'
  taxa.write_text('\n'.join(taxa.read_text().splitlines()[:-1]) + '\n')     # a species disappears: RED
  assert ws.cli('run', 'weekly')[0] == 0
  second = _runs(ws)[-1]
  code, out = ws.cli('publish', second, '--to', 'test')
  assert code == 2 and 'gate is RED' in out and '--approve' in out
  assert latest.resolve().name == first                                          # nothing changed

  code, out = ws.cli('publish', second, '--to', 'test', '--approve')
  assert code == 0 and 'approved' in out
  assert latest.resolve().name == second
  assert (ws.home / 'published' / 'test' / 'previous').resolve().name == first
  assert (latest / 'new.tsv').read_text() == ''                                  # no line is new

  code, out = ws.cli('rollback', 'test')
  assert code == 0 and latest.resolve().name == first
  code, out = ws.cli('status')
  assert f'test/latest: {first}' in out and f'test/previous: {second}' in out
  db = sqlite3.connect(ws.home / 'state.db')
  kinds = [r[0] for r in db.execute('SELECT kind FROM events ORDER BY rowid')]
  assert kinds == ['publish', 'publish', 'rollback']


def test_publish_refuses_failed_runs_and_other_envs(ws):
  ws.fail('proteome', '10090')
  assert ws.cli('run', 'weekly')[0] == 1
  failed = _runs(ws)[-1]
  code, out = ws.cli('publish', failed, '--to', 'test')
  assert code == 2 and 'is failed' in out
  code, out = ws.cli('publish', failed, '--to', 'dev')
  assert code == 2 and 'this config is the test deployment' in out


def test_prod_is_refused_everywhere(ws):
  """Prod (arborist.lji.org) is out of reach of this branch: no prod config, publish or rollback."""
  assert ws.cli('run', 'weekly')[0] == 0
  run_id = _runs(ws)[-1]
  for args in (('publish', run_id, '--to', 'prod'), ('publish', run_id, '--to', 'prod', '--approve'),
               ('rollback', 'prod')):
    code, out = ws.cli(*args)
    assert code == 2 and "env 'prod' is disabled on this branch" in out, (args, out)
  assert not (ws.home / 'published' / 'prod').exists()

  config = ws.root / 'arborist.toml'
  config.write_text(config.read_text().replace('env = "test"', 'env = "prod"'))
  code, out = ws.cli('status')
  assert code == 2 and 'prod (arborist.lji.org) is out of scope' in out


def test_gc_keeps_what_kept_runs_and_publishes_use(ws):
  assert ws.cli('run', 'weekly')[0] == 0
  first = _runs(ws)[-1]
  assert ws.cli('publish', first, '--to', 'test')[0] == 0
  taxa = ws.root / 'taxa.tsv'
  taxa.write_text(taxa.read_text().replace('9606\thuman', '9606\tHomo sapiens'))
  assert ws.cli('run', 'weekly')[0] == 0
  taxa.write_text(taxa.read_text().replace('10090\tmouse', '10090\tMus musculus'))
  assert ws.cli('run', 'weekly')[0] == 0

  # The middle run's own outputs (source, organism and three proteomes, all rebuilt
  # from its changed input) are used by no kept run; everything else is.
  code, out = ws.cli('gc', '--keep', '1', '--dry-run')
  assert code == 0 and 'would remove 5 artifacts' in out
  code, out = ws.cli('gc', '--keep', '1')
  assert 'removed 5 artifacts' in out
  code, out = ws.cli('run', 'weekly', '--check')
  assert 'BUILD' not in out                                     # the latest run is intact
  assert (ws.home / 'published' / 'test' / 'latest' / 'all.tsv').exists()   # published is intact


def test_ledger_rebuild_restores_gates_and_what_is_published(ws):
  assert ws.cli('run', 'weekly')[0] == 0
  first = _runs(ws)[-1]
  assert ws.cli('publish', first, '--to', 'test')[0] == 0
  taxa = ws.root / 'taxa.tsv'
  taxa.write_text('\n'.join(taxa.read_text().splitlines()[:-1]) + '\n')      # RED
  assert ws.cli('run', 'weekly')[0] == 0
  second = _runs(ws)[-1]
  before = ws.cli('status')[1]
  for name in ('state.db', 'state.db-wal', 'state.db-shm'):
    (ws.home / name).unlink(missing_ok=True)
  code, out = ws.cli('ledger', 'rebuild')
  assert code == 0 and 'gates 2' in out and 'publish pointers 1' in out, out
  assert ws.cli('status')[1] == before                                       # published/test/latest is back
  code, out = ws.cli('publish', second, '--to', 'test')                       # the RED verdict survived
  assert code == 2 and 'gate is RED' in out
