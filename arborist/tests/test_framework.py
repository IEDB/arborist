"""Framework behaviour on the toy pipeline: plan, keys, resume, atomic commit, ledger, report."""

import json
import os
import re
import sqlite3
import time

import pytest

from arborist.stage import DeclarationError, Pipeline


def test_fresh_plan_names_every_job_and_why(ws):
  code, out = ws.cli('run', 'weekly', '--check')
  assert code == 0
  assert 'source' in out and 'BUILD      never built' in out
  assert 'organism' in out
  assert 'proteome' in out and 'pending    species list comes from organism' in out
  assert 'combine' in out and 'pending' in out
  assert 'source.snapshot = snap_20261129' in out     # 'auto' went through the resolver
  assert ws.executions() == []                          # --check runs nothing


def test_run_builds_once_then_everything_is_in_place(ws):
  code, out = ws.cli('run', 'weekly')
  assert code == 0, out
  executed = ws.executions()
  assert sorted(executed) == sorted([
    'source -', 'organism -', 'proteome 9606', 'proteome 10090', 'proteome 1773',
    'assign 9606', 'assign 10090', 'assign 1773', 'combine -'])
  ws.reset_executions()

  code, out = ws.cli('run', 'weekly', '--check')
  assert 'BUILD' not in out
  assert re.search(r'proteome +in place +3/3 species', out)
  code, out = ws.cli('run', 'weekly')
  assert code == 0
  assert ws.executions() == []                           # nothing rebuilt


def test_staleness_is_by_content_not_mtime(ws):
  assert ws.cli('run', 'weekly')[0] == 0
  ws.reset_executions()
  taxa = ws.root / 'taxa.tsv'
  later = time.time() + 3600
  os.utime(taxa, (later, later))                         # touched, same bytes
  code, out = ws.cli('run', 'weekly', '--check')
  assert 'BUILD' not in out

  taxa.write_text(taxa.read_text().replace('human', 'Homo sapiens'))
  code, out = ws.cli('run', 'weekly', '--check')
  assert re.search(r'source +BUILD +input file changed: source.taxa', out)
  assert re.search(r'organism +BUILD +input changed: source', out)


def test_parameter_change_is_named_in_the_plan(ws):
  assert ws.cli('run', 'weekly')[0] == 0
  code, out = ws.cli('--set', 'source.snapshot="snap_20261213"', 'run', 'weekly', '--check')
  assert 'parameter changed: source.snapshot' in out


def test_force_rebuilds_the_stage_and_what_depends_on_it(ws):
  assert ws.cli('run', 'weekly')[0] == 0
  ws.reset_executions()
  code, out = ws.cli('run', 'weekly', '--force', 'organism')
  assert code == 0, out
  executed = ws.executions()
  assert 'source -' not in executed
  assert 'organism -' in executed and 'combine -' in executed
  assert executed.count('proteome 9606') == 0            # proteome does not read organism
  assert 'assign 9606' in executed                       # assign does


def test_no_deps_refuses_and_names_what_is_missing(ws):
  code, out = ws.cli('run', 'proteome', '--no-deps')
  assert code == 2
  assert 'organism (never built)' in out and 'source (never built)' in out
  assert ws.executions() == []


def test_undeclared_input_fails_loudly(ws):
  code, out = ws.cli('run', 'sneaky')
  assert code == 1
  assert "read input 'organism', which it does not declare" in out
  assert 'declared inputs: source' in out


def test_failed_job_commits_nothing_and_resume_finishes_the_rest(ws):
  ws.fail('proteome', '10090')
  code, out = ws.cli('run', 'weekly')
  assert code == 1
  assert 'FAILED' in out and 'proteome [10090]' in out and 'UniProt said no for 10090' in out
  assert 'arborist resume' in out
  store = ws.home / 'store' / 'proteome'
  assert not (store / '10090').exists()                  # the partial output never reached the store
  assert (store / '9606').is_dir()
  assert list((ws.home / 'tmp').iterdir()) == []         # no leftovers

  ws.fail('proteome', '10090', on=False)
  ws.reset_executions()
  code, out = ws.cli('resume')
  assert code == 0, out
  executed = ws.executions()
  assert 'proteome 10090' in executed and 'combine -' in executed
  assert 'proteome 9606' not in executed and 'source -' not in executed
  runs = list((ws.home / 'runs').iterdir())
  assert len(runs) == 1                                  # resume continued the same run
  assert json.loads((runs[0] / 'result.json').read_text())['status'] == 'done'


def test_committed_artifacts_are_read_only(ws):
  assert ws.cli('run', 'weekly')[0] == 0
  (path,) = (ws.home / 'store' / 'source' / '_').iterdir()
  with pytest.raises(PermissionError):
    (path / 'taxa.tsv').write_text('tampered')


def test_ledger_rebuild_restores_plan_and_metrics(ws):
  assert ws.cli('run', 'weekly')[0] == 0
  for name in ('state.db', 'state.db-wal', 'state.db-shm'):
    (ws.home / name).unlink(missing_ok=True)
  code, out = ws.cli('ledger', 'rebuild')
  assert code == 0, out
  assert 'runs 1' in out and 'artifacts 9' in out
  code, out = ws.cli('run', 'weekly', '--check')
  assert 'BUILD' not in out
  db = sqlite3.connect(ws.home / 'state.db')
  total = db.execute("SELECT value FROM metrics WHERE species='TOTAL' AND metric='proteins'").fetchone()
  assert total == (3.0,)


def test_metrics_are_loaded_per_run_even_when_reused(ws):
  assert ws.cli('run', 'weekly')[0] == 0
  assert ws.cli('run', 'weekly')[0] == 0                  # second run reuses combine
  db = sqlite3.connect(ws.home / 'state.db')
  rows = db.execute("SELECT run_id, schema, value FROM metrics WHERE species='TOTAL' ORDER BY run_id").fetchall()
  assert [r[1:] for r in rows] == [(1, 3.0), (1, 3.0)]
  assert len({r[0] for r in rows}) == 2


def test_rerun_one_species(ws):
  assert ws.cli('run', 'weekly')[0] == 0
  ws.reset_executions()
  code, out = ws.cli('rerun', 'proteome', '--species', '1773')
  assert code == 0, out
  assert ws.executions() == ['proteome 1773']


def test_report_and_status(ws):
  assert ws.cli('run', 'weekly')[0] == 0
  code, out = ws.cli('report')
  assert code == 0
  assert '[TEST] Arborist' in out and 'GREEN' in out
  assert 'proteome' in out and 'built 3' in out
  (run,) = (ws.home / 'runs').iterdir()
  assert (run / 'report.html').is_file()

  code, out = ws.cli('status')
  assert out.startswith('DONE')
  assert 'combine' in out


def test_peak_memory_is_recorded(ws):
  assert ws.cli('run', 'weekly')[0] == 0
  db = sqlite3.connect(ws.home / 'state.db')
  peaks = [r[0] for r in db.execute("SELECT peak_rss_kb FROM jobs WHERE status='built'")]
  assert peaks and all(p and p > 1000 for p in peaks)


def test_declaration_errors_are_caught_at_load(tmp_path):
  p = Pipeline(root=tmp_path)

  @p.stage(inputs=['nowhere'], outputs=['a'])
  def a(ctx):
    pass
  with pytest.raises(DeclarationError, match="needs unknown stage 'nowhere'"):
    p.validate()

  q = Pipeline(root=tmp_path)

  @q.stage(inputs=['y'], outputs=['x'])
  def x(ctx):
    pass

  @q.stage(inputs=['x'], outputs=['y'])
  def y(ctx):
    pass
  with pytest.raises(DeclarationError, match='dependency cycle'):
    q.validate()
