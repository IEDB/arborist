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
  assert re.search(r'source +BUILD +never built', out)
  assert re.search(r'organism +pending +waits for source', out)
  assert re.search(r'proteome +pending +waits for (source|organism)', out)
  assert re.search(r'combine +pending', out)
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
  assert re.search(r'organism +pending +waits for source \(then decided by its output\)', out)


def test_parameter_change_is_named_in_the_plan(ws):
  assert ws.cli('run', 'weekly')[0] == 0
  code, out = ws.cli('--set', 'source.snapshot="snap_20261115"', 'run', 'weekly', '--check')
  assert 'parameter changed: source.snapshot' in out


def test_force_rebuilds_the_stage_and_identical_output_stops_there(ws):
  assert ws.cli('run', 'weekly')[0] == 0
  ws.reset_executions()
  code, out = ws.cli('run', 'weekly', '--force', 'organism')
  assert code == 0, out
  assert ws.executions() == ['organism -']                # rebuilt; same bytes, so nothing downstream reruns


def test_a_changed_input_rebuilds_only_while_outputs_change(ws):
  assert ws.cli('run', 'weekly')[0] == 0
  ws.reset_executions()
  taxa = ws.root / 'taxa.tsv'
  taxa.write_text(taxa.read_text().replace('human', 'Homo sapiens'))   # same species, other name
  code, out = ws.cli('run', 'weekly')
  assert code == 0, out
  # source changed; organism and proteome reread it but produce the same bytes,
  # so assign and combine stay in place.
  assert sorted(ws.executions()) == sorted(
    ['source -', 'organism -', 'proteome 9606', 'proteome 10090', 'proteome 1773'])


def test_no_deps_refuses_and_names_what_is_missing(ws):
  code, out = ws.cli('run', 'proteome', '--no-deps')
  assert code == 2
  assert 'source (never built)' in out and 'organism (waits for source' in out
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


def test_split_stage_rebuilds_only_items_whose_slice_changed(ws):
  assert ws.cli('run', 'annot')[0] == 0
  assert sorted(ws.executions()) == sorted(
    ['source -', 'organism -', 'slices -', 'annot 9606', 'annot 10090', 'annot 1773'])
  ws.reset_executions()
  taxa = ws.root / 'taxa.tsv'
  taxa.write_text(taxa.read_text().replace('mouse', 'Mus musculus'))
  code, out = ws.cli('run', 'annot')
  assert code == 0, out
  executed = ws.executions()
  assert 'slices -' in executed and 'organism -' in executed
  assert [e for e in executed if e.startswith('annot')] == ['annot 10090']   # only the changed slice


def test_hints_are_readable_but_never_keyed(ws):
  assert ws.cli('run', 'annot')[0] == 0
  ws.reset_executions()
  code, out = ws.cli('run', 'annot', '--force', 'organism')    # organism is only a hint of annot
  assert code == 0, out
  assert not [e for e in ws.executions() if e.startswith('annot')]


def test_secret_params_never_change_keys(ws):
  assert ws.cli('run', 'annot')[0] == 0
  code, out = ws.cli('--set', 'source.token="/elsewhere/token"', 'run', 'annot', '--check')
  assert 'BUILD' not in out


def test_resolver_refuses_an_unreadable_value_before_anything_runs(ws):
  code, out = ws.cli('--set', 'source.snapshot="snap_20261206"', 'run', 'weekly')
  assert code == 2
  assert 'snapshot snap_20261206 is not readable; readable: snap_20261115, snap_20261129' in out
  assert ws.executions() == [] and not (ws.home / 'runs').exists() or not any((ws.home / 'runs').iterdir())


def test_an_unreadable_input_file_is_refused_at_plan_time(ws):
  taxa = ws.root / 'taxa.tsv'
  taxa.chmod(0o200)                       # like dev's nonpeptide OWL: present, not readable
  try:
    code, out = ws.cli('run', 'weekly')
  finally:
    taxa.chmod(0o644)
  assert code == 2 and f'input file not readable by this user: {taxa}' in out
  assert ws.executions() == []


def test_an_incomplete_output_is_retried_until_an_attempt_is_complete(ws):
  """Like a skipped UniProt fetch: main's assign reselects such a species on the next run."""
  skip = ws.control / 'skip-proteome-10090'
  skip.write_text('')
  assert ws.cli('run', 'weekly')[0] == 0
  ws.reset_executions()
  code, out = ws.cli('run', 'weekly')                    # UniProt still failing: retried, still incomplete
  assert code == 0 and 'proteome  BUILD      1/3 species (1 retry: a fetch was skipped)' in out, out
  assert ws.executions().count('proteome 10090') == 1 and 'proteome 9606' not in ws.executions()
  skip.unlink()
  ws.reset_executions()
  code, out = ws.cli('run', 'weekly')                    # this time the fetch works
  assert code == 0 and 'retry: a fetch was skipped' in out
  assert 'proteome 10090' in ws.executions() and 'assign 10090' in ws.executions()
  ws.reset_executions()
  code, out = ws.cli('run', 'weekly', '--check')         # complete now: no more retries
  assert 'BUILD' not in out, out


def test_a_job_killed_by_a_signal_says_so_with_its_python_stack(ws):
  """Golden run on dev: assign [7959] died after 2 s with nothing in its log."""
  (ws.control / 'crash-assign-10090').write_text('')
  code, out = ws.cli('run', 'weekly')
  assert code == 1 and 'FAILED  assign [10090]  (killed by SIGABRT; log ' in out, out
  log = next((ws.home / 'runs').glob('*/log/assign/10090.log')).read_text()
  assert 'Fatal Python error: Aborted' in log and 'toy_pipeline.py' in log
  assert '  killed by SIGABRT\n  log ' in out                  # the failure summary
  assert 'killed by SIGABRT' in next((ws.home / 'runs').glob('*/report.html')).read_text()
