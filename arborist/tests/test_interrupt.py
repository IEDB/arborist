"""A run whose orchestrator dies (SIGKILL) or is stopped (SIGTERM, as `systemctl stop` does),
and a second run started while one runs. The orchestrator runs in its own process here,
so it can be signalled like a real run; proteome [10090] hangs until it is killed."""

import json
import signal
import sqlite3
import time

from conftest import alive, wait_gone


def _start_hanging_run(ws):
  ws.hang('proteome', '10090')
  proc = ws.spawn('run', 'weekly')
  return proc, ws.wait_started('proteome', '10090')


def _kill_orchestrator(ws):
  """SIGKILL the orchestrator mid-run (as the OOM killer would). Its running job must stop
  by itself: the kernel signals it when its orchestrator dies (no orphan keeps writing)."""
  proc, job = _start_hanging_run(ws)
  proc.kill()
  proc.communicate()
  wait_gone(job, timeout=10)
  ws.hang('proteome', '10090', on=False)
  ws.reset_executions()
  (run_id,) = [p.name for p in (ws.home / 'runs').iterdir()]
  return run_id


def _run_status(ws, run_id):
  db = sqlite3.connect(ws.home / 'state.db')
  return db.execute('SELECT status FROM runs WHERE id=?', (run_id,)).fetchone()[0]


def test_a_killed_orchestrator_leaves_nothing_that_blocks_a_new_run(ws):
  _kill_orchestrator(ws)
  leftovers = [p.name for p in (ws.home / 'tmp').iterdir()]
  assert any(name.endswith('.json') for name in leftovers), leftovers    # the job spec it never removed
  code, out = ws.cli('run', 'weekly')
  assert code == 0, out
  assert list((ws.home / 'tmp').iterdir()) == []


def test_a_killed_orchestrator_run_is_resumed_by_plain_resume(ws):
  run_id = _kill_orchestrator(ws)
  code, out = ws.cli('status')
  assert 'arborist resume' in out and run_id in out
  code, out = ws.cli('resume')                                          # no run id: finds the stale run
  assert code == 0, out
  assert f'resume {run_id}' in out
  assert 'proteome 10090' in ws.executions() and 'source -' not in ws.executions()
  assert _run_status(ws, run_id) == 'done'
  assert len(list((ws.home / 'runs').iterdir())) == 1


def test_sigterm_stops_the_jobs_and_marks_the_run_interrupted(ws):
  proc, job = _start_hanging_run(ws)
  (report,) = (ws.home / 'runs').glob('*/report.html')                  # live: written as stages finish
  assert '<span class="v RUNNING">RUNNING</span>' in report.read_text()
  proc.send_signal(signal.SIGTERM)
  out, _ = proc.communicate(timeout=60)
  assert proc.returncode == 143, out
  (run_id,) = [p.name for p in (ws.home / 'runs').iterdir()]
  assert f'interrupted. resume with: arborist resume {run_id}' in out
  assert not alive(job)                                                  # the orchestrator stopped it
  assert _run_status(ws, run_id) == 'interrupted'
  assert json.loads((ws.home / 'runs' / run_id / 'result.json').read_text())['status'] == 'interrupted'
  assert ws.cli('status')[1].startswith(f'INTERRUPTED {run_id}  test')

  ws.hang('proteome', '10090', on=False)
  ws.reset_executions()
  code, out = ws.cli('resume')
  assert code == 0, out
  assert 'proteome 10090' in ws.executions()
  assert _run_status(ws, run_id) == 'done'


def test_a_second_run_is_refused_while_one_runs(ws):
  proc, job = _start_hanging_run(ws)
  try:
    code, out = ws.cli('run', 'weekly')
    assert code == 2 and 'another run holds' in out, out
    code, out = ws.cli('resume')                                        # the running run is not resumable twice
    assert code == 2 and 'another run holds' in out, out
    code, out = ws.cli('status')
    assert out.startswith('RUNNING'), out
  finally:
    proc.send_signal(signal.SIGTERM)
    proc.communicate(timeout=60)
  assert len(list((ws.home / 'runs').iterdir())) == 1


def test_a_job_that_once_peaked_high_runs_alone(ws):
  """Budgets come from measurement: proteome [9606] once peaked at 3.5 GiB, so with a 4 GiB
  budget no other job may start beside it, although its stage declares 1 GiB."""
  assert ws.cli('run', 'weekly')[0] == 0
  db = sqlite3.connect(ws.home / 'state.db')
  db.execute("UPDATE jobs SET peak_rss_kb=? WHERE stage='proteome' AND item='9606'", (int(3.5 * 1048576),))
  db.commit()
  ws.hang('proteome', '9606')
  ws.reset_executions()
  proc = ws.spawn('run', 'weekly', '--force', 'proteome')
  try:
    ws.wait_started('proteome', '9606')
    time.sleep(1)
    assert [e for e in ws.executions() if e.startswith('proteome')] == ['proteome 9606']
  finally:
    proc.send_signal(signal.SIGTERM)
    proc.communicate(timeout=60)
  reserved = db.execute("SELECT mem_gb FROM jobs WHERE stage='proteome' AND item='9606' AND run_id="
                        "(SELECT id FROM runs ORDER BY rowid DESC LIMIT 1)").fetchone()[0]
  assert reserved == 4.38


def test_a_worker_pool_ending_does_not_stop_its_job(ws):
  """Golden run on dev: assign [7959] and [8668] exited 143 two seconds in. ARC's forked
  pool workers inherited the job's SIGTERM handler; Pool.terminate() sent them SIGTERM, and
  each worker then stopped the job's whole process group."""
  (ws.control / 'pool-assign-10090').write_text('')
  code, out = ws.cli('run', 'weekly')
  assert code == 0, out
