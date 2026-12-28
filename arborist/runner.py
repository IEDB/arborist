"""Execute a plan: one child process per job, bounded by workers and a memory budget.

Each job runs as `python -m arborist.job` in its own process, writing into a
private temp directory; on success the output is committed to the store under
its key and recorded in the ledger. Peak RSS comes from the kernel (wait4).
Resume needs no special logic: re-planning the same run finds every finished
key in place and only the rest is built.
"""

import fcntl
import json
import os
import signal
import socket
import subprocess
import sys
import time
from contextlib import contextmanager
from datetime import date
from pathlib import Path

from .ledger import Ledger, now
from .plan import BUILD, IN_PLACE, PlanError, format_plan, make_plan
from .stage import load_pipeline
from .store import Store, remove_tree


class RunError(Exception):
  pass


class Stopped(KeyboardInterrupt):
  """SIGTERM (systemctl stop, kill): handled exactly like Ctrl-C. Running jobs are
  stopped, the run is recorded as interrupted, and `arborist resume` continues it."""


def raise_stopped(signum, frame):
  """SIGTERM handler for the CLI process."""
  raise Stopped()


class Home:
  """Everything that lives under config.home."""

  def __init__(self, config):
    self.config = config
    self.root = config.home
    self.root.mkdir(parents=True, exist_ok=True)
    self.runs = self.root / 'runs'
    self.runs.mkdir(exist_ok=True)
    self.store = Store(self.root)
    self.ledger = Ledger(self.root)
    self.pipeline = load_pipeline(config.pipeline, config.pipeline_path)

  @contextmanager
  def lock(self):
    handle = open(self.root / 'run.lock', 'a+')
    try:
      fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
      running = self.ledger.latest_run(['running'])
      raise RunError(f'another run holds {self.root}/run.lock'
                     + (f' ({running["id"]}, pid {running["pid"]})' if running else ''))
    try:
      yield
    finally:
      fcntl.flock(handle, fcntl.LOCK_UN)
      handle.close()

  def new_run_id(self, kind):
    stem = f'{date.today().isoformat()}.{kind}'
    n = 1
    while (self.runs / f'{stem}.{n}').exists():
      n += 1
    return f'{stem}.{n}'


def _git_sha(root):
  """The commit of the code: git, or for a tree made by `git archive` (no .git, as on dev)
  arborist/COMMIT, which git fills in on export (.gitattributes export-subst)."""
  try:
    out = subprocess.run(['git', '-C', str(root), 'rev-parse', '--short', 'HEAD'],
                         capture_output=True, text=True, timeout=10)
    if out.stdout.strip():
      return out.stdout.strip()
  except OSError:
    pass
  exported = (Path(__file__).parent / 'COMMIT').read_text().strip()
  return None if exported.startswith('$Format') else exported


def exit_text(code):
  """'exit status 1', or 'killed by SIGILL' for a job a signal ended (no traceback of its own)."""
  if code < 0:
    try:
      return f'killed by {signal.Signals(-code).name}'
    except ValueError:
      return f'killed by signal {-code}'
  return f'exit status {code}'


def _log_tail(path, lines=20):
  try:
    return '\n'.join(Path(path).read_text(errors='replace').splitlines()[-lines:])
  except OSError:
    return ''


class Run:
  def __init__(self, home, run_id, manifest, out=print):
    self.home = home
    self.id = run_id
    self.manifest = manifest
    self.dir = home.runs / run_id
    self.out = out
    self.force = {tuple(f) if isinstance(f, list) else f for f in manifest['force']}

  def plan(self):
    return make_plan(self.home.pipeline, self.home.config, self.home.ledger, self.home.store,
                     self.manifest['stages'], force=self.force, salt=self.manifest['salt'],
                     resolved=self.manifest['resolved'], only=self.manifest.get('only'))

  def _record(self, job, **fields):
    """Update the job row; final states are also appended to runs/<id>/jobs.jsonl (ledger rebuild)."""
    self.home.ledger.set_job(self.id, job.stage, job.item, key=job.key, **fields)
    if fields.get('status') in ('built', 'reused', 'failed'):
      row = dict(self.home.ledger.one('SELECT * FROM jobs WHERE run_id=? AND stage=? AND item=?',
                                      self.id, job.stage, job.item or ''))
      row['item'] = job.item
      if fields['status'] == 'built':
        row.update(code=job.code, params=job.keyed, inputs=job.inputs)
      with open(self.dir / 'jobs.jsonl', 'a') as handle:
        handle.write(json.dumps(row) + '\n')

  def _live_report(self):
    from .report import write_report
    try:
      write_report(self.home, self.id)
    except Exception as error:                # a report problem never stops the run
      self.out(f'warning: report not written: {error}')

  def _load_metrics(self, job):
    if self.home.pipeline.stages[job.stage].metrics:
      from .metrics import load_metrics_file
      path = self.home.store.path(job.stage, job.item, job.key) / 'metrics.tsv'
      load_metrics_file(self.home.ledger, self.id, path)

  def _spec(self, job, tmp):
    pipeline, store = self.home.pipeline, self.home.store
    inputs = {}
    for dep, ref in job.refs.items():
      if 'many' in ref:
        inputs[dep] = {item: str(store.path(dep, item, k)) for item, k in ref['many'].items()}
      else:
        path = store.path(dep, ref['item'], ref['key'])
        inputs[dep] = str(path / ref['sub']) if ref.get('sub') else str(path)
    return {
      'pipeline': self.home.config.pipeline,
      'pipeline_path': list(self.home.config.pipeline_path),
      'stage': job.stage, 'item': job.item, 'out_dir': str(tmp),
      'inputs': inputs, 'params': job.params, 'threads': pipeline.stages[job.stage].threads,
      'orchestrator': os.getpid(),
    }

  def _launch(self, job, need):
    tmp = self.home.store.new_tmp()
    spec_path = tmp.parent / f'{tmp.name}.json'
    spec_path.write_text(json.dumps(self._spec(job, tmp)))
    log = self.dir / 'log' / job.stage / f'{job.item or job.stage}.log'
    log.parent.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    env['PYTHONPATH'] = os.pathsep.join(
      [str(Path(__file__).resolve().parents[1]), *self.home.config.pipeline_path,
       env.get('PYTHONPATH', '')]).strip(os.pathsep)
    with open(log, 'w') as handle:
      proc = subprocess.Popen([sys.executable, '-m', 'arborist.job', str(spec_path)],
                              stdout=handle, stderr=subprocess.STDOUT, env=env,
                              start_new_session=True)
    started = time.monotonic()
    self._record(job, status='running', reason=job.reason, started=now(), log=str(log), mem_gb=need)
    return {'job': job, 'proc': proc, 'tmp': tmp, 'spec': spec_path, 'log': log, 't0': started, 'need': need}

  def _need(self, job):
    """Memory to reserve for a job (GiB): its stage's declared mem_gb, or more if this stage
    and item ever peaked higher (any earlier run, failed ones too), with a quarter on top.
    So the first runs set the budgets from measurement, and a large species such as human
    is not started next to others the memory budget cannot hold."""
    declared = self.home.pipeline.stages[job.stage].mem_gb
    row = self.home.ledger.one('SELECT MAX(peak_rss_kb) kb FROM jobs WHERE stage=? AND item=?',
                               job.stage, job.item or '')
    measured = row['kb'] * 1.25 / 1048576 if row and row['kb'] else 0
    return round(max(declared, measured), 2)

  def _finish(self, task, status, rusage):
    job = task['job']
    seconds = round(time.monotonic() - task['t0'], 3)
    peak = rusage.ru_maxrss if rusage else None
    task['spec'].unlink(missing_ok=True)
    if status == 0:
      files = self.home.store.commit(task['tmp'], job.stage, job.item, job.key)
      self.home.ledger.add_artifact(job.key, job.stage, job.item, files, job.code, job.keyed,
                                    job.inputs, self.id)
      self._load_metrics(job)
      self._record(job, status='built', ended=now(), seconds=seconds, peak_rss_kb=peak)
      return True
    remove_tree(task['tmp'])
    error = f'{_log_tail(task["log"])}\n{exit_text(status)}'.strip()   # last: the report shows the last lines
    self._record(job, status='failed', ended=now(), seconds=seconds, peak_rss_kb=peak, error=error)
    return False

  def execute(self):
    pipeline, config = self.home.pipeline, self.home.config
    plan = self.plan()
    state = {}

    def absorb(plan):
      for job in plan.jobs.values():
        if job.id in state:
          continue
        if job.status == IN_PLACE:
          state[job.id] = 'done'
          row = self.home.ledger.one('SELECT status FROM jobs WHERE run_id=? AND stage=? AND item=?',
                                     self.id, job.stage, job.item or '')
          if row is None or row['status'] != 'built':
            self._record(job, status='reused', reason='in place', ended=now())
            self._load_metrics(job)
        else:
          state[job.id] = 'todo'

    absorb(plan)
    running, failed = {}, []
    budget = config.memory_gb

    def stop_children(sig):
      for task in running.values():
        try:
          os.killpg(task['proc'].pid, sig)
        except ProcessLookupError:
          pass

    try:
      while True:
        if not failed:
          ready = [j for j in plan.jobs.values()
                   if state[j.id] == 'todo' and all(state.get(d) == 'done' for d in j.deps)]
          for job in ready:
            in_use = sum(t['need'] for t in running.values())
            need = self._need(job)
            if len(running) >= config.workers or (running and in_use + need > budget):
              break
            task = self._launch(job, need)
            running[task['proc'].pid] = task
            state[job.id] = 'running'
            label = job.stage + (f' [{job.item}]' if job.item else '')
            self.out(f'  start   {label}  ({job.reason})')

        if not running:
          if failed or not plan.pending:
            break
          plan = self.plan()          # a fan-out source finished: its items are known now
          before = len(state)
          absorb(plan)
          if len(state) == before and not any(s == 'todo' for s in state.values()):
            break
          continue

        finished = False
        for pid, task in list(running.items()):
          got, status, rusage = os.wait4(pid, os.WNOHANG)
          if got == 0:
            continue
          finished = True
          del running[pid]
          code = os.waitstatus_to_exitcode(status)
          job = task['job']
          label = job.stage + (f' [{job.item}]' if job.item else '')
          if self._finish(task, code, rusage):
            state[job.id] = 'done'
            self.out(f'  done    {label}')
          else:
            state[job.id] = 'failed'
            failed.append(job)
            self.out(f'  FAILED  {label}  ({exit_text(code)}; log {task["log"]})')
          if all(state[j.id] in ('done', 'failed') for j in plan.jobs.values() if j.stage == job.stage):
            self._live_report()                 # a stage finished: the report is live during the run
        if not finished:
          time.sleep(0.05)
    except KeyboardInterrupt:
      stop_children(signal.SIGTERM)
      for task in running.values():
        task['proc'].wait()
        self._finish(task, -15, None)
      raise
    return failed


def start(home, target, kind=None, force=(), tags=(), out=print, no_deps=False, only=None):
  """Plan and execute a new run of `target`; returns (run_id, failed_jobs)."""
  pipeline, config = home.pipeline, home.config
  stages = pipeline.expand(target)
  kind = kind or target
  only = sorted(set(only)) if only else None
  with home.lock():
    home.store.clear_tmp()
    run_id = home.new_run_id(kind)
    probe = make_plan(pipeline, config, home.ledger, home.store, stages, force=set(force), salt=run_id,
                      only=only)
    if no_deps:
      upstream = [j for j in probe.to_build() if j.stage not in stages]
      waiting = [n for n in probe.pending if n not in stages]
      if upstream or waiting:
        names = sorted({j.stage for j in upstream})
        parts = [f'{n} ({next(j.reason for j in upstream if j.stage == n)})' for n in names]
        parts += [f'{n} ({probe.pending[n]})' for n in waiting]
        raise PlanError('not in place, and --no-deps forbids building it: ' + ', '.join(parts)
                        + f'\nrun: arborist run {(names or waiting)[0]}')
    manifest = {
      'id': run_id, 'env': config.env, 'kind': kind, 'target': target, 'stages': stages,
      'force': [list(f) if isinstance(f, tuple) else f for f in force], 'salt': run_id, 'only': only,
      'resolved': probe.resolved, 'config': str(config.path),
      'code': _git_sha(pipeline.root), 'host': socket.gethostname(), 'started': now(),
      'tags': sorted({config.env, kind, *tags}),
    }
    run_dir = home.runs / run_id
    (run_dir / 'log').mkdir(parents=True)
    (run_dir / 'manifest.json').write_text(json.dumps(manifest, indent=2, sort_keys=True))
    home.ledger.add_run(run_id, config.env, kind, stages, manifest, os.getpid(), manifest['tags'])
    out(format_plan(probe, pipeline, header=f'run {run_id}  ({config.env})'))
    return run_id, _execute(home, run_id, manifest, out)


def resume(home, run_id=None, out=print):
  """Continue RUN, or the latest run that did not finish: failed, interrupted, or still
  marked running although its orchestrator died (killed, OOM, reboot). A run that is
  really running is refused by the lock."""
  row = home.ledger.run(run_id) if run_id else home.ledger.latest_run(['failed', 'interrupted', 'running'])
  if row is None:
    raise RunError(f'no run {run_id!r}' if run_id else 'no unfinished run to resume')
  if row['status'] == 'done':
    raise RunError(f'run {row["id"]} finished; nothing to resume')
  manifest = json.loads(row['manifest'])
  with home.lock():
    home.store.clear_tmp()
    home.ledger.set_run(row['id'], 'running', pid=os.getpid(), ended=False)
    out(f'resume {row["id"]}')
    return row['id'], _execute(home, row['id'], manifest, out)


def _finish_run(home, run_id, status):
  home.ledger.set_run(run_id, status)
  result = {'status': status, 'ended': home.ledger.run(run_id)['ended']}
  (home.runs / run_id / 'result.json').write_text(json.dumps(result, indent=2))


def run_gate(home, run_id):
  """Compare this run's metrics with its baseline using the pipeline's gate; store the verdict."""
  gate_fn = home.pipeline.gate_fn
  if gate_fn is None:
    return None
  ledger = home.ledger
  current, schema = ledger.metric_map(run_id)
  if not current:
    return None                       # this target produced no metrics: nothing to gate
  baseline_id = ledger.baseline(run_id)
  baseline = None
  if baseline_id:
    baseline, base_schema = ledger.metric_map(baseline_id)
    if base_schema != schema:
      baseline = None
  level, findings = gate_fn(current, baseline, home.config)
  if level not in ('GREEN', 'YELLOW', 'ORANGE', 'RED'):
    raise RunError(f'gate returned level {level!r}; expected GREEN, YELLOW, ORANGE or RED')
  verdict = {'baseline': baseline_id if baseline is not None else None, 'level': level, 'findings': list(findings)}
  ledger.set_gate(run_id, verdict['baseline'], level, verdict['findings'])
  (home.runs / run_id / 'gate.json').write_text(json.dumps(verdict, indent=2))   # for ledger rebuild
  return level


def _execute(home, run_id, manifest, out):
  run = Run(home, run_id, manifest, out)
  try:
    failed = run.execute()
  except KeyboardInterrupt:
    _finish_run(home, run_id, 'interrupted')
    out(f'interrupted. resume with: arborist resume {run_id}')
    raise
  except PlanError:                   # a stage planned mid-run (after its fan-out) cannot be keyed
    _finish_run(home, run_id, 'failed')
    out(f'failed while planning. fix the cause, then: arborist resume {run_id}')
    raise
  _finish_run(home, run_id, 'failed' if failed else 'done')
  try:                                # nothing below may hide the run's own result
    if not failed:
      level = run_gate(home, run_id)
      if level:
        out(f'gate    {level}')
    from .dashboard import write_dashboard
    from .notify import send_run_mail
    from .report import write_report
    write_report(home, run_id)
    write_dashboard(home)
    send_run_mail(home, run_id, out)
  except Exception as error:
    out(f'warning: gate/report/mail not completed: {error}')
  return failed
