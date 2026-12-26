"""Child-process entry point: run one stage job from a JSON spec.

`python -m arborist.job SPEC.json` imports the pipeline, builds the stage's
Context from the spec (declared inputs, outputs and params only), runs it and
checks every declared output exists. Exit 0 = success; any other exit is a
failure whose traceback is in the job log.
"""

import ctypes
import faulthandler
import json
import os
import shutil
import signal
import sys
import traceback
from pathlib import Path

from .stage import Context, load_pipeline

PR_SET_PDEATHSIG = 1


def follow_orchestrator(orchestrator_pid):
  """Stop this job, and every tool it started, when the orchestrator dies or stops it.

  The job leads its own process group (the orchestrator starts it in a new session),
  so its tools share that group. The kernel sends SIGTERM to this process when the
  orchestrator exits for any reason, SIGKILL and OOM included (Linux PR_SET_PDEATHSIG);
  on SIGTERM the job terminates its whole group, then exits 143.

  Processes the job forks (a multiprocessing pool: ARC) get the default SIGTERM back.
  Otherwise Pool.terminate(), which SIGTERMs its live workers on every normal exit, made a
  worker run this handler and stop the whole job (golden run: assign [7959], [8668])."""
  def stop(signum, frame):
    signal.signal(signal.SIGTERM, signal.SIG_IGN)
    os.killpg(0, signal.SIGTERM)
    os._exit(143)

  signal.signal(signal.SIGTERM, stop)
  os.register_at_fork(after_in_child=lambda: signal.signal(signal.SIGTERM, signal.SIG_DFL))
  ctypes.CDLL(None, use_errno=True).prctl(PR_SET_PDEATHSIG, signal.SIGTERM)
  if os.getppid() != orchestrator_pid:       # it died before the death signal was armed
    stop(signal.SIGTERM, None)


def main(spec_path):
  faulthandler.enable()          # a crash in native code (SIGSEGV, SIGILL, SIGABRT) leaves its Python stack in the log
  spec = json.loads(Path(spec_path).read_text())
  follow_orchestrator(spec['orchestrator'])
  pipeline = load_pipeline(spec['pipeline'], spec['pipeline_path'])
  stage = pipeline.stages[spec['stage']]
  out_dir = Path(spec['out_dir'])
  ctx = Context(stage, spec['item'], out_dir, spec['inputs'], spec['params'], spec['threads'])
  label = stage.name + (f' [{spec["item"]}]' if spec['item'] else '')
  print(f'arborist: start {label}', flush=True)
  try:
    stage.fn(ctx)
  finally:
    scratch = out_dir.parent / f'{out_dir.name}.scratch'
    if scratch.exists():
      shutil.rmtree(scratch, ignore_errors=True)
  missing = [name for name in stage.outputs if not (out_dir / name).exists()]
  if missing:
    raise SystemExit(f'arborist: stage {stage.name!r} finished without declared outputs: {", ".join(missing)}')
  print(f'arborist: done {label}', flush=True)


if __name__ == '__main__':
  try:
    main(sys.argv[1])
  except SystemExit:
    raise
  except BaseException:
    traceback.print_exc()
    sys.exit(1)
