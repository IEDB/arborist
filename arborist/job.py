"""Child-process entry point: run one stage job from a JSON spec.

`python -m arborist.job SPEC.json` imports the pipeline, builds the stage's
Context from the spec (declared inputs, outputs and params only), runs it and
checks every declared output exists. Exit 0 = success; any other exit is a
failure whose traceback is in the job log.
"""

import json
import shutil
import sys
import traceback
from pathlib import Path

from .stage import Context, load_pipeline


def main(spec_path):
  spec = json.loads(Path(spec_path).read_text())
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
