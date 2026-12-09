"""The plan: for every job a target needs, is its output in place, and if not, why.

Every job has a content key = sha256(stage, code version, parameter values,
fingerprints of declared input files, fan-out item, keys of its inputs,
force salt). Keys are computed from declarations before anything runs, so the
plan is exact: a job is "in place" only if an artifact with that exact key is
recorded in the ledger and still present in the store with the recorded sizes.
"""

import hashlib
import json
from dataclasses import dataclass, field
from pathlib import Path

from .store import sha256_file

IN_PLACE = 'in place'
BUILD = 'BUILD'


class PlanError(Exception):
  pass


@dataclass
class Job:
  stage: str
  item: str | None
  key: str
  status: str                 # IN_PLACE or BUILD
  reason: str
  code: str
  params: dict                # values the stage sees (file params as absolute paths)
  keyed: dict                 # what the key and the ledger record: params, file params by content
  inputs: dict                # stage -> key, or stage -> {item: key} when aggregated
  deps: list = field(default_factory=list)   # (stage, item) pairs this job waits on

  @property
  def id(self):
    return (self.stage, self.item)


@dataclass
class Plan:
  jobs: dict                  # (stage, item) -> Job
  order: list                 # stage names, upstream first
  pending: dict               # stage -> why its jobs are not known yet
  items: dict                 # stage -> list of items (per-item stages)
  resolved: dict              # param -> concrete value (after 'auto' resolution)

  def stage_jobs(self, stage):
    return [j for j in self.jobs.values() if j.stage == stage]

  def to_build(self):
    return [j for j in self.jobs.values() if j.status == BUILD]


def make_key(payload):
  blob = json.dumps(payload, sort_keys=True, separators=(',', ':'))
  return hashlib.sha256(blob.encode()).hexdigest()[:24]


def _fingerprint(ledger, value):
  path = Path(value)
  if not path.exists():
    raise PlanError(f'input file not found: {path}')
  if path.is_file():
    return ledger.fingerprint(path, sha256_file)
  digest = hashlib.sha256()
  for child in sorted(p for p in path.rglob('*') if p.is_file()):
    digest.update(str(child.relative_to(path)).encode())
    digest.update(ledger.fingerprint(child, sha256_file).encode())
  return digest.hexdigest()


def resolve_params(pipeline, config, names):
  """Concrete values for the parameters `names`; 'auto' goes through the pipeline's resolver."""
  values = {}
  for name in names:
    if name not in config.params:
      raise PlanError(f'parameter {name!r} is not set in {config.path}')
    value = config.params[name]
    if value == 'auto':
      if name not in pipeline.resolvers:
        raise PlanError(f'parameter {name!r} is "auto" but no resolver is declared for it')
      value = pipeline.resolvers[name](config)
    values[name] = value
  return values


def _why(ledger, store, stage, item, code, params, inputs):
  previous = ledger.previous_artifact(stage, item)
  if previous is None:
    return 'never built'
  if previous['code'] is None:
    return 'no build history for these inputs'
  if previous['code'] != code:
    return 'code changed'
  old_params = json.loads(previous['params'])
  changed = sorted(k for k in set(params) | set(old_params) if params.get(k) != old_params.get(k))
  files = [k.removeprefix('file:') for k in changed if k.startswith('file:')]
  if files:
    return 'input file changed: ' + ', '.join(files)
  if changed:
    return 'parameter changed: ' + ', '.join(changed)
  old_inputs = json.loads(previous['inputs'])
  changed = sorted(k for k in set(inputs) | set(old_inputs) if inputs.get(k) != old_inputs.get(k))
  if changed:
    return 'input changed: ' + ', '.join(changed)
  return 'output missing or damaged in the store'


def make_plan(pipeline, config, ledger, store, targets, force=(), salt=None, resolved=None):
  """Plan every job needed for `targets` (stage names).

  force: set of stage names, or (stage, item) pairs, to rebuild regardless.
  salt:  mixed into forced jobs' keys (the run id), so a forced rebuild gets a
         new key and everything downstream follows, while resuming the same
         run reuses what it already rebuilt.
  """
  order = pipeline.order(targets)
  resolved = dict(resolved or {})
  needed = sorted({p for name in order for p in pipeline.stages[name].params} - set(resolved))
  resolved.update(resolve_params(pipeline, config, needed))

  jobs, pending, items = {}, {}, {}
  for name in order:
    stage = pipeline.stages[name]
    blocked = [d for d in pipeline.deps(name) if d in pending]
    if blocked:
      pending[name] = f'waits for {blocked[0]}'
      continue

    if stage.per:
      source = pipeline.items[stage.per]
      source_job = jobs[(source.stage, None)]
      if source_job.status != IN_PLACE:
        pending[name] = f'{stage.per} list comes from {source.stage}'
        continue
      item_list = [str(i) for i in source.read(store.path(source.stage, None, source_job.key))]
      for item in item_list:
        if not item or '/' in item or item.startswith('.'):
          raise PlanError(f'{source.stage} produced an invalid {stage.per} id {item!r}')
      items[name] = item_list
    else:
      item_list = [None]

    code = pipeline.code_version(name)
    params = {p: resolved[p] for p in stage.params}
    for p in stage.files:
      path = Path(str(params[p])).expanduser()
      params[p] = str(path if path.is_absolute() else (config.path.parent / path).resolve())
    keyed = {p: v for p, v in params.items() if p not in stage.files}
    keyed.update({f'file:{p}': _fingerprint(ledger, params[p]) for p in stage.files})

    for item in item_list:
      inputs, deps = {}, []
      for dep in stage.inputs:
        dep_stage = pipeline.stages[dep]
        if dep_stage.per and dep_stage.per == stage.per:
          inputs[dep] = jobs[(dep, item)].key
          deps.append((dep, item))
        elif dep_stage.per:
          inputs[dep] = {i: jobs[(dep, i)].key for i in items[dep]}
          deps.extend((dep, i) for i in items[dep])
        else:
          inputs[dep] = jobs[(dep, None)].key
          deps.append((dep, None))
      if stage.per:
        deps.append((pipeline.items[stage.per].stage, None))

      forced = name in force or (name, item) in force
      key = make_key({
        'stage': name, 'code': code, 'params': keyed,
        'item': item, 'inputs': inputs, 'salt': salt if forced else None,
      })
      row = ledger.artifact(key)
      if row is not None and store.verify(name, item, key, json.loads(row['files'])):
        status, reason = IN_PLACE, ''
      else:
        status = BUILD
        reason = 'forced' if forced else _why(ledger, store, name, item, code, keyed, inputs)
      jobs[(name, item)] = Job(name, item, key, status, reason, code, params, keyed, inputs, deps)

  return Plan(jobs=jobs, order=order, pending=pending, items=items, resolved=resolved)


def format_plan(plan, pipeline, header=''):
  """Human-readable plan: one line per stage, with counts and reasons."""
  lines = [header] if header else []
  width = max((len(n) for n in plan.order), default=10) + 2
  for name in plan.order:
    if name in plan.pending:
      lines.append(f'  {name:<{width}}pending    {plan.pending[name]}')
      continue
    stage_jobs = plan.stage_jobs(name)
    build = [j for j in stage_jobs if j.status == BUILD]
    if pipeline.stages[name].per:
      kind = pipeline.stages[name].per
      if not build:
        lines.append(f'  {name:<{width}}in place   {len(stage_jobs)}/{len(stage_jobs)} {kind}')
      else:
        reasons = {}
        for job in build:
          reasons[job.reason] = reasons.get(job.reason, 0) + 1
        why = '; '.join(f'{n} {r}' for r, n in sorted(reasons.items(), key=lambda x: -x[1]))
        lines.append(f'  {name:<{width}}BUILD      {len(build)}/{len(stage_jobs)} {kind} ({why})')
    else:
      job = stage_jobs[0]
      if job.status == IN_PLACE:
        lines.append(f'  {name:<{width}}in place')
      else:
        lines.append(f'  {name:<{width}}BUILD      {job.reason}')
  return '\n'.join(lines)
