"""The plan: for every job a target needs, is its output in place, and if not, why.

Every job has a key = sha256(stage, code version, parameter values, content of
declared input files, fan-out item, content of its inputs' outputs, force
salt). Inputs count by what they contain, not by how they were made, so a
rebuilt input with identical bytes leaves everything downstream in place
(early cutoff); a stage whose input still has to be (re)built is shown as
pending until that input exists. A job is "in place" only if an artifact with
its exact key is recorded in the ledger and still present with recorded sizes.
"""

import hashlib
import json
import os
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
  refs: dict = field(default_factory=dict)   # stage -> where its output is, for inputs and hints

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
  files = [path] if path.is_file() else sorted(p for p in path.rglob('*') if p.is_file())
  unreadable = [str(f) for f in files if not os.access(f, os.R_OK)]
  if unreadable:
    raise PlanError(f'input file not readable by this user: {", ".join(unreadable[:5])}'
                    + (f' (and {len(unreadable) - 5} more)' if len(unreadable) > 5 else ''))
  if path.is_file():
    return ledger.fingerprint(path, sha256_file)
  digest = hashlib.sha256()
  for child in files:
    digest.update(str(child.relative_to(path)).encode())
    digest.update(ledger.fingerprint(child, sha256_file).encode())
  return digest.hexdigest()


def resolve_params(pipeline, config, names):
  """Concrete values for `names`. A param with a resolver goes through it (it may pick
  a value for 'auto' or refuse a bad one); 'auto' without a resolver is an error."""
  values = {}
  for name in names:
    if name not in config.params:
      raise PlanError(f'parameter {name!r} is not set in {config.path}')
    value = config.params[name]
    if name in pipeline.resolvers:
      value = pipeline.resolvers[name](value, config)
    elif value == 'auto':
      raise PlanError(f'parameter {name!r} is "auto" but no resolver is declared for it')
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


def _retry(ledger, store, stage, item, base, salt, why):
  """For an output that is in place but incomplete (stage.retry said why): the latest
  complete retry of it if there is one; else a retry keyed on (base, this run)."""
  rows = ledger.q('SELECT key, files, params FROM artifacts WHERE stage=? AND item=? '
                  'ORDER BY created DESC, rowid DESC', stage.name, item or '')
  for row in rows:
    if json.loads(row['params'] or '{}').get('retry_of') == base and \
       store.verify(stage.name, item, row['key'], json.loads(row['files'])):
      if not stage.retry(store.path(stage.name, item, row['key'])):
        return row['key'], IN_PLACE, ''
      break                                     # the latest retry is incomplete too: try again
  key = make_key({'retry_of': base, 'salt': salt})
  row = ledger.artifact(key)
  if row is not None and store.verify(stage.name, item, key, json.loads(row['files'])):
    return key, IN_PLACE, ''                    # this run already retried it (resume)
  return key, BUILD, f'retry: {why}'


def make_plan(pipeline, config, ledger, store, targets, force=(), salt=None, resolved=None, only=None):
  """Plan every job needed for `targets` (stage names).

  force: set of stage names, or (stage, item) pairs, to rebuild regardless.
  salt:  mixed into forced jobs' keys (the run id), so a forced rebuild gets a
         new key and everything downstream follows, while resuming the same
         run reuses what it already rebuilt.
  only:  restrict per-item stages to these items (`run ... --species`); stages
         that need every item are then left out of the plan, with the reason.
  """
  order = pipeline.order(targets)
  resolved = dict(resolved or {})
  needed = sorted({p for name in order for p in pipeline.stages[name].params} - set(resolved))
  resolved.update(resolve_params(pipeline, config, needed))

  jobs, pending, items = {}, {}, {}
  files_cache = {}

  def content(key, sub=None):
    """Key of what an artifact contains (or of one item directory in it): early cutoff.
    A rebuilt input with the same bytes leaves everything downstream in place."""
    if key not in files_cache:
      files_cache[key] = [[f[0], f[2]] for f in json.loads(ledger.artifact(key)['files'])]
    entries = files_cache[key]
    if sub:
      entries = [e for e in entries if e[0].startswith(f'{sub}/')]
    return make_key({'files': entries})

  for name in order:
    stage = pipeline.stages[name]
    deps_all = pipeline.deps(name)
    blocked = [d for d in deps_all if d in pending]
    if blocked:
      pending[name] = f'waits for {blocked[0]}'
      continue
    if only and not stage.per and any(pipeline.stages[d].per for d in stage.inputs):
      pending[name] = 'needs every species; not run with --species'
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
      if only:
        unknown = sorted(set(only) - set(item_list))
        if unknown:
          raise PlanError(f'not an active {stage.per}: {", ".join(unknown)}')
        item_list = [i for i in item_list if i in only]
      items[name] = item_list
    else:
      item_list = [None]

    # Inputs are keyed by content, so every input must exist before this stage can be keyed.
    unready = []
    for dep in stage.inputs:
      dep_items = items.get(dep, [None]) if pipeline.stages[dep].per else [None]
      if any(jobs[(dep, i)].status != IN_PLACE for i in dep_items):
        unready.append(dep)
    if unready:
      pending[name] = f'waits for {unready[0]} (then decided by its output)'
      continue

    code = pipeline.code_version(name)
    params = {p: resolved[p] for p in stage.params}
    for p in stage.files:
      if params[p] in ('', None):
        continue
      path = Path(str(params[p])).expanduser()
      params[p] = str(path if path.is_absolute() else (config.path.parent / path).resolve())
    keyed = {p: v for p, v in params.items() if p not in stage.files and p not in stage.secrets}
    keyed.update({f'file:{p}': _fingerprint(ledger, params[p]) if params[p] not in ('', None) else 'none'
                  for p in stage.files})

    for item in item_list:
      inputs, deps, refs = {}, [], {}
      for dep in deps_all:
        if dep not in stage.inputs and dep not in stage.hints:
          deps.append((dep, None))          # the fan-out source: ordering only
          continue
        dep_stage = pipeline.stages[dep]
        if dep_stage.per and dep_stage.per == stage.per:
          art = jobs[(dep, item)].key
          refs[dep] = {'key': art, 'item': item}
          deps.append((dep, item))
          ref_key = content(art) if dep in stage.inputs else None
        elif dep_stage.per:
          refs[dep] = {'many': {i: jobs[(dep, i)].key for i in items[dep]}}
          deps.extend((dep, i) for i in items[dep])
          ref_key = {i: content(jobs[(dep, i)].key) for i in items[dep]} if dep in stage.inputs else None
        elif dep_stage.split and dep_stage.split == stage.per:
          art = jobs[(dep, None)].key
          subdir = f'{dep_stage.outputs[0]}/{item}'      # split stages write <first output>/<item>/
          refs[dep] = {'key': art, 'item': None, 'sub': subdir}
          deps.append((dep, None))
          ref_key = content(art, subdir) if dep in stage.inputs else None
        else:
          art = jobs[(dep, None)].key
          refs[dep] = {'key': art, 'item': None}
          deps.append((dep, None))
          ref_key = content(art) if dep in stage.inputs else None
        if dep in stage.inputs:
          inputs[dep] = ref_key

      forced = name in force or (name, item) in force
      key = make_key({
        'stage': name, 'code': code, 'params': keyed,
        'item': item, 'inputs': inputs, 'salt': salt if forced else None,
      })
      job_keyed = keyed
      row = ledger.artifact(key)
      if row is not None and store.verify(name, item, key, json.loads(row['files'])):
        status, reason = IN_PLACE, ''
        why = stage.retry(store.path(name, item, key)) if stage.retry else None
        if why:
          job_keyed = {**keyed, 'retry_of': key}
          key, status, reason = _retry(ledger, store, stage, item, key, salt, why)
      else:
        status = BUILD
        reason = 'forced' if forced else _why(ledger, store, name, item, code, keyed, inputs)
      jobs[(name, item)] = Job(name, item, key, status, reason, code, params, job_keyed, inputs, deps, refs)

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
