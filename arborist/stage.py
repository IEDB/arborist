"""Stage declarations: what each stage consumes, produces and needs.

A stage is a plain Python function `fn(ctx)` registered on a Pipeline with
everything the orchestrator needs to know about it:

  @pipeline.stage(inputs=['organism'], outputs=['assignments.tsv'],
                  params=['assign.threads'], per='species', mem_gb=4)
  def assign(ctx): ...

The orchestrator derives the dependency graph, the content key of every
output and the run plan from these declarations alone. A stage receives only
the paths of what it declared (see Context); there is no shared build/ tree.
"""

import glob
import hashlib
import importlib
import inspect
import sys
from dataclasses import dataclass, field
from pathlib import Path


class DeclarationError(Exception):
  """The pipeline's declarations are inconsistent (raised at load time)."""


class UndeclaredError(Exception):
  """A stage asked for an input, output or parameter it did not declare."""


@dataclass(frozen=True)
class Stage:
  name: str
  fn: object
  inputs: tuple
  outputs: tuple
  params: tuple
  files: tuple      # params whose value is a file/dir path; its content feeds the key ('' = none)
  secrets: tuple    # params passed to the stage but never part of the key (credential paths)
  hints: tuple      # upstream stages the stage may read, deliberately not part of its key
  per: str | None   # fan-out kind ('species') or None for one job
  split: str | None # this single job writes one <item>/ subdirectory per item of this kind
  mem_gb: float
  threads: int
  code: tuple       # extra source files (globs, relative to pipeline root)
  version: str | None  # explicit code version: replaces source hashing (only for very costly stages)
  metrics: bool     # outputs include metrics.tsv to load into the ledger
  retry: object     # fn(output dir) -> reason the output is incomplete and must be redone, or None
  description: str


@dataclass(frozen=True)
class Items:
  """Where the list of fan-out items (e.g. species ids) comes from."""
  kind: str
  stage: str
  read: object      # fn(path_to_stage_output_dir) -> list[str]


@dataclass
class Pipeline:
  root: Path
  stages: dict = field(default_factory=dict)
  items: dict = field(default_factory=dict)
  targets: dict = field(default_factory=dict)
  resolvers: dict = field(default_factory=dict)
  metric_labels: dict = field(default_factory=dict)
  gate_fn: object = None
  publishes: str | None = None    # the stage whose output `arborist publish` puts live
  publish_fn: object = None       # fn(new_dir, previous_dir_or_None): files derived at publish time
  compared: tuple = ()            # file names `arborist diff` compares by default (the golden set)
  unordered: tuple = ()           # of those, files compared as multisets of rows (order not compared)
  sections: dict = field(default_factory=dict)   # report title -> fn(artifacts, run_id, baseline_id) -> lines

  def stage(self, *, inputs=(), outputs=(), params=(), files=(), secrets=(), hints=(), per=None,
            split=None, mem_gb=1.0, threads=1, code=(), version=None, metrics=False, retry=None, name=None):
    """Declare a stage. Beyond inputs/outputs/params:

    files:   params naming input files or directories, keyed by their content
    secrets: params the stage reads but that never enter the key (e.g. a password file path)
    hints:   upstream stages the stage reads without them entering its key. Use only
             where an output is defined by something else on purpose (proteome
             selection is identified by UniProt release and species, as today).
    per:     fan-out kind: one job per item (species)
    split:   one job whose output holds one <item>/ directory per item; a per-item
             consumer is then keyed on the content of its own item directory only
    retry:   fn(output dir) -> reason, for outputs complete on disk but incomplete in
             substance (a skipped UniProt fetch): the next run redoes them, keyed on the
             original key plus that run, until an attempt comes back complete
    """
    def register(fn):
      stage_name = name or fn.__name__
      if stage_name in self.stages:
        raise DeclarationError(f'stage {stage_name!r} declared twice')
      if not outputs:
        raise DeclarationError(f'stage {stage_name!r} declares no outputs')
      if metrics and 'metrics.tsv' not in outputs:
        raise DeclarationError(f'stage {stage_name!r} has metrics=True but no metrics.tsv output')
      if per and split:
        raise DeclarationError(f'stage {stage_name!r} cannot be both per-item and split')
      self.stages[stage_name] = Stage(
        name=stage_name, fn=fn, inputs=tuple(inputs), outputs=tuple(outputs),
        params=tuple(params) + tuple(p for p in (*files, *secrets) if p not in params),
        files=tuple(files), secrets=tuple(secrets), hints=tuple(hints), per=per, split=split,
        mem_gb=float(mem_gb), threads=int(threads), code=tuple(code), version=version, metrics=metrics,
        retry=retry,
        description=(inspect.getdoc(fn) or '').split('\n')[0],
      )
      return fn
    return register

  def compare(self, *names, unordered=()):
    """Declare the files `arborist diff` compares by default (what a golden check must cover),
    and which of them are compared as multisets of rows, their order not compared. The diff
    output names those files; `arborist diff --strict-order` compares their order too."""
    stray = sorted(set(unordered) - set(names))
    if stray:
      raise DeclarationError(f'unordered files are not among the compared files: {", ".join(stray)}')
    self.compared = tuple(names)
    self.unordered = tuple(unordered)

  def section(self, title):
    """Declare a report section: fn(artifacts, run_id, baseline_id) -> list of lines, where
    artifacts(run_id, stage) gives {item: artifact directory} of that stage in that run."""
    def register(fn):
      self.sections[title] = fn
      return fn
    return register

  def metric(self, name, label):
    """Human label for a metric name, used by reports and the dashboard."""
    self.metric_labels[name] = label

  def gate(self, fn):
    """Register the gate: fn(current, baseline, config) -> (level, findings).

    current/baseline are {(species, metric): value} from the ledger; baseline is
    None when there is nothing to compare with. level is GREEN, YELLOW or RED;
    findings is a list of short strings. The framework runs it after the jobs,
    stores the verdict in the ledger and publish refuses anything not GREEN.
    """
    self.gate_fn = fn
    return fn

  def on_publish(self, stage):
    """Declare the published stage; the decorated fn(new_dir, previous_dir) may add files
    that depend on what was live before (e.g. a delta against the previous publish)."""
    def register(fn):
      self.publishes = stage
      self.publish_fn = fn
      return fn
    return register

  def fan_out(self, kind, *, stage):
    """Declare that items of `kind` are read from `stage`'s output by the decorated fn."""
    def register(fn):
      self.items[kind] = Items(kind=kind, stage=stage, read=fn)
      return fn
    return register

  def resolver(self, param):
    """Register fn(value, config) -> concrete value for `param`.

    Called at plan time for every value of the param ('auto' included), so it
    can both pick a value and refuse a bad one with a clear message.
    """
    def register(fn):
      self.resolvers[param] = fn
      return fn
    return register

  def target(self, name, stages):
    self.targets[name] = tuple(stages)

  def deps(self, name):
    """Upstream stages of `name`: inputs, hints and the stage listing its fan-out items."""
    stage = self.stages[name]
    deps = list(stage.inputs) + [h for h in stage.hints if h not in stage.inputs]
    if stage.per:
      source = self.items[stage.per].stage
      if source not in deps:
        deps.append(source)
    return deps

  def validate(self):
    for stage in self.stages.values():
      for dep in (*stage.inputs, *stage.hints):
        if dep not in self.stages:
          raise DeclarationError(f'stage {stage.name!r} needs unknown stage {dep!r}')
      if stage.per and stage.per not in self.items:
        raise DeclarationError(f'stage {stage.name!r} fans out over {stage.per!r}, but no fan_out declares it')
    for kind, items in self.items.items():
      if items.stage not in self.stages:
        raise DeclarationError(f'fan-out {kind!r} reads unknown stage {items.stage!r}')
    for target, stages in self.targets.items():
      for name in stages:
        if name not in self.stages:
          raise DeclarationError(f'target {target!r} lists unknown stage {name!r}')
    if self.publishes and self.publishes not in self.stages:
      raise DeclarationError(f'on_publish names unknown stage {self.publishes!r}')
    self.order()

  def order(self, names=None):
    """Topological order of `names` and everything upstream of them."""
    wanted = list(self.stages) if names is None else list(names)
    done, result = set(), []

    def visit(name, path):
      if name in done:
        return
      if name in path:
        raise DeclarationError(f'dependency cycle: {" -> ".join(path + [name])}')
      for dep in self.deps(name):
        visit(dep, path + [name])
      done.add(name)
      result.append(name)

    for name in wanted:
      if name not in self.stages:
        raise DeclarationError(f'unknown stage {name!r}')
      visit(name, [])
    return result

  def expand(self, target):
    """Stage names for a target alias or a single stage name."""
    if target in self.targets:
      return list(self.targets[target])
    if target in self.stages:
      return [target]
    known = sorted(set(self.targets) | set(self.stages))
    raise DeclarationError(f'unknown target {target!r}; known: {", ".join(known)}')

  def code_version(self, name):
    """sha256 over the stage's own module file plus its declared extra code files, or
    the stage's explicit `version` string when it declares one."""
    stage = self.stages[name]
    if stage.version:
      return f'v:{stage.version}'
    paths = [Path(inspect.getsourcefile(stage.fn))]
    for pattern in stage.code:
      matches = sorted(glob.glob(str(self.root / pattern), recursive=True))
      if not matches:
        raise DeclarationError(f'stage {name!r}: code pattern {pattern!r} matches nothing under {self.root}')
      paths.extend(Path(m) for m in matches)
    digest = hashlib.sha256()
    for path in paths:
      digest.update(path.name.encode())
      digest.update(path.read_bytes())
    return digest.hexdigest()[:16]


def load_pipeline(module_name, extra_paths=()):
  for p in extra_paths:
    if p not in sys.path:
      sys.path.insert(0, p)
  module = importlib.import_module(module_name)
  pipeline = getattr(module, 'PIPELINE', None)
  if not isinstance(pipeline, Pipeline):
    raise DeclarationError(f'module {module_name!r} has no PIPELINE = Pipeline(...)')
  pipeline.validate()
  return pipeline


class Context:
  """What a running stage may see. Anything undeclared raises UndeclaredError."""

  def __init__(self, stage, item, out_dir, inputs, params, threads):
    self.stage = stage
    self.item = item
    self.threads = threads
    self._out_dir = Path(out_dir)
    self._inputs = inputs      # stage -> Path, or stage -> {item: Path} for aggregated inputs
    self._params = params

  def input(self, stage, file=None):
    """Directory (or one declared file) of an upstream stage's output for this job."""
    if stage not in self._inputs:
      raise UndeclaredError(
        f'stage {self.stage.name!r} read input {stage!r}, which it does not declare; '
        f'declared inputs: {", ".join((*self.stage.inputs, *self.stage.hints)) or "none"}')
    path = self._inputs[stage]
    if isinstance(path, dict):
      raise UndeclaredError(f'input {stage!r} is per-item here; use ctx.each({stage!r})')
    return Path(path) / file if file else Path(path)

  def each(self, stage):
    """{item: directory} for an upstream per-item stage aggregated by this stage."""
    if stage not in self._inputs:
      raise UndeclaredError(f'stage {self.stage.name!r} read input {stage!r}, which it does not declare')
    paths = self._inputs[stage]
    if not isinstance(paths, dict):
      raise UndeclaredError(f'input {stage!r} is not per-item here; use ctx.input({stage!r})')
    return {item: Path(p) for item, p in paths.items()}

  def out(self, name):
    """Path to write declared output `name` (a file, or a directory you create)."""
    if name not in self.stage.outputs:
      raise UndeclaredError(
        f'stage {self.stage.name!r} wrote output {name!r}, which it does not declare; '
        f'declared outputs: {", ".join(self.stage.outputs)}')
    return self._out_dir / name

  def param(self, key):
    if key not in self.stage.params:
      raise UndeclaredError(f'stage {self.stage.name!r} read parameter {key!r}, which it does not declare')
    return self._params[key]

  def scratch(self):
    """A private temporary directory, deleted after the stage, never stored."""
    path = self._out_dir.parent / f'{self._out_dir.name}.scratch'
    path.mkdir(exist_ok=True)
    return path
