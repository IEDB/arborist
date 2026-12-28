"""A small pipeline with the same shape as Arborist, for framework tests.

source (file param) -> organism (species list) -> proteome [per species]
  -> assign [per species] -> combine (metrics) ; plus `sneaky`, which reads an
undeclared input on purpose.

Test-only hooks live in the directory named by $TOY_CONTROL (real stages never
read the environment): every executed job appends a line to executions.log,
a file `fail-<stage>-<item>` makes that job write a partial output and fail,
and a file `hang-<stage>-<item>` makes it write its pid to `started-<stage>-<item>`
and wait until it is killed.
"""

import os
import time
from pathlib import Path

from arborist.metrics import TOTAL, write_metrics
from arborist.stage import Pipeline

PIPELINE = Pipeline(root=Path(__file__).parent)


def _control(stage, item=None):
  control = Path(os.environ['TOY_CONTROL'])
  with open(control / 'executions.log', 'a') as handle:
    handle.write(f'{stage} {item or "-"}\n')
  name = f'{stage}-{item or "-"}'
  if (control / f'hang-{name}').exists():
    (control / f'started-{name}').write_text(str(os.getpid()))
    while True:
      time.sleep(0.1)
  if (control / f'pool-{name}').exists():   # a forked worker pool, ended as Pool.__exit__ does: SIGTERM
    import multiprocessing                  # to a worker still alive (ARC: map, then __exit__)
    with multiprocessing.get_context('fork').Pool(2) as pool:
      pool.apply_async(time.sleep, (5,))
      time.sleep(0.2)
  if (control / f'crash-{name}').exists():
    os.abort()                         # dies by a signal, as a native crash would
  return (control / f'fail-{name}').exists()


@PIPELINE.stage(outputs=['taxa.tsv'], files=['source.taxa'], params=['source.snapshot'])
def source(ctx):
  """Pin the input snapshot."""
  _control('source')
  ctx.out('taxa.tsv').write_text(Path(ctx.param('source.taxa')).read_text())


@PIPELINE.resolver('source.snapshot')
def newest_snapshot(value, config):
  readable = ['snap_20261115', 'snap_20261129']
  if value == 'auto':
    return readable[-1]
  if value not in readable:
    from arborist.plan import PlanError
    raise PlanError(f'snapshot {value} is not readable; readable: {", ".join(readable)}')
  return value


@PIPELINE.stage(inputs=['source'], outputs=['species.txt'])
def organism(ctx):
  """Active species from the snapshot."""
  _control('organism')
  ids = [line.split('\t')[0] for line in ctx.input('source', 'taxa.tsv').read_text().splitlines()[1:]]
  ctx.out('species.txt').write_text('\n'.join(ids) + '\n')


@PIPELINE.fan_out('species', stage='organism')
def species_ids(path):
  return (path / 'species.txt').read_text().split()


def _skipped(path):
  if 'SKIPPED' in (path / 'proteome.fasta').read_text():
    return 'a fetch was skipped'


@PIPELINE.stage(inputs=['source'], outputs=['proteome.fasta'], per='species', mem_gb=1, retry=_skipped)
def proteome(ctx):
  """Pick a proteome per species (a file skip-proteome-<item> makes it skip a fetch)."""
  if _control('proteome', ctx.item):
    ctx.out('proteome.fasta').write_text('>partial')
    raise RuntimeError(f'UniProt said no for {ctx.item}')
  skipped = (Path(os.environ['TOY_CONTROL']) / f'skip-proteome-{ctx.item}').exists()
  ctx.out('proteome.fasta').write_text(f'>P{ctx.item}\nMKV{ctx.item}\n' + ('SKIPPED\n' if skipped else ''))


@PIPELINE.stage(inputs=['proteome', 'organism'], outputs=['assignments.tsv'], per='species', mem_gb=1)
def assign(ctx):
  """Assign peptides for one species."""
  _control('assign', ctx.item)
  fasta = ctx.input('proteome', 'proteome.fasta').read_text()
  ctx.out('assignments.tsv').write_text(f'species\tproteins\n{ctx.item}\t{fasta.count(">")}\n')


@PIPELINE.stage(inputs=['assign'], outputs=['all.tsv', 'metrics.tsv'], metrics=True)
def combine(ctx):
  """Combine species and emit metrics."""
  _control('combine')
  rows, metrics = ['species\tproteins'], []
  for item, path in sorted(ctx.each('assign').items()):
    value = (path / 'assignments.tsv').read_text().splitlines()[1].split('\t')[1]
    rows.append(f'{item}\t{value}')
    metrics.append((item, 'proteins', value))
  ctx.out('all.tsv').write_text('\n'.join(rows) + '\n')
  total = sum(float(v) for _, _, v in metrics)
  write_metrics(ctx.out('metrics.tsv'), metrics + [(TOTAL, 'proteins', total)])


@PIPELINE.stage(inputs=['source'], outputs=['slices'], split='species', secrets=['source.token'])
def slices(ctx):
  """One directory per species, like per-species peptide slices."""
  _control('slices')
  assert Path(ctx.param('source.token')).name     # a secret is readable, never keyed
  out = ctx.out('slices')
  for line in ctx.input('source', 'taxa.tsv').read_text().splitlines()[1:]:
    species, name = line.split('\t')
    (out / species).mkdir(parents=True)
    (out / species / 'name.txt').write_text(name + '\n')


@PIPELINE.stage(inputs=['slices'], hints=['organism'], outputs=['label.txt'], per='species')
def annot(ctx):
  """Keyed on its own species slice only; reads organism as a hint."""
  _control('annot', ctx.item)
  name = ctx.input('slices', 'name.txt').read_text().strip()
  assert ctx.item in ctx.input('organism', 'species.txt').read_text().split()
  ctx.out('label.txt').write_text(f'{ctx.item}: {name}\n')


@PIPELINE.stage(inputs=['source'], outputs=['x.txt'])
def sneaky(ctx):
  """Reads organism without declaring it."""
  ctx.input('organism')
  ctx.out('x.txt').write_text('never')


PIPELINE.target('weekly', ['combine'])
PIPELINE.metric('proteins', 'Proteins assigned')


@PIPELINE.on_publish('combine')
def delta(new_dir, previous_dir):
  """Lines of all.tsv that were not live before (like epitope-mappings_new.tsv)."""
  new = (new_dir / 'all.tsv').read_text().splitlines()
  old = set((previous_dir / 'all.tsv').read_text().splitlines()) if previous_dir else set()
  (new_dir / 'new.tsv').write_text(''.join(line + '\n' for line in new if line not in old))


@PIPELINE.gate
def gate(current, baseline, config):
  if baseline is None:
    return 'GREEN', ['baseline established: nothing to compare with']
  now, prev = current.get(('TOTAL', 'proteins'), 0), baseline.get(('TOTAL', 'proteins'), 0)
  if prev and abs(now - prev) / prev >= 0.10:
    return 'RED', [f'TOTAL proteins {prev:g} -> {now:g}']
  return 'GREEN', []


PIPELINE.compare('all.tsv', 'new.tsv', unordered=('all.tsv',))
