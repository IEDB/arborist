"""What consumers get, the run's metrics, and the gate.

export:  the files the IEDB backend pulls from /proteins/latest and
         /organisms/latest, under those names, checked against the contract
         that tests/test_protein_output.py asserted after `make leidos`.
metrics: stats.compute_week_stats, unchanged, written as the run's metrics.
gate:    alert.py's thresholds and rules, unchanged, applied to this run vs
         its baseline run instead of two columns of the mutable stats sheet.
publish: epitope-mappings_new.tsv is derived against what was live before,
         as generate_new_mappings.py did against build/proteins/previous.
"""

import shutil

from arborist.metrics import write_metrics

from . import PIPELINE

PROTEIN_FILES = {
  'disease-tree.owl': 'disease', 'molecule-tree.owl': 'molecule', 'molecule-tree-with-gene.owl': 'molecule',
  'parent-proteins.tsv': 'mappings', 'source-parents.tsv': 'mappings', 'epitope-mappings.tsv': 'mappings',
}
SOURCE_PARENT_COLUMNS = [
  'Source ID', 'Accession', 'Database', 'Name', 'Aliases', 'Synonyms', 'Taxon ID', 'Taxon Name',
  'Species ID', 'Species Label', 'Proteome ID', 'Proteome Label', 'Protein Strategy', 'Parent IRI',
  'Parent Protein Database', 'Parent Protein Accession', 'Parent Sequence Length', 'Sequence',
  'Parent Protein Gene',
]
PARENT_PROTEIN_COLUMNS = ['Accession', 'Database', 'Name', 'Title', 'Proteome ID', 'Proteome Label', 'Sequence']


def check_contract(proteins):
  """The consumer contract (was tests/test_protein_output.py, run by `make leidos`)."""
  import polars as pl
  problems = []
  sp = pl.read_csv(proteins / 'source-parents.tsv', separator='\t')
  if sp.columns != SOURCE_PARENT_COLUMNS:
    problems.append(f'source-parents.tsv columns {sp.columns}')
  if sp['Source ID'].n_unique() != sp.height:
    problems.append('source-parents.tsv: Source ID not unique')
  pp = pl.read_csv(proteins / 'parent-proteins.tsv', separator='\t')
  if pp.columns != PARENT_PROTEIN_COLUMNS:
    problems.append(f'parent-proteins.tsv columns {pp.columns}')
  if pp['Accession'].n_unique() != pp.height:
    problems.append('parent-proteins.tsv: Accession not unique')
  em = pl.read_csv(proteins / 'epitope-mappings.tsv', separator='\t')
  if em['epitope_id'].null_count():
    problems.append('epitope-mappings.tsv: empty epitope_id')
  if problems:
    raise ValueError('consumer contract broken: ' + '; '.join(problems))


@PIPELINE.stage(inputs=['mappings', 'molecule', 'disease', 'organism_owl'], outputs=['proteins', 'organisms'])
def export(ctx):
  """The consumer files: proteins/ and organisms/ exactly as /proteins/latest and /organisms/latest."""
  proteins, organisms = ctx.out('proteins'), ctx.out('organisms')
  proteins.mkdir()
  organisms.mkdir()
  for name, stage in PROTEIN_FILES.items():
    shutil.copyfile(ctx.input(stage, name), proteins / name)
  shutil.copyfile(ctx.input('organism_owl', 'subspecies-tree.owl'), organisms / 'subspecies-tree.owl')
  check_contract(proteins)


@PIPELINE.on_publish('export')
def epitope_mappings_new(new_dir, previous_dir):
  """epitope-mappings_new.tsv: rows whose epitope_id was not live before (empty file on first publish)."""
  import polars as pl
  target = new_dir / 'proteins' / 'epitope-mappings_new.tsv'
  previous = previous_dir / 'proteins' / 'epitope-mappings.tsv' if previous_dir else None
  if previous is None or not previous.exists():
    target.write_text('')                     # make leidos: "No previous build files." + touch
    return
  latest = pl.read_csv(new_dir / 'proteins' / 'epitope-mappings.tsv', separator='\t')
  before = pl.read_csv(previous, separator='\t')
  latest.join(before, on='epitope_id', how='anti').write_csv(target, separator='\t')


@PIPELINE.stage(inputs=['combine'], outputs=['metrics.tsv'], metrics=True,
                code=['src/protein/protein_tree/stats.py'], mem_gb=6)
def metrics(ctx):
  """Per-species and TOTAL assignment metrics (stats.compute_week_stats)."""
  import polars as pl
  from protein_tree.stats import compute_week_stats

  assignments = pl.read_csv(ctx.input('combine', 'all-peptide-assignments.tsv'), separator='\t',
                            infer_schema_length=0)
  long = compute_week_stats(assignments)
  write_metrics(ctx.out('metrics.tsv'), long.select('Species ID', 'Metric', 'value').iter_rows())


for name, label in (('epitopes_total', 'Epitopes'), ('epitopes_assigned', 'Epitopes assigned'),
                    ('epitopes_located_exact', 'Epitopes located exactly'),
                    ('source_antigens_total', 'Source antigens'),
                    ('source_antigens_assigned', 'Source antigens assigned')):
  PIPELINE.metric(name, label)


@PIPELINE.gate
def gate(current, baseline, config):
  """alert.py's grading: TOTAL changes by YELLOW/ORANGE/RED thresholds, the located/assigned
  ratio, missing metrics, and per-species drops; thresholds overridable under [gate]."""
  import polars as pl
  from protein_tree import alert

  if baseline is None:
    return 'GREEN', ['baseline established: no earlier comparable run']
  overrides = {k.split('.', 1)[1]: v for k, v in config.params.items() if k.startswith('gate.')}
  thresholds = alert.Thresholds(**overrides)
  keys = sorted(set(current) | set(baseline))
  sheet = pl.DataFrame({
    'Species ID': [s for s, _ in keys], 'Species Name': [''] * len(keys), 'Metric': [m for _, m in keys],
    'a-baseline': [str(int(baseline[k])) if k in baseline else '' for k in keys],
    'b-this-run': [str(int(current[k])) if k in current else '' for k in keys],
  })
  weeks = ['a-baseline', 'b-this-run']
  findings, _ = alert.compute_findings(sheet, thresholds, include_total=False)
  findings += alert.compute_overview_findings(sheet, weeks, thresholds)
  status = alert.overall_status(findings)
  level = {alert.STATUS_GREEN: 'GREEN', alert.STATUS_WARNING: 'YELLOW',
           alert.STATUS_ORANGE: 'ORANGE', alert.STATUS_CRITICAL: 'RED'}[status]
  ranked = sorted(findings, key=lambda f: alert.ESCALATED.index(f['severity'])
                  if f['severity'] in alert.ESCALATED else -1, reverse=True)
  return level, [alert.format_finding(f) for f in ranked if f['severity'] != alert.SEVERITY_INFO]
