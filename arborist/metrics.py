"""Metrics are a pipeline output: a long-format table per run.

A stage declared with metrics=True writes `metrics.tsv`:

  #arborist-metrics schema=1
  species	metric	value
  TOTAL	epitopes_assigned	2402180
  9606	epitopes_assigned	1201010

On commit the rows are loaded into the ledger's `metrics` table keyed by run,
which is what reports and the dashboard read. The schema version travels with
every row, so a changed metric definition never silently mixes with old ones.
"""

import csv
from pathlib import Path

SCHEMA_VERSION = 1
HEADER = ['species', 'metric', 'value']
TOTAL = 'TOTAL'


class MetricsError(Exception):
  pass


def write_metrics(path, rows, schema=SCHEMA_VERSION):
  """rows: iterable of (species, metric, value)."""
  path = Path(path)
  with open(path, 'w', newline='') as handle:
    handle.write(f'#arborist-metrics schema={schema}\n')
    writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
    writer.writerow(HEADER)
    for species, metric, value in rows:
      writer.writerow([species, metric, value])


def read_metrics(path):
  """(schema, [(species, metric, value), ...])"""
  path = Path(path)
  with open(path, newline='') as handle:
    first = handle.readline().strip()
    if not first.startswith('#arborist-metrics schema='):
      raise MetricsError(f'{path}: first line must be "#arborist-metrics schema=N", got {first!r}')
    schema = int(first.split('=', 1)[1])
    reader = csv.reader(handle, delimiter='\t')
    header = next(reader, None)
    if header != HEADER:
      raise MetricsError(f'{path}: header must be {HEADER}, got {header}')
    rows = []
    for line, row in enumerate(reader, start=3):
      if len(row) != 3:
        raise MetricsError(f'{path}:{line}: expected 3 columns, got {len(row)}')
      try:
        rows.append((row[0], row[1], float(row[2])))
      except ValueError:
        raise MetricsError(f'{path}:{line}: value {row[2]!r} is not a number')
  return schema, rows


def load_metrics_file(ledger, run_id, path):
  schema, rows = read_metrics(path)
  ledger.load_metrics(run_id, schema, rows)
  return len(rows)
