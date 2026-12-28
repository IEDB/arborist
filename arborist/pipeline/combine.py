"""Port of assign.combine_data(): concatenate per-species results.

The original reads every species file into polars (all columns as strings)
and concatenates in memory, the largest remaining memory step of `make
protein` (report_37177). Here assignment and source rows are streamed line by
line: each species file was written by polars with the same columns, so its
data lines are already exactly what the combined write would produce.
Species order is numeric by species id, as before. species-data is small and
keeps the original polars logic, including its fix for older column layouts.
"""

from . import PIPELINE


def _stream(paths, dest):
  header = None
  with open(dest, 'w', newline='') as out:
    for path in paths:
      with open(path, newline='') as handle:
        first = handle.readline()
        if header is None:
          header = first
          out.write(first)
        elif first != header:
          raise ValueError(f'{path}: header differs from the first file\n  {first!r}\n  {header!r}')
        for line in handle:
          out.write(line)


@PIPELINE.stage(inputs=['assign', 'proteome'], mem_gb=4,
                outputs=['all-peptide-assignments.tsv', 'all-source-data.tsv', 'all-species-data.tsv'])
def combine(ctx):
  """All species' assignments, sources and proteome metadata in one table each."""
  import polars as pl

  assigned = ctx.each('assign')
  selected = ctx.each('proteome')
  order = sorted(set(assigned) | set(selected), key=int)
  _stream([assigned[s] / 'result' / 'peptide-assignments.tsv' for s in order
           if s in assigned and (assigned[s] / 'result' / 'peptide-assignments.tsv').exists()],
          ctx.out('all-peptide-assignments.tsv'))
  _stream([assigned[s] / 'result' / 'source-data.tsv' for s in order
           if s in assigned and (assigned[s] / 'result' / 'source-data.tsv').exists()],
          ctx.out('all-source-data.tsv'))

  species_data = pl.DataFrame()
  for s in order:
    path = selected.get(s)
    if path is None or not (path / 'species' / 'species-data.tsv').exists():
      continue
    frame = pl.read_csv(path / 'species' / 'species-data.tsv', separator='\t', infer_schema_length=0)
    try:
      species_data = pl.concat([species_data, frame])
    except Exception:          # same fallback as assign.combine_data
      frame = frame.with_columns(
        pl.lit(s).alias('Species ID'),
        pl.col('Species Name').cast(pl.String).alias('Proteome Label'),
      )
      species_data = pl.concat([species_data, frame])
  species_data.write_csv(ctx.out('all-species-data.tsv'), separator='\t')
