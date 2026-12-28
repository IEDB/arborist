"""Per-species slices of the IEDB peptide and source tables (one job, one directory per species).

assign used to read the whole peptide table and filter it for each species;
here it is filtered once. Slices are Parquet so dtypes are exactly those of
the full-table read (a TSV round trip of a slice could infer other dtypes).
Because this stage is `split`, each species' assign job is keyed on its own
slice: a species whose peptides and sources did not change keeps its key.
"""

import json

from . import PIPELINE


@PIPELINE.stage(inputs=['organism', 'iedb_tables'], split='species', outputs=['species'], mem_gb=8,
                code=['src/protein/protein_tree/data_fetch.py'])
def species_data(ctx):
  """Peptides and sources per active species."""
  import polars as pl
  from protein_tree.data_fetch import DataFetcher

  # DataFetcher's own loaders, so the tables are read exactly as assign.py reads them: Source
  # Accession trimmed on both tables, and a padded source whose trimmed accession exists
  # unpadded dropped (hotfix 051c402, prod weekly 2026-12-27: IEDB source ' A4TIF8').
  build = ctx.scratch() / 'build'
  (build / 'iedb').mkdir(parents=True)
  for name in ('peptide.tsv', 'peptide_source.tsv'):
    (build / 'iedb' / name).symlink_to(ctx.input('iedb_tables', name))
  fetcher = DataFetcher(build)
  all_peptides = fetcher.get_all_peptides()
  all_sources = fetcher.get_all_sources()
  active = pl.read_csv(ctx.input('organism', 'active-species.tsv'), separator='\t')
  out = ctx.out('species')
  for row in active.rows(named=True):
    species_dir = out / str(row['Species ID'])
    species_dir.mkdir(parents=True)
    taxa = [int(t) for t in str(row['Active Taxa']).split(', ')]
    peptides = fetcher.get_peptides_for_species(all_peptides, taxa)
    sources = fetcher.get_sources_for_species(all_sources, peptides['Source Accession'].to_list())
    peptides.write_parquet(species_dir / 'peptides.parquet')
    sources.write_parquet(species_dir / 'sources.parquet')
    (species_dir / 'species.json').write_text(json.dumps({
      'id': row['Species ID'], 'label': row['Species Label'], 'group': row['Group'], 'taxa': taxa,
    }, sort_keys=True) + '\n')
