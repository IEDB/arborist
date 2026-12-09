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

  fetcher = DataFetcher()
  all_peptides = pl.read_csv(ctx.input('iedb_tables', 'peptide.tsv'), separator='\t')
  all_sources = pl.read_csv(ctx.input('iedb_tables', 'peptide_source.tsv'), separator='\t')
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
