"""Peptide and source assignment per species: assign.AssignmentHandler, called unchanged.

The module expects a build/ tree; this adapter builds a private one per job:
build/arborist/ holds the curated inputs, build/species/<id>/ holds symlinks
to this species' proteome artifact (read-only) and receives assign's own
files. The species' peptides and sources come from its species_data slice,
so the job is keyed on that slice, its proteome and the curated inputs only.
"""

import json
import shutil

from . import PIPELINE

RESULT_FILES = ('peptide-assignments.tsv', 'source-data.tsv')


@PIPELINE.stage(inputs=['proteome', 'species_data', 'protein_inputs'], per='species', outputs=['result'],
                code=['src/protein/protein_tree/assign.py', 'src/protein/protein_tree/*.py'],
                threads=8, mem_gb=8)
def assign(ctx):
  """Assign source antigens and epitopes to parent proteins for one species."""
  import polars as pl
  from protein_tree import assign as module

  build = ctx.scratch() / 'build'
  arborist = build / 'arborist'
  arborist.mkdir(parents=True)
  for name in ('allergens.tsv', 'allergen-species-map.json', 'manual-parents.tsv', 'manual-synonyms.tsv'):
    shutil.copyfile(ctx.input('protein_inputs', name), arborist / name)
  species_dir = build / 'species' / ctx.item
  species_dir.mkdir(parents=True)
  for path in ctx.input('proteome', 'species').iterdir():
    (species_dir / path.name).symlink_to(path)

  out = ctx.out('result')
  out.mkdir()
  fasta = species_dir / 'proteome.fasta'
  if not fasta.exists() or fasta.stat().st_size == 0:
    print('Proteome is empty, skipping.', flush=True)       # same message and outcome as assign.check_for_skips
    return

  meta = json.loads(ctx.input('species_data', 'species.json').read_text())
  peptides = pl.read_parquet(ctx.input('species_data', 'peptides.parquet'))
  sources = pl.read_parquet(ctx.input('species_data', 'sources.parquet'))
  sources = sources.with_columns(pl.col('Sequence').str.len_chars().alias('Length'))
  module.build_path = build
  print(f'Assigning peptides for {meta["label"]} (ID: {ctx.item})', flush=True)
  handler = module.AssignmentHandler(int(ctx.item), meta['label'], meta['group'], peptides, sources, ctx.threads)
  handler.process_species()
  handler.cleanup_files()
  for name in RESULT_FILES:
    if (species_dir / name).exists():
      shutil.copyfile(species_dir / name, out / name)
