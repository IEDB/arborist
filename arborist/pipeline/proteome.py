"""Proteome selection per species: select_proteome.ProteomeSelector, called unchanged.

A selection is identified by the UniProt release and the species, exactly as
today (`make weekly` never reselects; a release refresh does). So the key is
(uniprot.release, proteome.source, species, explicit version); the species row
and its peptides (used for the tiebreak) are read as hints and never rebuild a
selection by themselves. A new species gets its first selection automatically;
`arborist rerun proteome --species ID` reselects one on purpose.

proteome.source:
  "uniprot"  select from rest.uniprot.org (network)
  a path     import <path>/<species>/ as the selection (an existing build/species,
             a golden copy): no network, nothing recomputed
"""

import json
import shutil
from pathlib import Path

from . import PIPELINE

VERSION = 'select_proteome-2026-12-25'   # bump to force reselection of every species

# What a selection consists of. An imported build/species/<id>/ often holds more
# (old assignments, ARC caches, *mers indexes); only these files are taken, so none
# of that can leak downstream. The PEPMatch index is not part of a selection: it is
# derived from proteome.fasta, and assign builds it next to the FASTA it reads, so an
# index can never be stale, and the store does not keep the indexes, which are most of
# dev's 72.2 GB of selection files (measured 2026-12-25; 1.08 GB of 1.23 GB for 9606).
SELECTION_FILES = ('proteome.fasta', 'fragment-data.json', 'synonym-data.json',
                   'species-data.tsv', 'proteome-list.tsv', 'fetch-skipped.tsv')


@PIPELINE.stage(hints=['organism', 'species_data'], params=['uniprot.release', 'proteome.source'],
                per='species', outputs=['species'], version=VERSION, mem_gb=3)
def proteome(ctx):
  """Best proteome for one species (FASTA, k=5 index, fragments, synonyms, metadata)."""
  out = ctx.out('species')
  out.mkdir()
  source = ctx.param('proteome.source')
  if source != 'uniprot':
    imported = Path(source).expanduser() / ctx.item
    found = [name for name in SELECTION_FILES if (imported / name).is_file()]
    for name in found:
      shutil.copyfile(imported / name, out / name)
    print(f'imported {len(found)} selection files for {ctx.item} from {imported}', flush=True)
    return

  import polars as pl
  from protein_tree.select_proteome import ProteomeSelector

  meta = json.loads(ctx.input('species_data', 'species.json').read_text())
  peptides = pl.read_parquet(ctx.input('species_data', 'peptides.parquet'))
  build = ctx.scratch() / 'build'
  ProteomeSelector(int(ctx.item), meta['label'], meta['group'], peptides, build).select()
  for name in SELECTION_FILES:
    if (build / 'species' / ctx.item / name).is_file():
      shutil.copyfile(build / 'species' / ctx.item / name, out / name)
