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

import csv
import json
import shutil
from collections import Counter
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


def _fetch_skipped(path):
  """As main's assign.check_for_proteome: a selection with a skipped UniProt fetch is
  redone on the next run (it once stayed until a new release or a manual rerun)."""
  if (path / 'species' / 'fetch-skipped.tsv').exists():
    return 'a UniProt fetch was skipped'


@PIPELINE.stage(hints=['organism', 'species_data'], params=['uniprot.release', 'proteome.source'],
                per='species', outputs=['species'], version=VERSION, mem_gb=3, retry=_fetch_skipped)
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


def _selections(paths):
  """{species: {upid, type, empty, skipped}} from proteome artifacts."""
  result = {}
  for item, path in paths.items():
    species = path / 'species'
    fasta, data = species / 'proteome.fasta', species / 'species-data.tsv'
    row = {}
    if data.is_file():
      with open(data, newline='') as handle:
        row = next(csv.DictReader(handle, delimiter='\t'), None) or {}
    result[item] = {'upid': row.get('Proteome ID', ''), 'type': row.get('Proteome Type', ''),
                    'empty': not fasta.is_file() or fasta.stat().st_size == 0,
                    'skipped': (species / 'fetch-skipped.tsv').is_file()}
  return result


@PIPELINE.section('Proteomes')
def proteome_section(artifacts, run_id, baseline_id):
  """Selections in this run, and what changed against the baseline run (design §5.4)."""
  now = _selections(artifacts(run_id, 'proteome'))
  if not now:
    return []
  selected = [s for s in now.values() if not s['empty']]
  lines = [f'{len(now):,} species: {len(selected):,} with a proteome, {len(now) - len(selected):,} empty, '
           f'{sum(s["skipped"] for s in now.values()):,} with skipped UniProt fetches']
  lines += [f'  {kind}: {n:,}' for kind, n in Counter(s['type'] or '(no type)' for s in selected).most_common()]
  before = _selections(artifacts(baseline_id, 'proteome')) if baseline_id else {}
  if before:
    both = now.keys() & before.keys()
    flips = sorted((i for i in both if now[i]['upid'] != before[i]['upid']), key=int)
    lost = sorted((i for i in both if now[i]['empty'] and not before[i]['empty']), key=int)
    lines.append(f'vs {baseline_id}: {len(flips):,} proteome changes, {len(lost):,} species lost their proteome, '
                 f'{len(now.keys() - before.keys()):,} new species, {len(before.keys() - now.keys()):,} gone')
    lines += [f'  {i}: {before[i]["upid"] or "-"} -> {now[i]["upid"] or "-"}' for i in flips[:20]]
    if lost:
      lines.append('  lost: ' + ', '.join(lost[:30]) + (' …' if len(lost) > 30 else ''))
  return lines
