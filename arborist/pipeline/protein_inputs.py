"""Curated protein-tree inputs and the IUIS allergen table (was: Makefile section 5 head).

allergens.csv comes from allergen.org (network) unless allergens.file names a
local copy; csv2tsv.py and allergen_species_map.py run unchanged in a private
build/arborist directory, as they expect.
"""

import importlib.util
import shutil
import urllib.request

from . import PIPELINE
from .common import SRC

ALLERGEN_URL = 'http://www.allergen.org/csv.php?table=joint'


def _module(path, name):
  spec = importlib.util.spec_from_file_location(name, path)
  module = importlib.util.module_from_spec(spec)
  spec.loader.exec_module(module)
  return module


@PIPELINE.stage(inputs=['organism'], files=['allergens.file'],
                code=['src/util/csv2tsv.py', 'src/protein/protein_tree/allergen_species_map.py',
                      'src/protein/data/manual-parents.tsv', 'src/protein/data/manual-synonyms.tsv'],
                outputs=['allergens.tsv', 'allergen-species-map.json', 'manual-parents.tsv', 'manual-synonyms.tsv'])
def protein_inputs(ctx):
  """Allergens mapped to species, manual parents and synonyms."""
  build = ctx.scratch() / 'build'
  arborist = build / 'arborist'
  arborist.mkdir(parents=True)
  csv_path = arborist / 'allergens.csv'
  local = ctx.param('allergens.file')
  if local:
    shutil.copyfile(local, csv_path)
  else:
    print(f'downloading {ALLERGEN_URL}', flush=True)
    with urllib.request.urlopen(ALLERGEN_URL, timeout=120) as response, open(csv_path, 'wb') as handle:
      shutil.copyfileobj(response, handle)
  shutil.copyfile(ctx.input('organism', 'active-species.tsv'), arborist / 'active-species.tsv')
  _module(SRC / 'util' / 'csv2tsv.py', 'csv2tsv').convert(csv_path, arborist / 'allergens.tsv')
  _module(SRC / 'protein' / 'protein_tree' / 'allergen_species_map.py', 'allergen_species_map').main(build)
  shutil.copyfile(arborist / 'allergens.tsv', ctx.out('allergens.tsv'))
  shutil.copyfile(arborist / 'allergen-species-map.json', ctx.out('allergen-species-map.json'))
  shutil.copyfile(SRC / 'protein' / 'data' / 'manual-parents.tsv', ctx.out('manual-parents.tsv'))
  shutil.copyfile(SRC / 'protein' / 'data' / 'manual-synonyms.tsv', ctx.out('manual-synonyms.tsv'))
