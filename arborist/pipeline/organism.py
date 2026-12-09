"""James's organism tree (src/organism/*.py), wrapped as a declared black box.

The scripts run unchanged, with the same arguments as the Makefile's
`make organism` recipes, against a private SQLite file that becomes this
stage's output. Only the piping changed: inputs come from the iedb_tables and
taxdmp artifacts instead of build/ paths, and qsv sort is done in Python.
"""

import csv
import shutil
import sqlite3

from . import PIPELINE
from .common import SRC, ldtab, python, sort_tsv, tool, run

ORGANISM_CODE = ['src/organism/*.py', 'src/organism/organism_core.tsv', 'src/organism/predicates.ttl',
                 'src/arborist/prefix.tsv']


def _index(db_path, table):
  db = sqlite3.connect(db_path)
  for column in ('subject', 'predicate', 'object'):
    db.execute(f'CREATE INDEX idx_{table}_{column} ON {table}({column})')
  db.execute(f'ANALYZE {table}')
  db.commit()
  db.close()


@PIPELINE.stage(inputs=['iedb_tables', 'taxdmp'], code=ORGANISM_CODE,
                outputs=['active-species.tsv', 'organism-tree.tsv', 'organism.db'], mem_gb=6)
def organism(ctx):
  """Organism and subspecies trees, and the active species list (James's scripts)."""
  iedb = ctx.input('iedb_tables')
  work = ctx.scratch()
  db = work / 'organism.db'
  peptide_count = iedb / 'peptide-count.tsv'

  python('organism/ncbitaxon2ldtab.py', ctx.input('taxdmp', 'taxdmp.zip'), db)
  _index(db, 'ncbitaxon')

  tree = work / 'organism-tree.tsv'
  python('organism/assign_species.py', db, SRC / 'organism' / 'organism_core.tsv',
         iedb / 'ncbi_include.tsv', iedb / 'iedb_taxa.tsv', peptide_count, tree)
  sort_tsv(tree)
  python('organism/build_organism_tree.py', db, tree)
  python('organism/build_subspecies_tree.py', db)
  python('organism/get_active_species.py', db, peptide_count, ctx.out('active-species.tsv'))

  # ldtab export (organism_owl) expands CURIEs from a prefix table, as Nanobot's database had.
  con = sqlite3.connect(db)
  con.execute('CREATE TABLE IF NOT EXISTS prefix (prefix TEXT PRIMARY KEY, base TEXT NOT NULL)')
  with open(SRC / 'arborist' / 'prefix.tsv', newline='') as handle:
    con.executemany('INSERT OR REPLACE INTO prefix VALUES (?, ?)',
                    ((r['prefix'], r['base']) for r in csv.DictReader(handle, delimiter='\t')))
  con.commit()
  con.close()

  shutil.move(tree, ctx.out('organism-tree.tsv'))
  shutil.move(db, ctx.out('organism.db'))


@PIPELINE.fan_out('species', stage='organism')
def active_species(path):
  with open(path / 'active-species.tsv', newline='') as handle:
    return [row['Species ID'] for row in csv.DictReader(handle, delimiter='\t')]


@PIPELINE.stage(inputs=['organism'], code=ORGANISM_CODE,
                outputs=['organism-tree.owl', 'subspecies-tree.owl'], mem_gb=4)
def organism_owl(ctx):
  """organism-tree.owl and subspecies-tree.owl (ldtab export + ROBOT, as the Makefile)."""
  work = ctx.scratch()
  db = work / 'organism.db'
  db.symlink_to(ctx.input('organism', 'organism.db'))      # read-only use; no copy of a large file
  for name in ('organism', 'subspecies'):
    ttl = work / f'{name}-tree.ttl'
    ldtab('export', db, '--table', f'{name}_tree', ttl, cwd=work)
    run([tool('robot'), 'merge', '--input', ttl, '--input', SRC / 'organism' / 'predicates.ttl',
         'annotate', '--ontology-iri', f'https://ontology.iedb.org/ontology/{name}-tree.owl',
         '--output', ctx.out(f'{name}-tree.owl')])
