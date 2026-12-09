"""Molecule and disease trees (James's ROBOT recipes), wrapped.

Both put a date in their version IRI. The Makefile used `date` at build time;
here the date is a parameter (`ontology.version_date`, "auto" = today, fixed at
plan time and recorded in the run manifest), so a run can be reproduced.
"""

import csv
import datetime
import shutil
import sqlite3

from . import PIPELINE
from .common import REPO, SRC, ldtab, run, tool

ROBOT_PREFIX = 'ONTIE: https://ontology.iedb.org/ontology/ONTIE_'


@PIPELINE.resolver('ontology.version_date')
def version_date(value, config):
  return datetime.date.today().isoformat() if value == 'auto' else str(value)


@PIPELINE.stage(inputs=['protein_tree'], files=['molecule.nonpeptide'], params=['ontology.version_date'],
                outputs=['molecule-tree.owl', 'molecule-tree-with-gene.owl'], mem_gb=6)
def molecule(ctx):
  """Non-peptidic tree merged with the protein tree (with and without the gene layer)."""
  date = ctx.param('ontology.version_date')
  for protein, name in (('protein-tree.owl', 'molecule-tree'), ('protein-tree-with-gene.owl', 'molecule-tree-with-gene')):
    run([tool('robot'), 'remove', '--input', ctx.param('molecule.nonpeptide'), '--term', 'BFO:0000023',
         '--select', 'self descendants',
         'merge', '--input', ctx.input('protein_tree', protein),
         'annotate', '--ontology-iri', f'https://ontology.iedb.org/ontology/{name}.owl',
         '--version-iri', f'https://ontology.iedb.org/ontology/{date}/{name}.owl',
         '--output', ctx.out(f'{name}.owl')])


def _prefix_db(path):
  con = sqlite3.connect(path)
  con.execute('CREATE TABLE prefix (prefix TEXT PRIMARY KEY, base TEXT NOT NULL)')
  with open(SRC / 'arborist' / 'prefix.tsv', newline='') as handle:
    con.executemany('INSERT INTO prefix VALUES (?, ?)',
                    ((r['prefix'], r['base']) for r in csv.DictReader(handle, delimiter='\t')))
  con.commit()
  con.close()


@PIPELINE.stage(params=['ontology.version_date'], files=['disease.file'], code=['src/disease/*'],
                outputs=['disease-tree.owl', 'disease-tree.tsv'], mem_gb=6)
def disease(ctx):
  """Disease tree from DOID, ONTIE and the IEDB disease sheet (network), or a given disease-tree.owl."""
  work = ctx.scratch()
  local = ctx.param('disease.file')
  if local:
    shutil.copyfile(local, ctx.out('disease-tree.owl'))
  else:
    shutil.copytree(SRC / 'disease', work / 'disease')
    robot = f'java -jar {REPO / "bin" / "robot.jar"} --prefix "{ROBOT_PREFIX}"'
    run(['make', '-C', work / 'disease', 'clean', 'all', f'ROBOT={robot}',
         f'TODAY={ctx.param("ontology.version_date")}'])
    shutil.copyfile(work / 'disease' / 'build' / 'disease-tree.owl', ctx.out('disease-tree.owl'))
  db, owl, tsv = work / 'disease.db', work / 'disease-tree.owl', work / 'disease-tree.tsv'
  shutil.copyfile(ctx.out('disease-tree.owl'), owl)
  _prefix_db(db)
  ldtab('init', db, '--table', 'disease_tree', cwd=work)
  ldtab('import', db, owl, '--table', 'disease_tree', cwd=work)
  ldtab('export', db, tsv, '--table', 'disease_tree', cwd=work)
  shutil.copyfile(tsv, ctx.out('disease-tree.tsv'))
