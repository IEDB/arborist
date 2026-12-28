"""Protein tree: port of build.py's __main__ (I/O only); build_tree itself is called unchanged.

The Makefile ran build.py against the shared Nanobot database (organism_tree
in, protein_tree_old/new out), indexed the new tables, exported them with
ldtab and converted with ROBOT. Same steps here, on a private database that
holds only the prefix table and the two protein-tree tables.
"""

import csv
import sqlite3

from . import PIPELINE
from .common import SRC, ldtab, run, tool

ORGANISM_TREE_SQL = '''
  SELECT
    assertion,
    retraction,
    'iedb-taxon:protein_tree' AS graph,
    REPLACE(REPLACE(subject, 'iedb-taxon:', 'iedb-protein:'), 'NCBITaxon:', 'iedb-protein:') AS subject,
    predicate,
    REPLACE(REPLACE(object, 'iedb-taxon:', 'iedb-protein:'), 'NCBITaxon:', 'iedb-protein:') AS object,
    datatype,
    annotation
  FROM organism_tree
  WHERE subject NOT IN ('NCBITaxon:1', 'NCBITaxon:28384', 'OBI:0100026')'''

NEEDED_COLUMNS = [
  'Source Accession', 'Assigned Protein ID', 'ARC Assignment', 'Species Taxon ID',
  'Species Name', 'Source Assigned Gene', 'Assigned Protein Name',
  'Assigned Protein Fragments', 'Assigned Protein Length',
  'Assigned Protein Review Status', 'Assigned Protein Synonyms',
]


@PIPELINE.stage(inputs=['combine', 'organism'], code=['src/protein/protein_tree/build.py', 'src/arborist/prefix.tsv'],
                outputs=['protein-tree.owl', 'protein-tree-with-gene.owl'], mem_gb=8)
def protein_tree(ctx):
  """protein-tree.owl and protein-tree-with-gene.owl from the assignments and the organism tree."""
  import polars as pl
  from protein_tree import build

  combined = ctx.input('combine')
  assignments = pl.scan_csv(
    combined / 'all-peptide-assignments.tsv', separator='\t',
    schema_overrides={'Species Taxon ID': pl.Float64},
  ).select(NEEDED_COLUMNS).with_columns(pl.col('Species Taxon ID').cast(pl.Int64)).collect()
  source_data = pl.read_csv(combined / 'all-source-data.tsv', separator='\t')
  assignments = assignments.join(source_data, how='left', on='Source Accession', coalesce=True)

  uri = f'file:{ctx.input("organism", "organism.db")}?mode=ro'
  with sqlite3.connect(uri, uri=True) as connection:
    tree_base = pl.read_database(ORGANISM_TREE_SQL, connection=connection, infer_schema_length=None)

  # The rest of build.py's __main__, unchanged.
  lower_subjects = tree_base.filter(pl.col('object').is_in(['lower', '']))['subject'].to_list()
  tree_base = tree_base.filter(~pl.col('subject').is_in(lower_subjects))
  tree_base = tree_base.with_columns(
    pl.when(pl.col('subject').str.starts_with('iedb-protein:'), pl.col('predicate') == 'rdfs:label')
    .then(pl.col('object') + pl.lit(' protein')).otherwise(pl.col('object')).alias('object'))
  tree_base = pl.concat([tree_base, pl.DataFrame(build.owl_class('PR:000000001', 'protein', 'BFO:0000040'))])
  tree_base = tree_base.with_columns(
    pl.when((pl.col('object') == 'iedb-protein:1') | (pl.col('object') == 'iedb-protein:28384') |
            (pl.col('object') == 'OBI:0100026'))
    .then(pl.lit('PR:000000001')).otherwise(pl.col('object')).alias('object'))
  protein_tree = build.build_tree(tree_base, assignments)
  protein_tree_w_gene = build.build_tree(tree_base, assignments, gene_layer=True)

  work = ctx.scratch()
  db = work / 'protein.db'
  con = sqlite3.connect(db)
  con.execute('CREATE TABLE prefix (prefix TEXT PRIMARY KEY, base TEXT NOT NULL)')
  with open(SRC / 'arborist' / 'prefix.tsv', newline='') as handle:
    con.executemany('INSERT INTO prefix VALUES (?, ?)',
                    ((r['prefix'], r['base']) for r in csv.DictReader(handle, delimiter='\t')))
  con.commit()
  con.close()
  protein_tree.write_database('protein_tree_old', connection=f'sqlite:///{db}', if_table_exists='replace')
  protein_tree_w_gene.write_database('protein_tree_new', connection=f'sqlite:///{db}', if_table_exists='replace')
  con = sqlite3.connect(db)
  for table in ('protein_tree_old', 'protein_tree_new'):
    for column in ('subject', 'predicate', 'object'):
      con.execute(f'CREATE INDEX idx_{table}_{column} ON {table}({column})')
    con.execute(f'ANALYZE {table}')
  con.commit()
  con.close()

  for table, name in (('protein_tree_old', 'protein-tree'), ('protein_tree_new', 'protein-tree-with-gene')):
    ttl = work / f'{name}.ttl'
    ldtab('export', db, ttl, '--table', table, cwd=work)
    run([tool('robot'), 'convert', '-i', ttl, '-o', ctx.out(f'{name}.owl')])
