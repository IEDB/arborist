"""Port of Makefile section 1 (`make iedb`): IEDB tables -> peptide/source tables.

Same SQL files (src/iedb/*.sql) and the same structure mapping
(src/util/map_structure_ids.py), run on a private SQLite file instead of the
Nanobot database. Column types and NULL handling come from src/iedb/column.tsv
and datatype.tsv, as Nanobot's would, so SQL results sort the same way.
Output formatting follows src/util/sqlite2tsv (sqlite tabs mode, then qsv's
CSV round trip with 'NULL' removed).
"""

import csv
import gzip
import importlib.util
import io
import sqlite3

from . import PIPELINE
from .common import SRC, gunzip_to

TABLES = ('epitope', 'object', 'source')


def _sqlite_types():
  """{(table, column): (sqlite type, nulltype)} from src/iedb/column.tsv + datatype.tsv."""
  with open(SRC / 'iedb' / 'datatype.tsv', newline='') as handle:
    datatypes = {r['datatype']: r for r in csv.DictReader(handle, delimiter='\t')}

  def sql_type(name):
    while name:
      row = datatypes.get(name)
      if row is None:
        return 'TEXT'
      if row.get('SQLite type') and row['SQLite type'] != 'NULL':
        return row['SQLite type']
      name = row.get('parent')
    return 'TEXT'

  with open(SRC / 'iedb' / 'column.tsv', newline='') as handle:
    return {(r['table'], r['column']): (sql_type(r['datatype']), r['nulltype'])
            for r in csv.DictReader(handle, delimiter='\t')}


def _load(db, table, path, types):
  with gzip.open(path, 'rt', newline='', encoding='utf-8') as handle:
    reader = csv.reader(handle, delimiter='\t')
    header = next(reader)
    cols = ', '.join(f'"{c}" {types.get((table, c), ("TEXT", ""))[0]}' for c in header)
    db.execute(f'CREATE TABLE "{table}" ({cols})')
    marks = ','.join('?' * len(header))
    empty_is_null = [types.get((table, c), ('', ''))[1] == 'empty' for c in header]
    db.executemany(f'INSERT INTO "{table}" VALUES ({marks})', (
      [None if (null and value == '') else value for value, null in zip(row, empty_is_null)]
      for row in reader))


def _sqlite2tsv(db, sql, path):
  """What `sqlite3 -tabs -header | qsv replace NULL ''` writes."""
  cursor = db.execute(sql)
  header = [d[0] for d in cursor.description]
  raw = io.StringIO()
  raw.write('\t'.join(header) + '\n')
  for row in cursor:
    raw.write('\t'.join('' if v is None else str(v) for v in row) + '\n')
  raw.seek(0)
  with open(path, 'w', newline='') as out:
    writer = csv.writer(out, delimiter='\t', lineterminator='\n')
    for fields in csv.reader(raw, delimiter='\t'):
      writer.writerow([f.replace('NULL', '') for f in fields])


def _cut(src_gz, dest, columns=(0, 1, 12, 14, 24)):
  """`zcat structure.tsv.gz | cut -f1,2,13,15,25`, on bytes as cut does: the IEDB
  structure table is not all UTF-8 (dev, iedb_query_20261129: a 0xe7 byte), and the
  columns that are cut away must not matter."""
  with gzip.open(src_gz, 'rb') as fin, open(dest, 'wb') as fout:
    for line in fin:
      fields = line.rstrip(b'\n').split(b'\t')
      fout.write(b'\t'.join(fields[i] for i in columns if i < len(fields)) + b'\n')


def _map_structure_ids():
  spec = importlib.util.spec_from_file_location('map_structure_ids', SRC / 'util' / 'map_structure_ids.py')
  module = importlib.util.module_from_spec(spec)
  spec.loader.exec_module(module)
  return module.map_structure_ids


@PIPELINE.stage(inputs=['iedb'], code=['src/iedb/*.sql', 'src/iedb/column.tsv', 'src/iedb/datatype.tsv',
                                       'src/util/map_structure_ids.py', 'src/organism/peptide-count.sql'],
                outputs=['peptide.tsv', 'peptide_source.tsv', 'structure.tsv', 'iedb_taxa.tsv',
                         'ncbi_include.tsv', 'peptide-count.tsv'], mem_gb=4)
def iedb_tables(ctx):
  """Peptides, sources and structure ids from the IEDB tables (was: make iedb)."""
  tables = ctx.input('iedb', 'tables')
  types = _sqlite_types()
  db = sqlite3.connect(ctx.scratch() / 'iedb.db')
  for name in TABLES:
    print(f'loading {name}', flush=True)
    _load(db, name, tables / f'{name}.tsv.gz', types)
  db.commit()

  peptide = ctx.out('peptide.tsv')
  _sqlite2tsv(db, (SRC / 'iedb' / 'peptide.sql').read_text(), peptide)
  _sqlite2tsv(db, (SRC / 'iedb' / 'peptide_source.sql').read_text(), ctx.out('peptide_source.tsv'))

  # The Makefile loads peptide.tsv into the peptide table before map_structure_ids
  # rewrites it, so organism counts come from the unmapped rows. Kept as is.
  with open(peptide, newline='') as handle:
    reader = csv.reader(handle, delimiter='\t')
    header = next(reader)
    cols = ', '.join(f'"{c}" {types.get(("peptide", c), ("TEXT", ""))[0]}' for c in header)
    db.execute(f'CREATE TABLE peptide ({cols})')
    db.executemany(f'INSERT INTO peptide VALUES ({",".join("?" * len(header))})', reader)
  _sqlite2tsv(db, (SRC / 'organism' / 'peptide-count.sql').read_text(), ctx.out('peptide-count.tsv'))
  db.close()

  _cut(tables / 'structure.tsv.gz', ctx.out('structure.tsv'))
  mapped = _map_structure_ids()(ctx.out('structure.tsv'), peptide)
  mapped.write_csv(peptide, separator='\t')

  gunzip_to(tables / 'iedb_taxa.tsv.gz', ctx.out('iedb_taxa.tsv'))
  gunzip_to(tables / 'ncbi_include.tsv.gz', ctx.out('ncbi_include.tsv'))
