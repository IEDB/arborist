"""Pinned inputs: the IEDB snapshot, the NCBI taxdump and the UniProt release.

Each is identified by a parameter. Resolvers turn 'auto' into a concrete
value and refuse values that cannot work, at plan time, with the reason.

Network/DB paths (MySQL on web02, NCBI FTP, rest.uniprot.org) are only used
when no local copy is configured: iedb.dump, taxdmp.file and an explicit
uniprot.release let a run (and every test) work offline.
"""

import csv
import gzip
import os
import re
import shutil
import subprocess
import tempfile
import urllib.request
from pathlib import Path

from arborist.plan import PlanError

from . import PIPELINE

IEDB_TABLES = {
  'ncbi_include': 'SELECT ncbi_organism_id AS taxon_id FROM ncbi_organism_include '
                  'WHERE ncbi_organism_id < 10000000 ORDER BY taxon_id',
  'iedb_taxa': 'SELECT * FROM iedb_taxa_view ORDER BY iedb_id',
  **{t: f'SELECT * FROM {t} ORDER BY {t}_id' for t in ('epitope', 'source', 'object', 'structure')},
}
SNAPSHOT = re.compile(r'^iedb_query_\d{8}$')


# --- MySQL access (never prints the password; it travels in a 0600 option file) ------------
def _mysql(params, query, database=None, stdout=subprocess.PIPE):
  if not params.get('iedb.password_file'):
    raise OSError('iedb.password_file is not set (needed whenever iedb.dump is empty)')
  password = Path(params['iedb.password_file']).expanduser().read_text().strip()
  with tempfile.NamedTemporaryFile('w', suffix='.cnf', delete=False) as cnf:
    os.chmod(cnf.name, 0o600)
    cnf.write(f'[client]\npassword={password}\n')
  try:
    args = ['mysql', f'--defaults-extra-file={cnf.name}', '--default-character-set=utf8',
            f'--host={params["iedb.host"]}', f'--port={params["iedb.port"]}', f'--user={params["iedb.user"]}',
            '--skip-ssl', '--batch', '--quick', '--execute', query]
    if database:
      args.append(database)
    return subprocess.run(args, stdout=stdout, stderr=subprocess.PIPE, check=True,
                          text=stdout is subprocess.PIPE)
  finally:
    os.unlink(cnf.name)


def readable_snapshots(params):
  out = _mysql(params, "SHOW DATABASES LIKE 'iedb_query_%'").stdout
  return sorted(name for name in out.split() if SNAPSHOT.match(name))


def choose_snapshot(value, readable):
  """'auto' -> newest readable; an explicit name must be readable. Pure, for tests."""
  if not readable:
    raise PlanError('the IEDB user can read no iedb_query_YYYYMMDD database')
  if value == 'auto':
    return readable[-1]
  if value not in readable:
    raise PlanError(f'{value} is not readable by the IEDB user (no grant, or not created yet). '
                    f'Readable: {", ".join(readable)}. Use iedb.snapshot = "auto" for the newest.')
  return value


@PIPELINE.resolver('iedb.snapshot')
def resolve_snapshot(value, config):
  if config.params.get('iedb.dump'):
    if value == 'auto' or not SNAPSHOT.match(str(value)):
      raise PlanError('iedb.dump is set: iedb.snapshot must name the snapshot the dump came from '
                      '(iedb_query_YYYYMMDD), not "auto"')
    return value
  try:
    readable = readable_snapshots(config.params)
  except (OSError, subprocess.CalledProcessError) as error:
    detail = getattr(error, 'stderr', '') or error
    raise PlanError(f'cannot list IEDB snapshots on {config.params.get("iedb.host")}: {str(detail).strip()}')
  return choose_snapshot(value, readable)


def normalize_mysql_tsv(lines, out):
  """mysql --batch output -> the TSV update-cache stored: no CR, 'NULL' removed from every
  field (qsv replace 'NULL' '' semantics, substring included), csv quoting as qsv writes it."""
  reader = csv.reader((line.replace('\r', '') for line in lines), delimiter='\t')
  writer = csv.writer(out, delimiter='\t', lineterminator='\n')
  for row in reader:
    writer.writerow([field.replace('NULL', '') for field in row])


@PIPELINE.stage(outputs=['tables'], params=['iedb.snapshot', 'iedb.host', 'iedb.port', 'iedb.user'],
                secrets=['iedb.password_file'], files=['iedb.dump'], mem_gb=1)
def iedb(ctx):
  """IEDB tables from one snapshot (MySQL, or a saved dump)."""
  out = ctx.out('tables')
  out.mkdir()
  dump = ctx.param('iedb.dump')
  if dump:
    for name in IEDB_TABLES:
      shutil.copyfile(Path(dump) / f'{name}.tsv.gz', out / f'{name}.tsv.gz')
    return
  params = {k: ctx.param(k) for k in ('iedb.host', 'iedb.port', 'iedb.user', 'iedb.password_file')}
  snapshot = ctx.param('iedb.snapshot')
  for name, query in IEDB_TABLES.items():
    print(f'fetching {name} from {snapshot}', flush=True)
    raw = ctx.scratch() / f'{name}.raw'
    with open(raw, 'wb') as handle:
      _mysql(params, query, snapshot, stdout=handle)
    with open(raw, newline='', encoding='utf-8') as src, \
         gzip.open(out / f'{name}.tsv.gz', 'wt', newline='', encoding='utf-8') as dst:
      normalize_mysql_tsv(src, dst)
    raw.unlink()


TAXDMP_URL = 'https://ftp.ncbi.nih.gov/pub/taxonomy/taxdump_archive/taxdmp_{version}.zip'


@PIPELINE.stage(outputs=['taxdmp.zip'], params=['taxdmp.version'], files=['taxdmp.file'])
def taxdmp(ctx):
  """The NCBI taxonomy dump for one month (download, or a local copy)."""
  local = ctx.param('taxdmp.file')
  if local:
    shutil.copyfile(local, ctx.out('taxdmp.zip'))
    return
  url = TAXDMP_URL.format(version=ctx.param('taxdmp.version'))
  print(f'downloading {url}', flush=True)
  with urllib.request.urlopen(url, timeout=120) as response, open(ctx.out('taxdmp.zip'), 'wb') as handle:
    shutil.copyfileobj(response, handle)


@PIPELINE.resolver('uniprot.release')
def resolve_uniprot_release(value, config):
  """'auto' -> the release rest.uniprot.org serves now (x-uniprot-release header)."""
  if value != 'auto':
    if not re.match(r'^\d{4}_\d{2}$', str(value)):
      raise PlanError(f'uniprot.release must look like 2026_04, got {value!r}')
    return value
  request = urllib.request.Request('https://rest.uniprot.org/uniprotkb/search?query=*&size=1', method='HEAD')
  try:
    with urllib.request.urlopen(request, timeout=30) as response:
      release = response.headers.get('x-uniprot-release')
  except OSError as error:
    raise PlanError(f'cannot read the UniProt release from rest.uniprot.org: {error}')
  if not release:
    raise PlanError('rest.uniprot.org sent no x-uniprot-release header')
  return release
