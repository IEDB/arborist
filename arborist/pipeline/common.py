"""Small helpers shared by Arborist stages (no orchestration logic here)."""

import csv
import gzip
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SRC = REPO / 'src'

csv.field_size_limit(sys.maxsize)


def run(args, cwd=None, env=None):
  """Run a command, streaming its output into the job log; raise on failure."""
  print('$ ' + ' '.join(str(a) for a in args), flush=True)
  subprocess.run([str(a) for a in args], cwd=cwd, env=env, check=True)


def python(script, *args, cwd=None):
  """Run one of the repo's scripts with this job's interpreter."""
  run([sys.executable, SRC / script, *args], cwd=cwd)


def tool(name):
  """Path to an external tool: the repo's bin/ first, then PATH."""
  local = REPO / 'bin' / name
  if local.exists():
    return str(local)
  found = shutil.which(name)
  if not found:
    raise FileNotFoundError(f'tool {name!r} not found in {REPO / "bin"} or PATH')
  return found


def ldtab(*args, cwd):
  """Run ldtab from `cwd` with paths relative to it: ldtab joins an absolute
  database path onto the working directory (the Makefile only ever passed
  relative paths)."""
  cwd = Path(cwd)
  rel = [str(Path(a).relative_to(cwd)) if isinstance(a, Path) and Path(a).is_relative_to(cwd) else a
         for a in args]
  run([tool('ldtab'), *rel], cwd=cwd)


def gunzip_to(src, dest):
  with gzip.open(src, 'rb') as fin, open(dest, 'wb') as fout:
    shutil.copyfileobj(fin, fout)


def read_tsv(path):
  """(header, rows) of a TSV read the way qsv/the csv crate reads it (quote char ")."""
  with open(path, newline='') as handle:
    reader = csv.reader(handle, delimiter='\t')
    header = next(reader, [])
    return header, list(reader)


def write_tsv(path, header, rows):
  with open(path, 'w', newline='') as handle:
    writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
    writer.writerow(header)
    writer.writerows(rows)


def sort_tsv(path):
  """In-place equivalent of `qsv sort FILE --output FILE`: rows sorted field by field, bytewise."""
  header, rows = read_tsv(path)
  rows.sort(key=lambda row: [field.encode() for field in row])
  write_tsv(path, header, rows)
