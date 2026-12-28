"""`arborist diff`: row-level comparison of build outputs (the golden check).

A side is either a run id or directories:
  run id       its published directory (if any), then the artifact of the published
               stage, then the run's other single-job artifacts; the first that holds
               a file name wins
  DIR[:DIR..]  each directory searched recursively by file name; a name found twice
               in one directory is an error (name a narrower directory)
  --previous DIR  for run sides, files the pipeline derives at publish time
               (epitope-mappings_new.tsv) are derived against DIR, laid out like a
               published run, and searched first

Pass criterion (Dan, design Q7): row-identical. Nothing is normalized. A file is
IDENTICAL only when its bytes are. Otherwise the report gives, per file: header
change, rows only on one side (exact counts, as multisets), the first differing
line, row order and the final newline, with example rows and, for TSVs, which
columns differ between rows paired on a unique key (first column, or --key).
Rows are lines (without their '\\n'): a quoting or line-ending change is a difference.

Golden criterion (Dan, 2026-12-24): the files the pipeline declares `unordered`
(PIPELINE.compare) are compared as multisets of rows; the output names them, and
marks each one. --strict-order compares their order too. Every other file is byte-exact.

Two ignores exist for things Dan may decide to accept; each use is printed with
what it ignored, and a file that passes only because of one says so:
  --ignore-order        same rows in another order (every file)
  --ignore-lines REGEX  lines matching REGEX (e.g. a dated version IRI)

Noise checks (is the build deterministic at all?):
  --twice TARGET        build TARGET twice, in two fresh homes under --work, and compare
  --twice-cmd COMMAND   run any command (e.g. the old code) twice, each in its own copy
                        of --seed ({dir} = that copy), and compare the copies
"""

import dataclasses
import hashlib
import os
import re
import shlex
import shutil
import subprocess
import tempfile
from pathlib import Path

from .runner import Home, RunError, start

SAMPLE = 1000          # differing rows kept per side for the by-key column analysis


def _digest(line):
  return hashlib.blake2b(line, digest_size=16).digest()


# --- sides ------------------------------------------------------------------------------
class Side:
  def __init__(self, label, roots):
    self.label = label
    self.roots = roots          # directories, searched in order
    self.notes = []             # printed under the side labels
    self.temp = None            # a private directory removed by close()
    self._index = {}

  def close(self):
    if self.temp is not None:
      shutil.rmtree(self.temp, ignore_errors=True)
      self.temp = None

  def _names(self, root):
    if root not in self._index:
      found = {}
      for dirpath, _, filenames in os.walk(root):
        for name in filenames:
          found.setdefault(name, []).append(Path(dirpath) / name)
      self._index[root] = found
    return self._index[root]

  def find(self, name):
    for root in self.roots:
      paths = self._names(root).get(name, [])
      if len(paths) > 1:
        raise RunError(f'{name} is in {root} more than once ({", ".join(str(p) for p in paths)}); '
                       f'name a narrower directory')
      if paths:
        return paths[0]
    return None


def resolve_side(home, spec, previous=None):
  run = home.ledger.run(spec)
  if run is not None:
    return run_side(home, spec, previous)
  dirs = [Path(p).expanduser().resolve() for p in spec.split(os.pathsep) if p]
  missing = [str(d) for d in dirs if not d.is_dir()]
  if not dirs or missing:
    raise RunError(f'{spec!r} is neither a run id in {home.root} nor a directory'
                   + (f' (not found: {", ".join(missing)})' if missing else ''))
  side = Side(spec, dirs)
  if previous:
    side.notes.append(f'{spec}: a directory side; --previous applies to run sides only')
  return side


def run_side(home, run_id, previous=None):
  ledger, store, pipeline = home.ledger, home.store, home.pipeline
  run = ledger.run(run_id)
  if run['status'] != 'done':
    raise RunError(f'run {run_id} is {run["status"]}; compare finished runs only')
  roots = sorted(home.root.glob(f'published/*/runs/{run_id}'))
  jobs = ledger.q("SELECT stage, item, key FROM jobs WHERE run_id=? AND item='' AND status IN ('built','reused')",
                  run_id)
  order = {name: i for i, name in enumerate(pipeline.order())}
  jobs = sorted(jobs, key=lambda j: (j['stage'] != pipeline.publishes, order.get(j['stage'], len(order))))
  roots += [store.path(j['stage'], None, j['key']) for j in jobs]
  side = Side(run_id, roots)
  if previous:
    _derive_publish_files(home, side, jobs, Path(previous).expanduser().resolve())
  return side


def _derive_publish_files(home, side, jobs, previous):
  """Files the pipeline derives at publish time (epitope-mappings_new.tsv), made for a run
  side against `previous` (a directory laid out like a published run), searched first."""
  pipeline = home.pipeline
  if not (pipeline.publishes and pipeline.publish_fn):
    raise RunError('this pipeline derives no files at publish time; --previous does not apply')
  job = next((j for j in jobs if j['stage'] == pipeline.publishes), None)
  if job is None:
    raise RunError(f'run {side.label} did not produce {pipeline.publishes}; nothing to derive against --previous')
  source = home.store.path(pipeline.publishes, None, job['key'])
  files = sorted(p.relative_to(source) for p in source.rglob('*') if p.is_file())
  if not previous.is_dir() or not any((previous / rel).is_file() for rel in files):
    raise RunError(f'--previous {previous} does not look like a published {pipeline.publishes}: '
                   f'it holds none of {", ".join(str(f) for f in files)}')
  staging = Path(tempfile.mkdtemp(prefix='.diff-previous-', dir=home.root))
  side.temp = staging
  for rel in files:
    (staging / rel).parent.mkdir(parents=True, exist_ok=True)
    (staging / rel).symlink_to(source / rel)
  pipeline.publish_fn(staging, previous)
  derived = sorted(str(p.relative_to(staging)) for p in staging.rglob('*') if p.is_file() and not p.is_symlink())
  side.roots.insert(0, staging)
  side.notes.append(f'{side.label}: {", ".join(derived) or "nothing"} derived at diff time against --previous {previous}')


# --- one file ---------------------------------------------------------------------------
def _same_bytes(a, b, chunk=1 << 20):
  if a.stat().st_size != b.stat().st_size:
    return False
  with open(a, 'rb') as fa, open(b, 'rb') as fb:
    while True:
      x, y = fa.read(chunk), fb.read(chunk)
      if x != y:
        return False
      if not x:
        return True


def _count_lines(path, chunk=1 << 20):
  n = 0
  with open(path, 'rb') as handle:
    while block := handle.read(chunk):
      n += block.count(b'\n')
  return n


def _ends_with_newline(path):
  with open(path, 'rb') as handle:
    if handle.seek(0, os.SEEK_END) == 0:
      return True
    handle.seek(-1, os.SEEK_END)
    return handle.read(1) == b'\n'


def _rows(path, header, ignores, ignored):
  """(line number, line) of compared rows; ignored lines are counted per pattern."""
  with open(path, 'rb') as handle:
    for number, raw in enumerate(handle, 1):
      if header and number == 1:
        continue
      line = raw[:-1] if raw.endswith(b'\n') else raw
      hit = next((p for p in ignores if p.search(line)), None)
      if hit is not None:
        pattern = hit.pattern.decode()
        ignored[pattern] = ignored.get(pattern, 0) + 1
        continue
      yield number, line


def _show(line, width=300):
  text = line.decode('utf-8', 'replace')
  return text if len(text) <= width else text[:width] + '…'


@dataclasses.dataclass
class Result:
  name: str
  status: str                 # IDENTICAL, PASS-IGNORED, DIFFERENT, ONLY-LEFT, ONLY-RIGHT, NOT-COMPARED
  detail: list

  @property
  def failed(self):
    return self.status in ('DIFFERENT', 'ONLY-LEFT', 'ONLY-RIGHT')


def _by_key(header, sample_a, sample_b, keys, scope):
  """Pair differing rows that share a key (default: the first column) and count the columns
  that differ. A key value held by several differing rows on one side is not paired."""
  columns = [c.decode('utf-8', 'replace') for c in header.split(b'\t')]
  names = list(keys) or columns[:1]
  missing = [k for k in names if k not in columns]
  if missing:
    return [f'no column {", ".join(repr(k) for k in missing)}: no by-key analysis']
  index = [columns.index(k) for k in names]
  label = ' + '.join(repr(k) for k in names)

  def keyed(sample):
    rows, seen = {}, {}
    for _, line in sample:
      fields = line.split(b'\t')
      key = tuple(fields[i] if i < len(fields) else None for i in index)
      seen[key] = seen.get(key, 0) + 1
      rows[key] = fields
    return rows, seen

  rows_a, seen_a = keyed(sample_a)
  rows_b, seen_b = keyed(sample_b)
  shared = [k for k in rows_a if k in rows_b]
  pairs = [k for k in shared if seen_a[k] == 1 and seen_b[k] == 1]
  unpaired = sum(seen_a[k] for k in shared if seen_a[k] > 1 or seen_b[k] > 1)
  lines = []
  if pairs:
    counts = {}
    for key in pairs:
      x, y = rows_a[key], rows_b[key]
      for i in range(max(len(x), len(y))):
        if (x[i] if i < len(x) else None) != (y[i] if i < len(y) else None):
          column = columns[i] if i < len(columns) else f'#{i + 1}'
          counts[column] = counts.get(column, 0) + 1
    lines.append(f'{len(pairs):,} left rows pair with one right row on {label}{scope}; columns that differ: '
                 + ', '.join(f'{c} ({n:,})' for c, n in sorted(counts.items(), key=lambda x: -x[1])))
  if unpaired:
    lines.append(f'{unpaired:,} left rows share their {label} with other differing rows: not paired '
                 '(name a unique key with --key)')
  return lines


def compare_file(name, a, b, ignores=(), order_rule=None, examples=5, robot=None, keys=()):
  """order_rule: None (row order compared), or why it is not ('--ignore-order', 'the golden criterion')."""
  if a is None and b is None:
    return Result(name, 'NOT-COMPARED', ['absent on both sides'])
  if a is None or b is None:
    present = a or b
    return Result(name, 'ONLY-LEFT' if b is None else 'ONLY-RIGHT',
                  [f'only in {"left" if b is None else "right"}: {present} ({_count_lines(present):,} lines)'])
  if _same_bytes(a, b):
    return Result(name, 'IDENTICAL', [f'{_count_lines(a):,} lines, byte-identical'])

  tsv = name.endswith('.tsv')
  detail = []
  differences = []
  header_a = header_b = None
  if tsv:
    with open(a, 'rb') as fa, open(b, 'rb') as fb:
      header_a, header_b = fa.readline().rstrip(b'\n'), fb.readline().rstrip(b'\n')
    if header_a != header_b:
      differences.append('header differs')
      detail += [f'header left:  {_show(header_a)}', f'header right: {_show(header_b)}']

  ignored_a, ignored_b = {}, {}
  balance, rows_a, rows_b = {}, 0, 0
  for _, line in _rows(a, tsv, ignores, ignored_a):
    d = _digest(line)
    balance[d] = balance.get(d, 0) + 1
    rows_a += 1
  for _, line in _rows(b, tsv, ignores, ignored_b):
    d = _digest(line)
    balance[d] = balance.get(d, 0) - 1
    rows_b += 1
  need_a = {d: n for d, n in balance.items() if n > 0}
  need_b = {d: -n for d, n in balance.items() if n < 0}
  del balance
  only_a, only_b = sum(need_a.values()), sum(need_b.values())
  detail.append(f'rows: left {rows_a:,}  right {rows_b:,}' + ('  (header excluded)' if tsv else ''))

  # One parallel pass: first differing row, and sample rows that are only on one side.
  first, sample_a, sample_b = None, [], []
  it_a, it_b = _rows(a, tsv, ignores, {}), _rows(b, tsv, ignores, {})
  while True:
    ra, rb = next(it_a, None), next(it_b, None)
    if ra is None and rb is None:
      break
    if first is None and (ra is None or rb is None or ra[1] != rb[1]):
      first = (ra, rb)
    for row, need, sample in ((ra, need_a, sample_a), (rb, need_b, sample_b)):
      if row is not None and len(sample) < SAMPLE:
        d = _digest(row[1])
        if need.get(d):
          need[d] -= 1
          sample.append(row)
    if first is not None and len(sample_a) >= min(SAMPLE, only_a) and len(sample_b) >= min(SAMPLE, only_b):
      break

  if only_a or only_b:
    differences.append(f'{only_a:,} rows only in left, {only_b:,} rows only in right')
    detail.append(f'rows only in left: {only_a:,}   rows only in right: {only_b:,}   (exact, as multisets)')
  elif first is not None:
    ra, rb = first
    where = f'left line {ra[0]}' if ra else 'end of left'
    if order_rule:
      detail.append(f'same rows in a different order (first at {where}): IGNORED by {order_rule}')
    else:
      differences.append('same rows, different order')
      detail.append(f'same rows in a different order (first at {where})')
    detail += [f'  left  {ra[0]}: {_show(ra[1])}', f'  right {rb[0]}: {_show(rb[1])}'] if ra and rb else []
  if first is not None and (only_a or only_b):
    ra, rb = first
    detail.append(f'first differing row: left line {ra[0] if ra else "-"}, right line {rb[0] if rb else "-"}')

  if tsv and sample_a and sample_b:
    detail += _by_key(header_a, sample_a, sample_b, keys,
                      '' if len(sample_a) == only_a and len(sample_b) == only_b else
                      f' (among the first {len(sample_a):,} left / {len(sample_b):,} right differing rows)')
  for number, line in sample_a[:examples]:
    detail.append(f'- left  {number}: {_show(line)}')
  for number, line in sample_b[:examples]:
    detail.append(f'+ right {number}: {_show(line)}')

  newline_a, newline_b = _ends_with_newline(a), _ends_with_newline(b)
  if newline_a != newline_b:
    differences.append('final newline differs')
    detail.append(f'final newline: left {"yes" if newline_a else "no"}, right {"yes" if newline_b else "no"}')
  for pattern in sorted(set(ignored_a) | set(ignored_b)):
    detail.append(f'IGNORED by --ignore-lines {pattern!r}: {ignored_a.get(pattern, 0):,} left lines, '
                  f'{ignored_b.get(pattern, 0):,} right lines')

  if robot and name.endswith('.owl'):
    detail += _robot_diff(robot, a, b)

  if differences:
    return Result(name, 'DIFFERENT', [', '.join(differences)] + detail)
  return Result(name, 'PASS-IGNORED', ['bytes differ; no difference remains after the ignores below'] + detail)


def _robot_diff(robot, a, b):
  with tempfile.TemporaryDirectory() as tmp:
    report = Path(tmp) / 'robot-diff.txt'
    done = subprocess.run([robot, 'diff', '--left', str(a), '--right', str(b), '--output', str(report)],
                          capture_output=True, text=True)
    if done.returncode != 0:
      return [f'robot diff failed (exit {done.returncode}): {(done.stderr or done.stdout).strip()[-300:]}']
    lines = report.read_text().splitlines()
  if any('Ontologies are identical' in line for line in lines):
    return ['robot diff: ontologies are identical (axioms and annotations)']
  return ['robot diff (first 20 lines):'] + [f'  {line}' for line in lines[:20]]


# --- the command ------------------------------------------------------------------------
def compare(left, right, names, ignores=(), ignore_order=False, examples=5, robot=None, keys=(), unordered=(),
            out=print):
  """Compare `names` between two sides; print the report; return the failed results.
  unordered: files whose row order is not compared (the pipeline's golden criterion)."""
  try:
    patterns = [re.compile(p.encode()) for p in ignores]
  except re.error as error:
    raise RunError(f'--ignore-lines: bad regular expression: {error}')
  out(f'diff  left  {left.label}')
  out(f'      right {right.label}')
  for note in (*left.notes, *right.notes):
    out(f'      {note}')
  rules = (['row order (--ignore-order)'] if ignore_order else []) + [f'lines matching {p!r}' for p in ignores]
  out('criterion: row-identical; ignored: ' + ('; '.join(rules) if rules else 'nothing'))
  golden = [n for n in names if n in unordered]
  if golden and not ignore_order:
    out(f'golden criterion: row order not compared for {", ".join(golden)} '
        '(declared in the pipeline; --strict-order compares it); every other file byte-exact')
  results = []
  for name in names:
    rule = '--ignore-order' if ignore_order else 'the golden criterion' if name in unordered else None
    result = compare_file(name, left.find(name), right.find(name), patterns, rule, examples, robot, keys)
    results.append(result)
    out(f'\n{result.status:<13}{name}' + ('   [row order not compared: golden criterion]'
                                         if rule == 'the golden criterion' else ''))
    out('\n'.join(f'  {line}' for line in result.detail))
  counts = {}
  for r in results:
    counts[r.status] = counts.get(r.status, 0) + 1
  failed = [r for r in results if r.failed]
  out('\nsummary  ' + ', '.join(f'{s} {n}' for s, n in sorted(counts.items()))
      + f'  ->  {"DIFFERENT" if failed else "row-identical"}')
  return failed


def twice(home, target, work, out=print):
  """Build `target` twice, each in a fresh home under `work`; return the two sides."""
  sides = []
  for name in ('a', 'b'):
    config = dataclasses.replace(home.config, home=Path(work).resolve() / name / 'home',
                                 notify={**home.config.notify, 'to': []})
    if config.home.exists() and any(config.home.iterdir()):
      raise RunError(f'{config.home} is not empty; --twice needs a fresh --work directory')
    side_home = Home(config)
    run_id, failed = start(side_home, target, kind='noise', tags=('noise',),
                           out=lambda text, name=name: out('\n'.join(f'[{name}] {t}' for t in text.splitlines())))
    if failed:
      raise RunError(f'build {name} failed at {failed[0].stage}; see {side_home.runs / run_id}')
    side = run_side(side_home, run_id)
    side.label = f'{run_id} in {config.home}'
    sides.append(side)
  return sides


def twice_cmd(command, seed, work, out=print):
  """Run `command` twice, each time in a fresh copy of `seed` ({dir} = the copy)."""
  seed, work = Path(seed).resolve(), Path(work).resolve()
  if not seed.is_dir():
    raise RunError(f'--seed {seed} is not a directory')
  sides = []
  for name in ('a', 'b'):
    copy = work / name
    if copy.exists():
      raise RunError(f'{copy} exists; --twice-cmd needs a fresh --work directory')
    shutil.copytree(seed, copy, symlinks=True)
    args = [arg.replace('{dir}', str(copy)) for arg in shlex.split(command)]
    out(f'[{name}] $ {shlex.join(args)}  (in {copy})')
    done = subprocess.run(args, cwd=copy)
    if done.returncode != 0:
      raise RunError(f'command {name} failed (exit {done.returncode})')
    sides.append(Side(str(copy), [copy]))
  return sides
