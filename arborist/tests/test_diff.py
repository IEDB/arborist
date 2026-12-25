"""`arborist diff`: row-level comparison, nothing normalized unless asked, and every ignore reported."""

import sys

import pytest

TSV = 'id\tname\tparent\n1\talpha\tP1\n2\tbeta\tP2\n3\tgamma\tP3\n'


@pytest.fixture
def sides(ws):
  left, right = ws.root / 'left', ws.root / 'right'
  left.mkdir()
  right.mkdir()

  def write(name, a, b):
    if a is not None:
      (left / name).write_text(a)
    if b is not None:
      (right / name).write_text(b)

  def diff(*args):
    return ws.cli('diff', str(left), str(right), *args)

  write.diff = diff
  return write


def test_identical_files_pass(sides):
  sides('x.tsv', TSV, TSV)
  code, out = sides.diff('--file', 'x.tsv')
  assert code == 0, out
  assert 'IDENTICAL    x.tsv' in out and '4 lines, byte-identical' in out
  assert 'criterion: row-identical; ignored: nothing' in out and '->  row-identical' in out


def test_a_changed_row_is_reported_with_the_column_that_changed(sides):
  sides('x.tsv', TSV, TSV.replace('2\tbeta\tP2', '2\tbeta\tP9'))
  code, out = sides.diff('--file', 'x.tsv')
  assert code == 1, out
  assert 'DIFFERENT    x.tsv' in out
  assert 'rows only in left: 1   rows only in right: 1' in out
  assert "1 left rows pair with one right row on 'id'; columns that differ: parent (1)" in out
  assert '- left  3: 2\tbeta\tP2' in out and '+ right 3: 2\tbeta\tP9' in out
  assert 'first differing row: left line 3, right line 3' in out


def test_rows_are_compared_as_multisets(sides):
  sides('x.tsv', TSV + '3\tgamma\tP3\n', TSV)
  code, out = sides.diff('--file', 'x.tsv')
  assert code == 1
  assert 'rows only in left: 1   rows only in right: 0' in out and '- left  4: 3\tgamma\tP3' in out


def test_rows_are_paired_only_on_a_unique_key(sides):
  head = 'species\tepitope\tparent\n'
  sides('k.tsv', head + '1\ta\tP1\n1\tb\tP2\n', head + '1\ta\tP7\n1\tb\tP8\n')
  code, out = sides.diff('--file', 'k.tsv')
  assert code == 1
  assert "2 left rows share their 'species' with other differing rows: not paired (name a unique key with --key)" in out
  assert 'pair with one right row' not in out
  code, out = sides.diff('--file', 'k.tsv', '--key', 'species', '--key', 'epitope')
  assert "2 left rows pair with one right row on 'species' + 'epitope'; columns that differ: parent (2)" in out
  code, out = sides.diff('--file', 'k.tsv', '--key', 'nope')
  assert "no column 'nope': no by-key analysis" in out


def test_row_order_is_a_difference_unless_ignored_and_then_it_is_reported(sides):
  head, *rows = TSV.splitlines(keepends=True)
  sides('x.tsv', TSV, head + ''.join(reversed(rows)))
  code, out = sides.diff('--file', 'x.tsv')
  assert code == 1 and 'same rows, different order' in out and 'first at left line 2' in out
  assert 'left  2: 1\talpha\tP1' in out and 'right 2: 3\tgamma\tP3' in out

  code, out = sides.diff('--file', 'x.tsv', '--ignore-order')
  assert code == 0, out
  assert 'ignored: row order (--ignore-order)' in out
  assert 'PASS-IGNORED x.tsv' in out and 'IGNORED by --ignore-order' in out


def test_ignored_lines_are_counted_and_printed(sides):
  owl = '<Ontology>\n<versionIRI rdf:resource="https://ontology.iedb.org/ontology/{}/m.owl"/>\n<Class/>\n</Ontology>\n'
  sides('m.owl', owl.format('2026-12-09'), owl.format('2026-12-24'))
  code, out = sides.diff('--file', 'm.owl')
  assert code == 1 and 'rows only in left: 1   rows only in right: 1' in out

  code, out = sides.diff('--file', 'm.owl', '--ignore-lines', 'versionIRI')
  assert code == 0, out
  assert "ignored: lines matching 'versionIRI'" in out
  assert "IGNORED by --ignore-lines 'versionIRI': 1 left lines, 1 right lines" in out
  assert 'PASS-IGNORED m.owl' in out


def test_header_quoting_and_final_newline_are_differences(sides):
  sides('h.tsv', TSV, TSV.replace('parent', 'Parent'))
  sides('q.tsv', TSV, TSV.replace('alpha', '"alpha"'))
  sides('n.tsv', TSV, TSV.rstrip('\n'))
  code, out = sides.diff('--file', 'h.tsv', '--file', 'q.tsv', '--file', 'n.tsv')
  assert code == 1
  assert 'header differs' in out and 'header right: id\tname\tParent' in out
  assert 'columns that differ: name (1)' in out                      # quoting is not normalized away
  assert 'final newline differs' in out and 'final newline: left yes, right no' in out
  assert 'summary  DIFFERENT 3' in out


def test_missing_files_fail_and_files_absent_on_both_sides_are_listed(sides):
  sides('x.tsv', TSV, TSV)
  sides('only.tsv', TSV, None)
  code, out = sides.diff('--file', 'x.tsv', '--file', 'only.tsv', '--file', 'none.tsv')
  assert code == 1
  assert 'ONLY-LEFT    only.tsv' in out
  assert 'NOT-COMPARED none.tsv' in out and 'absent on both sides' in out


def test_a_name_found_twice_in_one_directory_is_refused(ws, sides):
  (ws.root / 'left' / 'a').mkdir()
  (ws.root / 'left' / 'b').mkdir()
  (ws.root / 'left' / 'a' / 'x.tsv').write_text(TSV)
  (ws.root / 'left' / 'b' / 'x.tsv').write_text(TSV)
  sides('x.tsv', None, TSV)
  code, out = sides.diff('--file', 'x.tsv')
  assert code == 2 and 'more than once' in out and 'narrower directory' in out


def test_a_run_against_itself_and_against_a_changed_reference(ws):
  assert ws.cli('run', 'weekly')[0] == 0
  run_id = next((ws.home / 'runs').iterdir()).name
  assert ws.cli('publish', run_id, '--to', 'test')[0] == 0
  code, out = ws.cli('diff', run_id, run_id)                     # golden set: all.tsv, new.tsv
  assert code == 0 and 'summary  IDENTICAL 2' in out, out

  reference = ws.root / 'reference'
  reference.mkdir()
  live = ws.home / 'published' / 'test' / 'latest'
  (reference / 'all.tsv').write_text((live / 'all.tsv').read_text().replace('9606\t1', '9606\t2'))
  (reference / 'new.tsv').write_text((live / 'new.tsv').read_text())
  code, out = ws.cli('diff', run_id, str(reference))
  assert code == 1
  assert 'DIFFERENT    all.tsv' in out and 'columns that differ: proteins (1)' in out
  assert 'IDENTICAL    new.tsv' in out

  code, out = ws.cli('diff', 'no-such-run', str(reference))
  assert code == 2 and 'neither a run id' in out


def test_twice_builds_from_scratch_in_two_homes(ws):
  code, out = ws.cli('diff', '--twice', 'weekly', '--work', 'noise')
  assert code == 0, out
  assert '[a] run ' in out and '[b] run ' in out
  assert ws.executions().count('source -') == 2                   # nothing reused across the two homes
  assert 'IDENTICAL    all.tsv' in out and 'NOT-COMPARED new.tsv' in out   # new.tsv exists only once published
  code, out = ws.cli('diff', '--twice', 'weekly', '--work', 'noise')
  assert code == 2 and 'needs a fresh --work directory' in out


def test_twice_cmd_runs_a_command_twice_and_shows_its_noise(ws):
  seed = ws.root / 'seed'
  seed.mkdir()
  (seed / 'make.py').write_text(
    'import os, sys\n'
    'out = os.path.join(sys.argv[1], "out.tsv")\n'
    'open(out, "w").write("id\\tpid\\n1\\t%d\\n2\\tsame\\n" % os.getpid())\n')
  code, out = ws.cli('diff', '--twice-cmd', f'{sys.executable} {{dir}}/make.py {{dir}}', '--seed', str(seed),
                     '--work', 'old', '--file', 'out.tsv')
  assert code == 1
  assert 'DIFFERENT    out.tsv' in out and 'columns that differ: pid (1)' in out
  assert (ws.root / 'old' / 'a' / 'out.tsv').exists() and (ws.root / 'old' / 'b' / 'out.tsv').exists()


def _reversed_rows(text):
  head, *rows = text.splitlines(keepends=True)
  return head + ''.join(reversed(rows))


def test_the_golden_criterion_ignores_order_only_for_declared_files_and_says_so(ws):
  """The toy pipeline declares all.tsv order-insensitive (as Arborist declares its 4 files)."""
  assert ws.cli('run', 'weekly')[0] == 0
  run_id = next((ws.home / 'runs').iterdir()).name
  assert ws.cli('publish', run_id, '--to', 'test')[0] == 0
  live = ws.home / 'published' / 'test' / 'latest'
  reference = ws.root / 'reference'
  reference.mkdir()
  for name in ('all.tsv', 'new.tsv'):
    (reference / name).write_text(_reversed_rows((live / name).read_text()))

  code, out = ws.cli('diff', run_id, str(reference))
  assert code == 1, out
  assert 'golden criterion: row order not compared for all.tsv' in out
  assert 'PASS-IGNORED all.tsv   [row order not compared: golden criterion]' in out
  assert 'IGNORED by the golden criterion' in out
  assert 'DIFFERENT    new.tsv\n' in out and 'same rows, different order' in out   # undeclared: order counts

  code, out = ws.cli('diff', run_id, str(reference), '--strict-order')
  assert code == 1 and 'golden criterion' not in out
  assert 'DIFFERENT    all.tsv' in out


def test_previous_derives_publish_time_files_for_an_unpublished_run(ws):
  assert ws.cli('run', 'weekly')[0] == 0
  run_id = next((ws.home / 'runs').iterdir()).name
  combine = next((ws.home / 'store' / 'combine' / '_').iterdir())
  rows = (combine / 'all.tsv').read_text().splitlines(keepends=True)
  previous, reference = ws.root / 'previous', ws.root / 'reference'
  previous.mkdir()
  reference.mkdir()
  (previous / 'all.tsv').write_text(''.join(rows[:2]))                # what was live before: header + 1 row
  (reference / 'new.tsv').write_text(''.join(rows[2:]))               # so these rows are new

  code, out = ws.cli('diff', run_id, str(reference), '--file', 'new.tsv')
  assert code == 1 and 'ONLY-RIGHT   new.tsv' in out                    # unpublished: no new.tsv of its own
  code, out = ws.cli('diff', run_id, str(reference), '--file', 'new.tsv', '--previous', str(previous))
  assert code == 0, out
  assert f'{run_id}: new.tsv derived at diff time against --previous {previous}' in out
  assert 'IDENTICAL    new.tsv' in out
  assert not list(ws.home.glob('.diff-previous-*'))                     # the derivation is temporary

  empty = ws.root / 'empty'
  empty.mkdir()
  code, out = ws.cli('diff', run_id, str(reference), '--file', 'new.tsv', '--previous', str(empty))
  assert code == 2 and 'does not look like a published combine' in out
  assert not list(ws.home.glob('.diff-previous-*'))
