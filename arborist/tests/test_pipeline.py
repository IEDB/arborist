"""The real Arborist stages on offline fixtures (tests/build + synthetic taxdump).

Paths that need the network or IEDB MySQL (snapshot listing, table fetch,
taxdmp/allergen download, UniProt selection) are separate code paths, selected
by config; they are not exercised here. Assignment needs blastp/mmseqs and
PEPMatch; vertebrates also need ARC with a compatible Biopython, so the
assignment checks use the two non-vertebrate fixture species.
"""

import csv
import gzip
import io
import json
import shutil
import sqlite3
import sys
from pathlib import Path

import pytest

from arborist.cli import main
from arborist.pipeline.common import tool
from arborist.pipeline.inputs import choose_snapshot, normalize_mysql_tsv
from arborist.plan import PlanError

from real_fixtures import FIXTURES, make_workspace

NON_VERTEBRATES = ('108', '3052236')


def _tools_available():
  try:
    tool('blastp'), tool('makeblastdb'), tool('mmseqs')
    import pepmatch  # noqa: F401
    return True
  except (FileNotFoundError, ImportError):
    return False


needs_aligners = pytest.mark.skipif(not _tools_available(), reason='needs blastp, mmseqs and pepmatch')


def _java_available():
  try:
    tool('robot'), tool('ldtab'), tool('java')
    return True
  except FileNotFoundError:
    return False


needs_java = pytest.mark.skipif(not _java_available(), reason='needs java, robot and ldtab')


@pytest.fixture
def real(tmp_path, capsys, monkeypatch):
  monkeypatch.chdir(tmp_path)
  config = make_workspace(tmp_path)

  def cli(*args):
    capsys.readouterr()
    code = main(['--config', str(config), *args])
    out = capsys.readouterr()
    return code, out.out + out.err

  cli.root = tmp_path
  cli.home = tmp_path / 'home'
  return cli


def _artifact(home, stage, item='_'):
  (path,) = (home / 'store' / stage / item).iterdir()
  return path


def test_snapshot_choice():
  readable = ['iedb_query_20261115', 'iedb_query_20261129']
  assert choose_snapshot('auto', readable) == 'iedb_query_20261129'
  assert choose_snapshot('iedb_query_20261115', readable) == 'iedb_query_20261115'
  with pytest.raises(PlanError, match=r'iedb_query_20261206 is not readable .* Readable: iedb_query_20261115, '
                                      r'iedb_query_20261129'):
    choose_snapshot('iedb_query_20261206', readable)
  with pytest.raises(PlanError, match='can read no'):
    choose_snapshot('auto', [])


def test_mysql_tsv_normalization_matches_update_cache():
  raw = io.StringIO('id\tname\tnote\r\n1\tNULL\tNULLABLE\r\n2\tsay "hi"\tx\n')
  out = io.StringIO()
  normalize_mysql_tsv(raw, out)
  assert out.getvalue() == 'id\tname\tnote\n1\t\tABLE\n2\t"say ""hi"""\tx\n'


def test_dump_mode_needs_a_named_snapshot(real):
  code, out = real('--set', 'iedb.snapshot="auto"', 'run', 'iedb', '--check')
  assert code == 2 and 'must name the snapshot the dump came from' in out


def test_organism_from_fixtures(real):
  code, out = real('run', 'organism')
  assert code == 0, out
  with open(_artifact(real.home, 'organism') / 'active-species.tsv', newline='') as handle:
    species = {r['Species ID']: r for r in csv.DictReader(handle, delimiter='\t')}
  assert {'108', '9593', '9606', '3052236'} <= set(species)
  assert species['9593']['Active Taxa'] == '9593, 9595'
  assert species['3052236']['Active Taxa'] == '2847087'
  counts = (_artifact(real.home, 'iedb_tables') / 'peptide-count.tsv').read_text().splitlines()
  assert counts[0] == 'Organism ID\tCount' and '9606\t233' in counts
  db = sqlite3.connect(_artifact(real.home, 'organism') / 'organism.db')
  assert db.execute("SELECT COUNT(*) FROM organism_tree").fetchone()[0] > 0


@needs_aligners
def test_assignments_match_the_expected_fixtures(real):
  import polars as pl
  for s in NON_VERTEBRATES:       # a stale index beside the imported FASTA must never be used
    (real.root / 'species' / s / 'proteome_5mers.pepidx').write_bytes(b'stale index from an older proteome')
  code, out = real('run', 'assign', *sum((['--species', s] for s in NON_VERTEBRATES), []))
  assert code == 0, out
  for s in NON_VERTEBRATES:
    assert not list(_artifact(real.home, 'proteome', s).rglob('*.pepidx'))
    assert (_artifact(real.home, 'index', s) / 'index' / 'proteome_5mers.pepidx').read_bytes() != \
           b'stale index from an older proteome'
  for s in NON_VERTEBRATES:
    generated = pl.read_csv(_artifact(real.home, 'assign', s) / 'result' / 'peptide-assignments.tsv', separator='\t')
    expected = pl.read_csv(FIXTURES / 'species' / s / 'expected-assignments.tsv', separator='\t')
    for column in ('Assigned Protein ID', 'Assigned Protein Fragments', 'Assigned Protein Synonyms'):
      assert dict(generated.select('Epitope Sequence', column).iter_rows()) == \
             dict(expected.select('Epitope Sequence', column).iter_rows()), (s, column)


@needs_aligners
def test_selections_keep_their_pepmatch_index_as_build_species_does(real, tmp_path):
  """Production keeps proteome_5mers.pepidx in build/species/<id>/ (select_proteome builds it)
  and assign uses it. The index stage stores the same bytes, built from the selected FASTA;
  assign uses that index, and its rows equal those of assign building its own index in
  scratch (pepmatch.index = "scratch", for a host without room for the indexes)."""
  from pepmatch import Preprocessor
  species_args = sum((['--species', s] for s in NON_VERTEBRATES), [])
  code, out = real('run', 'assign', *species_args)
  assert code == 0, out
  rows = {}
  for s in NON_VERTEBRATES:
    reference = tmp_path / 'select_proteome' / s
    reference.mkdir(parents=True)
    Preprocessor(proteome=real.root / 'species' / s / 'proteome.fasta',
                 preprocessed_files_path=reference).preprocess(k=5)
    stored = _artifact(real.home, 'index', s) / 'index'
    assert [p.name for p in stored.iterdir()] == ['proteome_5mers.pepidx']
    assert (stored / 'proteome_5mers.pepidx').read_bytes() == (reference / 'proteome_5mers.pepidx').read_bytes()
    (log,) = real.home.glob(f'runs/*/log/assign/{s}.log')
    assert 'Saved to' not in log.read_text()            # PEPMatch built no index: the stored one was used
    rows[s] = sorted((_artifact(real.home, 'assign', s) / 'result' / 'peptide-assignments.tsv').read_text().splitlines())

  code, out = real('--set', 'pepmatch.index="scratch"', 'run', 'assign', *species_args)
  assert code == 0, out
  for s in NON_VERTEBRATES:
    indexes = list(real.home.glob(f'store/index/{s}/*/index'))
    assert sorted(len(list(d.iterdir())) for d in indexes) == [0, 1]       # the scratch run stored none
    assert any('Saved to' in log.read_text() for log in real.home.glob(f'runs/*/log/assign/{s}.log'))
    results = list(real.home.glob(f'store/assign/{s}/*/result/peptide-assignments.tsv'))
    assert len(results) == 2
    assert all(sorted(r.read_text().splitlines()) == rows[s] for r in results), s


def test_index_mode_is_checked_at_plan_time(real):
  code, out = real('--set', 'pepmatch.index="none"', 'run', 'assign', '--check')
  assert code == 2 and "pepmatch.index must be one of keep, scratch, got 'none'" in out


@needs_aligners
def test_only_species_whose_slice_changed_are_reassigned(real):
  species_args = sum((['--species', s] for s in NON_VERTEBRATES), [])
  assert real('run', 'assign', *species_args)[0] == 0
  dump = real.root / 'iedb_dump' / 'object.tsv.gz'
  with gzip.open(dump, 'rt', newline='') as handle:
    rows = list(csv.reader(handle, delimiter='\t'))
  header = rows[0]
  org, seq = header.index('organism2_id'), header.index('mol1_seq')
  for row in rows[1:]:
    if row[org] == '108':
      row[seq] = row[seq][:-1]                 # one peptide of species 108 changes
  with gzip.open(dump, 'wt', newline='') as handle:
    csv.writer(handle, delimiter='\t', lineterminator='\n').writerows(rows)

  code, out = real('run', 'assign', '--check', *species_args)
  assert 'iedb            BUILD      input file changed: iedb.dump' in out
  assert 'iedb_tables     pending    waits for iedb' in out
  code, out = real('run', 'assign', *species_args)
  assert code == 0, out
  assert 'start   assign [108]' in out and 'assign [3052236]' not in out


@needs_aligners
def test_protein_target_combines_species_in_numeric_order(real):
  code, out = real('run', 'protein')
  assert code == 0, out
  combined = _artifact(real.home, 'combine')
  lines = (combined / 'all-peptide-assignments.tsv').read_text().splitlines()
  expected_header = (FIXTURES / 'species' / '108' / 'expected-assignments.tsv').read_text().splitlines()[0]
  assert lines[0] == expected_header
  ids = [line.split('\t')[0] for line in lines[1:]]
  assert ids == sorted(ids, key=int) and set(ids) == set(NON_VERTEBRATES)
  report = (real.home / 'runs').glob('*/report.html')
  assert any('GREEN' in p.read_text() for p in report)


@needs_aligners
@needs_java
def test_weekly_end_to_end_then_publish(real):
  code, out = real('run', 'weekly')
  assert code == 0, out
  assert 'gate    GREEN' in out
  export = _artifact(real.home, 'export')
  assert sorted(p.name for p in (export / 'proteins').iterdir()) == sorted([
    'disease-tree.owl', 'molecule-tree.owl', 'molecule-tree-with-gene.owl',
    'parent-proteins.tsv', 'source-parents.tsv', 'epitope-mappings.tsv'])
  assert (export / 'organisms' / 'subspecies-tree.owl').stat().st_size > 0
  molecule = (export / 'proteins' / 'molecule-tree.owl').read_text()
  assert 'ontology/2026-12-09/molecule-tree.owl' in molecule     # version date is a pinned parameter

  db = sqlite3.connect(real.home / 'state.db')
  totals = dict(db.execute("SELECT metric, value FROM metrics WHERE species='TOTAL'").fetchall())
  assert totals['epitopes_total'] > 0 and totals['epitopes_assigned'] > 0

  run_id = db.execute('SELECT id FROM runs ORDER BY rowid DESC').fetchone()[0]
  code, out = real('publish', run_id, '--to', 'test')
  assert code == 0, out
  live = real.home / 'published' / 'test' / 'latest' / 'proteins'
  assert (live / 'epitope-mappings_new.tsv').read_text() == ''   # first publish, as `make leidos`
  assert (live / 'epitope-mappings.tsv').samefile(export / 'proteins' / 'epitope-mappings.tsv')

  code, out = real('run', 'weekly')                               # nothing changed: nothing runs
  assert code == 0 and 'start' not in out

  # The golden check: the run vs a reference directory laid out like dev's build/
  # (proteins/latest, organisms/latest, arborist/), then with one consumer field changed.
  reference = real.root / 'reference'
  for src, dest in ((live, reference / 'proteins'), (live.parent / 'organisms', reference / 'organisms'),
                    (_artifact(real.home, 'combine'), reference / 'arborist')):
    dest.mkdir(parents=True)
    for path in src.iterdir():
      (dest / path.name).write_bytes(path.read_bytes())
  code, out = real('diff', run_id, str(reference))
  assert code == 0 and 'summary  IDENTICAL 11  ->  row-identical' in out, out
  rows = (reference / 'proteins' / 'source-parents.tsv').read_text().splitlines()
  rows[1] = '\t'.join(rows[1].split('\t')[:-1] + ['CHANGED'])
  (reference / 'proteins' / 'source-parents.tsv').write_text('\n'.join(rows) + '\n')
  code, out = real('diff', run_id, str(reference))
  assert code == 1 and 'DIFFERENT    source-parents.tsv' in out
  assert "on 'Source ID'; columns that differ: Parent Protein Gene (1)" in out
  code, out = real('report', run_id)
  assert 'proteomes\n  5 species: 2 with a proteome, 3 empty, 0 with skipped UniProt fetches' in out, out
  assert '\nslowest jobs\n' in out


def test_structure_cut_matches_coreutils_cut_on_non_utf8_bytes(tmp_path):
  """dev's structure.tsv.gz has non-UTF-8 bytes (0xe7) in columns the Makefile cuts away."""
  import subprocess
  from arborist.pipeline.iedb_tables import _cut
  rows = [b'\t'.join([b'1', b'PEPTIDE', b'caf\xe7 au lait'] + [b'x%d' % i for i in range(4, 26)]),
          b'2\tSHORT', b'no tabs at all', b'\t'.join([b'3', b'SEQ'] + [b'\xff\xfe'] * 23)]
  src = tmp_path / 'structure.tsv.gz'
  with gzip.open(src, 'wb') as handle:
    handle.write(b'\n'.join(rows) + b'\n')
  _cut(src, tmp_path / 'ours.tsv')
  expected = subprocess.run(f'zcat {src} | cut -f1,2,13,15,25', shell=True, capture_output=True, check=True).stdout
  assert (tmp_path / 'ours.tsv').read_bytes() == expected


def test_a_selection_with_a_skipped_fetch_is_redone_next_run(real):
  (real.root / 'species' / '108' / 'fetch-skipped.tsv').write_text('accession\treason\nX\t503\n')
  assert real('run', 'proteomes')[0] == 0
  code, out = real('run', 'proteomes', '--check')
  assert 'BUILD      1/5 species (1 retry: a UniProt fetch was skipped)' in out, out


def test_arc_never_writes_into_its_package(tmp_path, monkeypatch):
  """ARC rewrites data/MRO_Gdomain.csv in its package on every start; on dev the venv is
  root-owned, so that failed the golden run (species 7787). Each job gets its own copy."""
  import types
  from arborist.pipeline.assign import arc_cache_in
  package = tmp_path / 'ARC' / 'data'
  package.mkdir(parents=True)
  shipped = package / 'MRO_Gdomain.csv'
  shipped.write_text('Label,Sequence\nA,MKV\n')

  class SeqClassifier:                                  # what matters of ARC.classifier
    def __init__(self):
      self.mro_gdomain_file = str(shipped)
      self.mro = self.get_MRO_Gdomains('chain-sequence.tsv')

    def get_MRO_Gdomains(self, mro_file):
      text = Path(self.mro_gdomain_file).read_text()
      Path(self.mro_gdomain_file).write_text(text)      # unconditional, as in ARC
      return text

  classifier = types.ModuleType('ARC.classifier')
  classifier.SeqClassifier = SeqClassifier
  arc = types.ModuleType('ARC')
  arc.classifier = classifier
  monkeypatch.setitem(sys.modules, 'ARC', arc)
  monkeypatch.setitem(sys.modules, 'ARC.classifier', classifier)

  class SourceProcessor:
    def run_arc(self):
      from ARC.classifier import SeqClassifier
      return SeqClassifier().mro

  shipped.chmod(0o444)
  package.chmod(0o555)
  try:
    with pytest.raises(PermissionError):
      SourceProcessor().run_arc()                       # dev, before
    scratch = tmp_path / 'scratch'
    scratch.mkdir()
    arc_cache_in(types.SimpleNamespace(SourceProcessor=SourceProcessor), scratch)
    assert SourceProcessor().run_arc() == 'Label,Sequence\nA,MKV\n'
    assert SourceProcessor().run_arc() == 'Label,Sequence\nA,MKV\n'     # twice: wrapped once
    assert (scratch / 'MRO_Gdomain.csv').read_text() == shipped.read_text()
  finally:
    package.chmod(0o755)
    shipped.chmod(0o644)


def _edit_dump(root, table, edit):
  """Rewrite one table of the fixture IEDB dump: edit(header, rows) -> rows."""
  path = root / 'iedb_dump' / f'{table}.tsv.gz'
  with gzip.open(path, 'rt', newline='') as handle:
    rows = list(csv.reader(handle, delimiter='\t'))
  rows = [rows[0]] + edit(rows[0], rows[1:])
  with gzip.open(path, 'wt', newline='') as handle:
    csv.writer(handle, delimiter='\t', lineterminator='\n').writerows(rows)


def _pad(column, accession, padded):
  def edit(header, rows):
    i = header.index(column)
    for row in rows:
      if row[i] == accession:
        row[i] = padded
    return rows
  return edit


@needs_aligners
def test_padded_accessions_are_trimmed_at_load(real):
  """Prod weekly 2026-12-27 (hotfix 051c402): IEDB held source ' A4TIF8' with a leading space,
  BLAST reported the query as 'A4TIF8', and assign died in select_top_proteins. Both tables
  are trimmed when species_data loads them, as DataFetcher now does."""
  import polars as pl
  _edit_dump(real.root, 'source', _pad('accession', 'WP_012925058.1', ' WP_012925058.1'))
  _edit_dump(real.root, 'object', _pad('mol2_accession', 'WP_012925058.1', ' WP_012925058.1'))
  code, out = real('run', 'assign', '--species', '108')
  assert code == 0, out
  slice_ = _artifact(real.home, 'species_data') / 'species' / '108'
  assert pl.read_parquet(slice_ / 'sources.parquet')['Source Accession'].to_list() == ['WP_012925058.1']
  assert pl.read_parquet(slice_ / 'peptides.parquet')['Source Accession'].to_list() == ['WP_012925058.1']
  rows = pl.read_csv(_artifact(real.home, 'assign', '108') / 'result' / 'peptide-assignments.tsv', separator='\t')
  assert rows['Source Accession'].to_list() == ['WP_012925058.1']
  assert rows['Source Assigned Protein ID'].to_list()[0]


def test_a_padded_twin_of_a_clean_source_is_dropped(real):
  """Prod: C9JME2.2 exists as one source and again, padded, as another; keeping both
  would double that source once trimmed."""
  import polars as pl

  def twin(header, rows):
    i, sid = header.index('accession'), header.index('source_id')
    (clean,) = [r for r in rows if r[i] == 'WP_012925058.1']
    padded = list(clean)
    padded[i], padded[sid] = ' WP_012925058.1', '99999999'
    return rows + [padded]
  _edit_dump(real.root, 'source', twin)
  code, out = real('run', 'species_data')
  assert code == 0, out
  sources = pl.read_parquet(_artifact(real.home, 'species_data') / 'species' / '108' / 'sources.parquet')
  assert sources['Source Accession'].to_list() == ['WP_012925058.1']
  assert sources['Source ID'].to_list() != [99999999]
