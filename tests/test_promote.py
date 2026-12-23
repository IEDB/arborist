"""Guards on the only script that writes outside arborist-dev."""

import os
import re
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parent.parent / 'ops' / 'uniprot-cron' / 'promote-to-prod.sh'
SOURCE = SCRIPT.read_text()


def run(*args, fake_hostname=None, shim_dir=None):
  """Run the script. fake_hostname puts a `hostname` first on PATH, so the host gate
  sees that name wherever the suite runs (on arborist-dev the real gate passes and
  the next refusal, root, would fire instead)."""
  env = os.environ.copy()
  if fake_hostname:
    shim = shim_dir / 'hostname'
    shim.write_text(f'#!/bin/sh\necho {fake_hostname}\n')
    shim.chmod(0o755)
    env['PATH'] = f'{shim_dir}{os.pathsep}{env["PATH"]}'
  return subprocess.run(['bash', str(SCRIPT), *args], capture_output=True, text=True, env=env)


def test_refuses_without_an_explicit_mode():
  """No accidental promotion from a bare invocation."""
  result = run()
  assert result.returncode != 0
  assert '--dry-run' in result.stderr and '--confirm' in result.stderr


def test_refuses_off_the_build_host(tmp_path):
  result = run('--confirm', fake_hostname='some-other-box.example.org', shim_dir=tmp_path)
  assert result.returncode != 0
  assert 'refusing: not arborist-dev.lji.org (this is some-other-box.example.org)' in result.stderr


def test_host_gate_precedes_every_remote_write():
  """The gate must come before ssh, rsync and the snapshot, in source order."""
  gate = SOURCE.index('BUILD_HOST_FQDN=')
  for command in ('rsync ', 'ssh "${SSH_OPTS', 'cp -al'):
    assert gate < SOURCE.index(command), f'{command} appears before the host gate'


def test_gate_requires_clean_diff_or_explicit_approval():
  assert 'last_gate_exit' in SOURCE
  assert 'APPROVED-$release' in SOURCE
  # the refusal has to tell you how to approve, or the token is folklore
  assert 'mv $STATE_DIR/HOLD-$release' in SOURCE


def test_prod_sync_copies_whole_species_dirs_and_never_deletes():
  """Prod-only files must survive, in the sync and in the checksum verification."""
  code = [l for l in SOURCE.splitlines() if not l.strip().startswith('#')]
  assert not any('--delete' in l for l in code)
  prod_sync = next(l for l in code
                   if 'PROD_HOST:$PROD_SPECIES/' in l and l.strip().startswith('rsync'))
  assert '$SPECIES_DIR/' in prod_sync
  assert '--exclude-from="$exclude_file"' in prod_sync
  verify = next(l for l in code if 'differs ' in l and 'PROD_HOST:$PROD_SPECIES/' in l)
  assert '--exclude-from="$exclude_file"' in verify


def test_snapshot_is_hardlinked_and_dropped_on_success():
  """A copy would need 83G of the 104G free on prod; hardlinks need none."""
  assert 'cp -al' in SOURCE
  assert 'cp -a ' not in SOURCE
  assert re.search(r'rm -rf .\$snapshot', SOURCE)
  # dropped only after both verifications
  assert SOURCE.index('verifying pepmatch') < SOURCE.index('dropping snapshot')


def test_pepmatch_sync_cannot_leave_a_torn_index():
  """A reader mmapping a half-written .pepidx is the failure mode to avoid."""
  pepmatch_block = SOURCE[SOURCE.index('pepmatch_rsync=('):SOURCE.index('# --- verify')]
  assert '--temp-dir=' in pepmatch_block
  assert '--inplace' not in SOURCE
  assert '--partial ' not in SOURCE  # --partial-dir on the prod tree is fine


def test_pepmatch_uses_the_existing_key():
  """Reuse dmarrama's key rather than minting a second credential."""
  assert 'PEPMATCH_KEY=/home/dmarrama/.ssh/pepmatch_curation_rsa' in SOURCE
  assert 'IdentitiesOnly=yes' in SOURCE
  assert 'BatchMode=yes' in SOURCE


def test_indexes_are_flattened_for_pepmatch():
  """Destination is one flat directory: <taxon>_<k>mers.pepidx."""
  assert '${taxon}_${kmer}.pepidx' in SOURCE
  assert 'proteome_*mers.pepidx' in SOURCE


def test_failure_after_prod_sync_keeps_the_rollback_point():
  for message in ('prod rsync failed', 'pepmatch rsync failed', 'prod differs after sync'):
    line = next(l for l in SOURCE.splitlines() if message in l)
    assert 'snapshot' in line, f'{message} does not mention the rollback point'


@pytest.mark.parametrize('taxon', [9606, 10090, 10116, 9612, 9796, 9823, 9913, 9986])
def test_three_mer_species_list(taxon):
  from protein_tree.preprocess_3mers import THREE_MER_SPECIES
  assert taxon in THREE_MER_SPECIES


def test_three_mer_list_is_exactly_the_eight_served():
  from protein_tree.preprocess_3mers import THREE_MER_SPECIES, K
  assert len(THREE_MER_SPECIES) == 8
  assert K == 3


def test_three_mer_build_skips_current_indexes(tmp_path):
  from protein_tree.preprocess_3mers import needs_build, index_path
  species = tmp_path / '9606'
  species.mkdir()
  fasta = species / 'proteome.fasta'
  fasta.write_text('>a\nMK\n')

  assert needs_build(species) is True

  index = index_path(species)
  index.write_text('x')
  import os
  os.utime(index, (fasta.stat().st_mtime + 10, fasta.stat().st_mtime + 10))
  assert needs_build(species) is False
  assert needs_build(species, force=True) is True


def test_three_mer_build_skips_empty_proteomes(tmp_path):
  """An EMPTY species has nothing to index; that is not an error."""
  from protein_tree.preprocess_3mers import needs_build
  species = tmp_path / '1234'
  species.mkdir()
  (species / 'proteome.fasta').write_text('')
  assert needs_build(species) is False


# ---- end to end against local temp dirs: ssh is faked, paths are redirected ----


def _stage_promote(tmp_path):
  """A copy of the script pointed at tmp dirs, plus shims for hostname, id, ssh and the
  venv python. The fake ssh drops its options and the host, then runs the command
  locally, so rsync's remote side is a local rsync --server."""
  dev = tmp_path / 'dev'
  prod = tmp_path / 'prod' / 'species'
  pepmatch = tmp_path / 'pepmatch'
  state = tmp_path / 'state'
  logs = tmp_path / 'logs'
  bin_dir = tmp_path / 'bin'
  key = tmp_path / 'key'
  for d in (dev / 'build' / 'species', dev / '_venv' / 'bin', prod, pepmatch, state, logs, bin_dir):
    d.mkdir(parents=True)
  key.write_text('x')
  (state / 'state.json').write_text('{"last_seen_release": "2026_04", "last_gate_exit": 0}')

  shims = {
    'hostname': 'echo arborist-dev.lji.org',
    'id': 'echo 0',
    'ssh': ('while [ $# -gt 0 ]; do case "$1" in -o|-i|-l|-p) shift 2;; -*) shift;; *) break;; esac; done\n'
           'shift\nexec sh -c "$*"'),
  }
  for name, body in shims.items():
    (bin_dir / name).write_text(f'#!/bin/sh\n{body}\n')
    (bin_dir / name).chmod(0o755)
  (dev / '_venv' / 'bin' / 'python').write_text('#!/bin/sh\nexit 0\n')
  (dev / '_venv' / 'bin' / 'python').chmod(0o755)

  script = SOURCE
  for old, new in (
    ('\nREPO=/mnt/data/arborist\n', f'\nREPO={dev}\n'),
    ('\nSTATE_DIR=/var/lib/arborist-uniprot-watch\n', f'\nSTATE_DIR={state}\n'),
    ('\nLOG_DIR=/var/log/arborist-uniprot\n', f'\nLOG_DIR={logs}\n'),
    ('\nPROD_SPECIES=/mnt/data/arborist/build/species\n', f'\nPROD_SPECIES={prod}\n'),
    ('\nPEPMATCH_DIR=/media/data/pepmatch/proteomes\n', f'\nPEPMATCH_DIR={pepmatch}\n'),
    ('\nPEPMATCH_KEY=/home/dmarrama/.ssh/pepmatch_curation_rsa\n', f'\nPEPMATCH_KEY={key}\n'),
  ):
    assert old in script, f'script no longer contains {old.strip()}; update the test'
    script = script.replace(old, new)
  staged = tmp_path / 'promote.sh'
  staged.write_text(script)
  return staged, bin_dir, dev / 'build' / 'species', prod, pepmatch, logs


def _put(root, taxon, files, age=0):
  """age: seconds in the past for every file's mtime. Prod files are made old so rsync's
  size+mtime quick check cannot mistake a same-size dev file for an up-to-date one."""
  (root / taxon).mkdir(parents=True, exist_ok=True)
  for name, text in files.items():
    path = root / taxon / name
    path.write_text(text)
    if age:
      stamp = path.stat().st_mtime - age
      os.utime(path, (stamp, stamp))


def _promote(tmp_path, mode):
  staged, bin_dir, dev, prod, pepmatch, logs = _stage_promote(tmp_path)
  # dev: a normal species, and three dev-empty ones
  _put(dev, '9606', {'proteome.fasta': '>new\nMK\n', 'proteome_5mers.pepidx': 'NEWIDX',
                     'species-data.tsv': 'new'})
  _put(dev, '1111', {'proteome.fasta': '', 'species-data.tsv': 'dev-1111'})
  _put(dev, '2222', {'proteome.fasta': ''})
  _put(dev, '3333', {'proteome.fasta': '', 'species-data.tsv': 'dev-3333'})
  # prod: old 9606 with a prod-only file; 1111 non-empty; 3333 empty; 4444 only on prod
  _put(prod, '9606', {'proteome.fasta': '>old\nAA\n', 'proteome_5mers.pepidx': 'OLDIDX',
                      'species-data.tsv': 'old', 'extra.txt': 'prod only'}, age=86400)
  _put(prod, '1111', {'proteome.fasta': '>old1111\nAA\n', 'proteome_5mers.pepidx': 'OLD1111',
                      'species-data.tsv': 'prod-1111'}, age=86400)
  _put(prod, '3333', {'proteome.fasta': ''}, age=86400)
  _put(prod, '4444', {'proteome.fasta': '>only\nAA\n'}, age=86400)
  env = os.environ.copy()
  env['PATH'] = f'{bin_dir}{os.pathsep}{env["PATH"]}'
  result = subprocess.run(['bash', str(staged), mode], capture_output=True, text=True, env=env)
  return result, dev, prod, pepmatch, logs


@pytest.fixture
def promoted(tmp_path):
  result, dev, prod, pepmatch, logs = _promote(tmp_path, '--confirm')
  assert result.returncode == 0, result.stdout + result.stderr
  return result, prod, pepmatch, logs


def test_prod_only_files_survive_the_promote(promoted):
  _, prod, _, _ = promoted
  assert (prod / '9606' / 'extra.txt').read_text() == 'prod only'
  assert (prod / '4444' / 'proteome.fasta').read_text() == '>only\nAA\n'


def test_normal_species_is_replaced_whole_including_the_index(promoted):
  _, prod, _, _ = promoted
  assert (prod / '9606' / 'proteome.fasta').read_text() == '>new\nMK\n'
  assert (prod / '9606' / 'proteome_5mers.pepidx').read_text() == 'NEWIDX'
  assert (prod / '9606' / 'species-data.tsv').read_text() == 'new'


def test_dev_empty_species_with_nonempty_prod_is_left_untouched(promoted):
  result, prod, _, logs = promoted
  assert (prod / '1111' / 'proteome.fasta').read_text() == '>old1111\nAA\n'
  assert (prod / '1111' / 'proteome_5mers.pepidx').read_text() == 'OLD1111'
  assert (prod / '1111' / 'species-data.tsv').read_text() == 'prod-1111'  # dev's must not land
  assert '1 species left untouched on prod: 1111' in result.stdout
  skip_list = (logs / 'promote-skipped-species-2026_04.txt').read_text().splitlines()
  assert '/1111/' in skip_list and len(skip_list) == 2  # one header comment, one pattern


def test_dev_empty_species_prod_lacks_or_has_empty_still_syncs(promoted):
  _, prod, _, _ = promoted
  assert (prod / '2222' / 'proteome.fasta').read_text() == ''  # created
  assert (prod / '3333' / 'species-data.tsv').read_text() == 'dev-3333'  # replaced


def test_pepmatch_still_receives_the_indexes(promoted):
  _, _, pepmatch, _ = promoted
  assert (pepmatch / '9606_5mers.pepidx').read_text() == 'NEWIDX'


def test_dry_run_prints_the_skip_list_and_writes_nothing(tmp_path):
  result, dev, prod, pepmatch, logs = _promote(tmp_path, '--dry-run')
  assert result.returncode == 0, result.stdout + result.stderr
  assert '1 species left untouched on prod: 1111' in result.stdout
  assert (prod / '9606' / 'proteome.fasta').read_text() == '>old\nAA\n'
  assert not (prod / '2222').exists()
  assert list(logs.iterdir()) == []
  # pepmatch-curation has no .staging dir before the first real run (seen 2026-12-23);
  # the dry run must neither need it nor create it.
  assert list(pepmatch.iterdir()) == []
  assert list(dev.parent.glob('.pepidx-promote.*')) == []  # staging hardlinks cleaned up
