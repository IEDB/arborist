"""Remote publish to the dev host, and the rules that keep prod out of reach.

A fake `ssh` on PATH runs the remote side on this machine (rsync then talks to a
local `rsync --server` through it), and logs every host it was asked to reach.
"""

import os
import shutil
import sqlite3
import stat

import pytest

from arborist.safety import SafetyError, remote_target

pytestmark = pytest.mark.skipif(not shutil.which('rsync'), reason='needs rsync')

FAKE_SSH = """#!/bin/bash
while [[ "$1" == -* ]]; do case "$1" in -[olpiFJ]) shift 2 ;; *) shift ;; esac; done
echo "${1#*@}" >> "$FAKE_SSH_LOG"; shift
if [ $# -eq 1 ]; then exec bash -c "$1"; else exec "$@"; fi
"""

# rsync wrapper that damages one transferred file on the receiving side (a bad copy)
CORRUPTING_RSYNC = """#!/bin/bash
{real} "$@"; rc=$?
if [ -n "$FAKE_RSYNC_CORRUPT" ] && [[ " $* " != *" --server "* ]]; then
  for last; do :; done; dest="${{last#*:}}"
  f=$(find "$dest" -type f -name '*.tsv' | head -1); chmod u+w "$f"; echo damaged >> "$f"
fi
exit $rc
"""


@pytest.fixture
def remote(ws, monkeypatch):
  fake = ws.root / 'fakebin'
  fake.mkdir()
  (fake / 'ssh').write_text(FAKE_SSH)
  (fake / 'rsync').write_text(CORRUPTING_RSYNC.format(real=shutil.which('rsync')))
  for tool in ('ssh', 'rsync'):
    (fake / tool).chmod(0o755)
  monkeypatch.setenv('PATH', f'{fake}{os.pathsep}{os.environ["PATH"]}')
  monkeypatch.setenv('FAKE_SSH_LOG', str(ws.root / 'ssh.log'))
  root = ws.root / 'remote'
  return root, f'dmarrama@arborist-dev:{root}'


def _runs(ws):
  return [r[0] for r in sqlite3.connect(ws.home / 'state.db').execute('SELECT id FROM runs ORDER BY rowid')]


def test_publish_to_the_dev_host_verifies_links_and_rolls_back(ws, remote):
  root, target = remote
  assert ws.cli('run', 'weekly')[0] == 0
  first = _runs(ws)[-1]
  code, out = ws.cli('publish', first, '--to', 'test', '--remote', target)
  assert code == 0, out
  assert 'sha256 verified on the remote' in out
  live = root / 'test' / 'latest'
  assert os.readlink(live) == f'runs/{first}'
  assert (live / 'all.tsv').read_text() == (ws.home / 'published' / 'test' / 'latest' / 'all.tsv').read_text()
  assert not os.access(live / 'all.tsv', os.W_OK)                        # read-only on the remote

  taxa = ws.root / 'taxa.tsv'
  taxa.write_text(taxa.read_text().replace('1773\tM. tuberculosis', '1773\tM. tb'))   # same rows downstream
  assert ws.cli('run', 'weekly')[0] == 0
  second = _runs(ws)[-1]
  code, out = ws.cli('publish', second, '--to', 'test', '--remote', target)
  assert code == 0, out
  assert os.readlink(live) == f'runs/{second}' and os.readlink(root / 'test' / 'previous') == f'runs/{first}'
  a, b = root / 'test' / 'runs' / first / 'all.tsv', root / 'test' / 'runs' / second / 'all.tsv'
  assert a.read_bytes() == b.read_bytes() and os.stat(a).st_ino == os.stat(b).st_ino   # unchanged: hard link

  code, out = ws.cli('rollback', 'test', '--remote', target)
  assert code == 0 and os.readlink(live) == f'runs/{first}', out
  assert set((ws.root / 'ssh.log').read_text().split()) == {'arborist-dev'}
  kinds = [r[0] for r in sqlite3.connect(ws.home / 'state.db').execute('SELECT kind FROM events ORDER BY rowid')]
  assert kinds.count('publish-remote') == 2 and kinds[-1] == 'rollback-remote'


def test_a_bad_copy_is_never_switched_live(ws, remote, monkeypatch):
  root, target = remote
  assert ws.cli('run', 'weekly')[0] == 0
  run_id = _runs(ws)[-1]
  monkeypatch.setenv('FAKE_RSYNC_CORRUPT', '1')
  code, out = ws.cli('publish', run_id, '--to', 'test', '--remote', target)
  assert code == 2 and 'does not match' in out and 'nothing was switched' in out, out
  assert not (root / 'test' / 'latest').exists()
  assert not (root / 'test' / 'runs' / run_id).exists()

  monkeypatch.delenv('FAKE_RSYNC_CORRUPT')
  code, out = ws.cli('publish', run_id, '--to', 'test', '--remote', target)   # retry replaces the bad staging
  assert code == 0, out
  assert os.readlink(root / 'test' / 'latest') == f'runs/{run_id}'


@pytest.mark.parametrize('target, reason', [
  ('arborist.lji.org:/srv/arborist', "remote host 'arborist.lji.org' is not allowed"),
  ('dmarrama@arborist:/srv/arborist', "remote host 'arborist' is not allowed"),       # ssh alias of prod
  ('arborist-dev:/mnt/data/arborist/build/proteins', 'inside the live tree /mnt/data/arborist'),
  ('arborist-dev:/mnt/data/arborist', 'inside the live tree /mnt/data/arborist'),
  ('arborist-dev:published', 'must be absolute'),
  ('arborist-dev:/home/x/../../mnt/data/arborist', 'without ".."'),
  ('arborist-dev', 'must look like [user@]host:/path'),
])
def test_remote_targets_other_than_dev_are_refused_before_anything_happens(ws, remote, target, reason):
  assert ws.cli('run', 'weekly')[0] == 0
  run_id = _runs(ws)[-1]
  code, out = ws.cli('publish', run_id, '--to', 'test', '--remote', target)
  assert code == 2 and reason in out, out
  assert not (ws.root / 'ssh.log').exists()                              # no host was contacted
  assert not (ws.home / 'published').exists()                            # nothing published locally either
  with pytest.raises(SafetyError):
    remote_target(target)
