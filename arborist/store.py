"""Content-addressed artifact store with atomic commit.

Layout: <home>/store/<stage>/<item>/<key>/   (item is '_' for single-job stages)

A stage writes into a private temp directory. Only a complete, verified output
is renamed into its final path, so a directory under store/ is complete by
construction: no marker files, and a crash can never leave a half-written
artifact where the next run would trust it. Committed artifacts are read-only.
"""

import hashlib
import os
import shutil
import stat
import uuid
from pathlib import Path

NO_ITEM = '_'


def sha256_file(path, chunk=1 << 20):
  digest = hashlib.sha256()
  with open(path, 'rb') as handle:
    while block := handle.read(chunk):
      digest.update(block)
  return digest.hexdigest()


def file_manifest(root):
  """[[relative path, size, sha256], ...] for every file under root, sorted."""
  root = Path(root)
  files = []
  for path in sorted(p for p in root.rglob('*') if p.is_file()):
    files.append([str(path.relative_to(root)), path.stat().st_size, sha256_file(path)])
  return files


def _make_read_only(root):
  for dirpath, dirnames, filenames in os.walk(root):
    for name in filenames:
      os.chmod(os.path.join(dirpath, name), 0o444)
  for dirpath, dirnames, filenames in os.walk(root, topdown=False):
    os.chmod(dirpath, 0o555)


def _make_writable(root):
  for dirpath, dirnames, filenames in os.walk(root):
    os.chmod(dirpath, stat.S_IRWXU)
    for name in filenames:
      os.chmod(os.path.join(dirpath, name), stat.S_IRUSR | stat.S_IWUSR)


def remove_tree(root):
  if Path(root).exists():
    _make_writable(root)
    shutil.rmtree(root)


class Store:
  def __init__(self, home):
    self.root = Path(home) / 'store'
    self.tmp = Path(home) / 'tmp'
    self.root.mkdir(parents=True, exist_ok=True)
    self.tmp.mkdir(parents=True, exist_ok=True)

  def path(self, stage, item, key):
    return self.root / stage / (item or NO_ITEM) / key

  def new_tmp(self):
    path = self.tmp / uuid.uuid4().hex
    path.mkdir()
    return path

  def clear_tmp(self):
    """Remove leftovers of interrupted jobs: output and scratch directories, and the
    job spec files a killed orchestrator never removed. Call only while holding the run lock."""
    for child in self.tmp.iterdir():
      if child.is_dir() and not child.is_symlink():
        remove_tree(child)
      else:
        child.unlink()

  def commit(self, tmp_dir, stage, item, key):
    """Atomically move a finished output into place; return its file manifest."""
    final = self.path(stage, item, key)
    files = file_manifest(tmp_dir)
    final.parent.mkdir(parents=True, exist_ok=True)
    if final.exists():
      remove_tree(tmp_dir)          # an identical key is already committed
      return file_manifest(final)
    os.rename(tmp_dir, final)       # a directory must be writable to move it to a new parent
    _make_read_only(final)
    return files

  def verify(self, stage, item, key, files):
    """Cheap presence check: directory exists and every recorded file has its size."""
    root = self.path(stage, item, key)
    if not root.is_dir():
      return False
    for rel, size, _ in files:
      path = root / rel
      if not path.is_file() or path.stat().st_size != size:
        return False
    return True

  def scan(self):
    """Yield (stage, item, key, path) for every committed artifact."""
    if not self.root.is_dir():
      return
    for stage_dir in sorted(p for p in self.root.iterdir() if p.is_dir()):
      for item_dir in sorted(p for p in stage_dir.iterdir() if p.is_dir()):
        for key_dir in sorted(p for p in item_dir.iterdir() if p.is_dir()):
          item = None if item_dir.name == NO_ITEM else item_dir.name
          yield stage_dir.name, item, key_dir.name, key_dir
