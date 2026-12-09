import os
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
TOY = Path(__file__).resolve().parent / 'toy'
if str(REPO) not in sys.path:
  sys.path.insert(0, str(REPO))

from arborist.cli import main  # noqa: E402

CONFIG = f"""
[arborist]
env = "test"
home = "home"
pipeline = "toy_pipeline"
pipeline_path = ["{TOY}"]
memory_gb = 4
workers = 2

[source]
taxa = "taxa.tsv"
snapshot = "auto"
token = "/run/secrets/never-read-for-the-key"
"""

TAXA = 'species\tname\n9606\thuman\n10090\tmouse\n1773\tM. tuberculosis\n'


class Workspace:
  def __init__(self, root, capsys):
    self.root = root
    self.capsys = capsys
    self.control = root / 'control'
    self.home = root / 'home'

  def cli(self, *args):
    self.capsys.readouterr()
    code = main(['--config', str(self.root / 'arborist.toml'), *args])
    captured = self.capsys.readouterr()
    return code, captured.out + captured.err

  def executions(self):
    log = self.control / 'executions.log'
    return log.read_text().splitlines() if log.exists() else []

  def reset_executions(self):
    (self.control / 'executions.log').unlink(missing_ok=True)

  def fail(self, stage, item='-', on=True):
    marker = self.control / f'fail-{stage}-{item}'
    if on:
      marker.write_text('')
    else:
      marker.unlink(missing_ok=True)


@pytest.fixture
def ws(tmp_path, monkeypatch, capsys):
  (tmp_path / 'arborist.toml').write_text(CONFIG)
  (tmp_path / 'taxa.tsv').write_text(TAXA)
  (tmp_path / 'control').mkdir()
  monkeypatch.setenv('TOY_CONTROL', str(tmp_path / 'control'))
  monkeypatch.chdir(tmp_path)
  return Workspace(tmp_path, capsys)
