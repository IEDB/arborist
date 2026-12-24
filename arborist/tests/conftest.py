import os
import signal
import subprocess
import sys
import time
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

  def hang(self, stage, item='-', on=True):
    marker = self.control / f'hang-{stage}-{item}'
    if on:
      marker.write_text('')
    else:
      marker.unlink(missing_ok=True)

  def spawn(self, *args):
    """The CLI in a process of its own, so a test can signal it like a real run."""
    env = dict(os.environ)
    env['PYTHONPATH'] = os.pathsep.join(filter(None, [str(REPO), env.get('PYTHONPATH')]))
    return subprocess.Popen([sys.executable, '-m', 'arborist', '--config', str(self.root / 'arborist.toml'), *args],
                            cwd=self.root, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)

  def wait_started(self, stage, item='-', timeout=60):
    """pid of a hanging job, once it has started."""
    marker = self.control / f'started-{stage}-{item}'
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
      text = marker.read_text() if marker.exists() else ''
      if text:
        return int(text)
      time.sleep(0.05)
    raise TimeoutError(f'{stage} [{item}] did not start')

  def kill_hanging_jobs(self):
    for marker in self.control.glob('started-*'):
      try:
        os.kill(int(marker.read_text()), signal.SIGKILL)
      except (ProcessLookupError, ValueError):
        pass


def alive(pid):
  """True while pid runs (a zombie waiting for an orphan reaper counts as gone)."""
  try:
    state = Path(f'/proc/{pid}/stat').read_text().rsplit(')', 1)[1].split()[0]
  except (FileNotFoundError, ProcessLookupError):
    return False
  return state != 'Z'


def wait_gone(pid, timeout=30):
  deadline = time.monotonic() + timeout
  while alive(pid):
    if time.monotonic() > deadline:
      raise TimeoutError(f'pid {pid} still alive')
    time.sleep(0.05)


@pytest.fixture
def ws(tmp_path, monkeypatch, capsys):
  (tmp_path / 'arborist.toml').write_text(CONFIG)
  (tmp_path / 'taxa.tsv').write_text(TAXA)
  (tmp_path / 'control').mkdir()
  monkeypatch.setenv('TOY_CONTROL', str(tmp_path / 'control'))
  monkeypatch.chdir(tmp_path)
  workspace = Workspace(tmp_path, capsys)
  yield workspace
  workspace.kill_hanging_jobs()          # jobs orphaned by a killed orchestrator never outlive the test
