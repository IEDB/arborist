"""`arborist watch`: the UniProt release watch's rules, with its state in the ledger. No network."""

from datetime import datetime, timedelta, timezone
from email.utils import format_datetime

import pytest

from arborist import watch as watch_module
from arborist.config import load
from arborist.runner import Home

T0 = datetime(2026, 12, 25, 6, 30, tzinfo=timezone.utc)


class UniProt:
  """What the three sources say; any of them can fail."""

  def __init__(self, release, last_modified=None):
    self.reldate = self.rest = self.metalink = release
    self.last_modified = last_modified
    self.down = False

  def fetchers(self):
    def reldate(etag):
      if self.down:
        raise watch_module.FetchError('ftp.uniprot.org: timed out')
      lm = format_datetime(self.last_modified) if self.last_modified else ''
      return {'not_modified': False, 'release': self.reldate, 'release_date': '04-Dec-2026',
              'etag': f'"{self.reldate}"', 'last_modified': lm}
    return {'reldate': reldate, 'rest': lambda: self.rest, 'metalink': lambda: self.metalink}


@pytest.fixture
def poll(ws):
  def run(uniprot, at, **kw):
    home = Home(load(ws.root / 'arborist.toml'))
    lines = []
    code = watch_module.watch(home, out=lines.append, fetch=uniprot.fetchers(), now=at, **kw)
    return code, '\n'.join(lines), home.ledger.watch_state('uniprot')
  return run


def test_baseline_then_known(poll):
  uniprot = UniProt('2026_04')
  code, out, state = poll(uniprot, T0)
  assert code == 0 and 'Adopted 2026_04 as the baseline' in out and state['last_seen_release'] == '2026_04'
  code, out, state = poll(uniprot, T0 + timedelta(days=7))
  assert 'No new release (still 2026_04)' in out


def test_a_new_release_is_confirmed_only_after_it_held_for_the_window(poll):
  uniprot = UniProt('2026_04')
  poll(uniprot, T0)
  uniprot.reldate = uniprot.rest = uniprot.metalink = '2026_05'
  uniprot.last_modified = T0 + timedelta(hours=1)                       # released just now
  code, out, state = poll(uniprot, T0 + timedelta(hours=2))
  assert '2026_05 sighted (was 2026_04)' in out and state['pending_release'] == '2026_05'
  code, out, state = poll(uniprot, T0 + timedelta(hours=20))
  assert '2026_05 still settling' in out and state['last_seen_release'] == '2026_04'
  code, out, state = poll(uniprot, T0 + timedelta(hours=50))
  assert code == 0 and 'UniProt 2026_05 is settled' in out
  assert 'arborist run refresh --uniprot 2026_05' in out and 'Nothing was built' in out
  assert state['last_seen_release'] == '2026_05' and state['pending_release'] is None


def test_a_release_already_old_enough_is_confirmed_in_one_poll(poll):
  uniprot = UniProt('2026_04')
  poll(uniprot, T0)
  uniprot.reldate = uniprot.rest = uniprot.metalink = '2026_05'
  uniprot.last_modified = T0 - timedelta(days=3)
  code, out, state = poll(uniprot, T0 + timedelta(hours=1))
  assert 'UniProt 2026_05 is settled (released 2026-12-22T06:30:00Z' in out


def test_disagreeing_sources_decide_nothing(poll):
  uniprot = UniProt('2026_04')
  poll(uniprot, T0)
  uniprot.reldate = uniprot.rest = '2026_05'                           # metalink still mirroring
  code, out, state = poll(uniprot, T0 + timedelta(hours=1))
  assert code == 0 and 'Sources disagree' in out and 'metalink=2026_04' in out
  assert state['last_seen_release'] == '2026_04' and state['pending_release'] is None


def test_a_failed_poll_exits_70_and_status_shows_it(ws, poll):
  uniprot = UniProt('2026_04')
  poll(uniprot, T0)
  uniprot.down = True
  code, out, state = poll(uniprot, T0 + timedelta(days=7))
  assert code == 70 and 'Release poll failed' in out and 'timed out' in state['last_poll_error']
  assert state['last_seen_release'] == '2026_04'                         # nothing forgotten
  code, out = ws.cli('status')
  assert 'watch      uniprot  2026_04' in out and 'last poll FAILED: ftp.uniprot.org: timed out' in out
