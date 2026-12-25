"""Metrics schema, run tags, gate verdicts, the run report and the dashboard."""

import sqlite3

import pytest

from arborist.config import load
from arborist.metrics import MetricsError, read_metrics, write_metrics
from arborist.report import collect, subject
from arborist.runner import Home


def _home(ws):
  return Home(load(ws.root / 'arborist.toml'))


def test_metrics_file_round_trip_and_validation(tmp_path):
  path = tmp_path / 'metrics.tsv'
  write_metrics(path, [('TOTAL', 'proteins', 3), ('9606', 'proteins', 1.5)])
  schema, rows = read_metrics(path)
  assert schema == 1 and rows == [('TOTAL', 'proteins', 3.0), ('9606', 'proteins', 1.5)]

  path.write_text('species\tmetric\tvalue\nTOTAL\tx\t1\n')
  with pytest.raises(MetricsError, match='first line must be'):
    read_metrics(path)
  path.write_text('#arborist-metrics schema=1\nspecies\tmetric\tvalue\nTOTAL\tx\tmany\n')
  with pytest.raises(MetricsError, match="value 'many' is not a number"):
    read_metrics(path)


def test_first_run_is_green_and_establishes_the_baseline(ws):
  code, out = ws.cli('run', 'weekly')
  assert code == 0 and 'gate    GREEN' in out
  code, out = ws.cli('report')
  first = out.splitlines()[0]
  assert first.startswith('[TEST] Arborist 2') and 'GREEN - baseline established' in first
  assert 'Proteins assigned' in out


def test_second_run_compares_with_the_first_and_a_drop_turns_red(ws):
  assert ws.cli('run', 'weekly')[0] == 0
  taxa = ws.root / 'taxa.tsv'
  taxa.write_text('\n'.join(taxa.read_text().splitlines()[:-1]) + '\n')   # lose one species of three
  code, out = ws.cli('run', 'weekly')
  assert code == 0 and 'gate    RED' in out
  code, out = ws.cli('report')
  assert 'RED - TOTAL proteins 3 -> 2' in out.splitlines()[0]
  assert 'metrics (vs ' in out and '-33.33%' in out
  assert 'largest species changes' in out
  assert any(line.split()[:1] == ['1773'] and line.rstrip().endswith('-') for line in out.splitlines())


def test_failed_run_report_is_red_and_says_where(ws):
  ws.fail('proteome', '10090')
  assert ws.cli('run', 'weekly')[0] == 1
  home = _home(ws)
  run_id = home.ledger.latest_run()['id']
  data = collect(home, run_id)
  assert data['level'] == 'RED'
  assert subject(data).endswith('RED - run failed at proteome [10090]')
  html = (home.runs / run_id / 'report.html').read_text()
  assert 'class="v RED"' in html and 'UniProt said no for 10090' in html


def test_golden_runs_are_tagged_and_never_a_baseline(ws):
  assert ws.cli('run', 'weekly', '--tag', 'golden')[0] == 0
  assert ws.cli('run', 'weekly')[0] == 0
  home = _home(ws)
  runs = [r['id'] for r in home.ledger.q('SELECT id FROM runs ORDER BY rowid')]
  assert 'golden' in home.ledger.tags(runs[0])
  assert home.ledger.baseline(runs[1]) is None
  assert home.ledger.gate(runs[1])['findings'] == ['baseline established: nothing to compare with']


def test_metric_schema_change_is_never_compared(ws):
  assert ws.cli('run', 'weekly')[0] == 0
  assert ws.cli('run', 'weekly')[0] == 0
  home = _home(ws)
  first, second = [r['id'] for r in home.ledger.q('SELECT id FROM runs ORDER BY rowid')]
  home.ledger.db.execute('UPDATE metrics SET schema=2 WHERE run_id=?', (second,))
  home.ledger.db.execute('DELETE FROM gates')
  data = collect(home, second)
  assert data['note'] == 'metrics schema changed (1 -> 2): no comparison'
  assert all(t['prev'] is None for t in data['totals'])


def test_dashboard_shows_runs_published_and_trends(ws):
  assert ws.cli('run', 'weekly')[0] == 0
  assert ws.cli('run', 'weekly', '--tag', 'golden')[0] == 0
  assert ws.cli('run', 'weekly')[0] == 0
  code, out = ws.cli('dashboard')
  assert code == 0
  html = (ws.home / 'dashboard' / 'index.html').read_text()
  assert html.count('report.html') >= 3
  assert 'Totals over time' in html and 'Proteins assigned' in html and '<svg' in html
  db = sqlite3.connect(ws.home / 'state.db')
  golden = db.execute("SELECT run_id FROM run_tags WHERE tag='golden'").fetchone()[0]
  totals_section = html.split('Totals over time')[1].split('</table>')[0]
  assert golden not in totals_section                     # golden replays stay out of trends


class FakeSMTP:
  sent = []
  fail = False

  def __init__(self, host, port, timeout=None):
    if FakeSMTP.fail:
      raise ConnectionRefusedError('relay down')

  def __enter__(self):
    return self

  def __exit__(self, *exc):
    return False

  def send_message(self, message):
    FakeSMTP.sent.append(message)


def test_one_mail_per_run_with_the_verdict_as_subject(ws, monkeypatch):
  import smtplib
  monkeypatch.setattr(smtplib, 'SMTP', FakeSMTP)
  FakeSMTP.sent, FakeSMTP.fail = [], False
  ws.fail('proteome', '10090')
  assert ws.cli('run', 'weekly')[0] == 1                       # no [notify] to: no mail
  assert FakeSMTP.sent == []

  config = ws.root / 'arborist.toml'
  config.write_text(config.read_text() + '\n[notify]\nto = ["dan@example.org"]\n')
  code, out = ws.cli('resume')                                 # fails again, now with a mail
  assert code == 1
  (message,) = FakeSMTP.sent
  assert message['Subject'].startswith('[TEST] Arborist') and 'RED - run failed at proteome [10090]' in message['Subject']
  assert message['X-Priority'] == '1'
  body = message.get_body(('plain',)).get_content()
  assert 'UniProt said no for 10090' in body and 'arborist resume' in body
  assert any(part.get_filename().endswith('.html') for part in message.iter_attachments())

  FakeSMTP.fail = True
  ws.fail('proteome', '10090', on=False)
  code, out = ws.cli('resume')
  assert code == 0 and 'warning: run mail not sent' in out     # mail trouble never fails the run


def test_heartbeat_fails_when_no_weekly_run_finished_recently(ws):
  from datetime import datetime, timedelta
  from arborist.config import load
  from arborist.notify import heartbeat
  from arborist.runner import Home
  code, out = ws.cli('heartbeat')
  assert code == 1 and 'STALE: no finished weekly/refresh run in test at all' in out
  assert ws.cli('rerun', 'combine')[0] == 0                       # a rerun is not a weekly build
  assert ws.cli('heartbeat')[0] == 1
  assert ws.cli('run', 'weekly')[0] == 0
  code, out = ws.cli('heartbeat')
  assert code == 0 and out.startswith('ok: ')
  lines = []
  later = datetime.now().astimezone() + timedelta(days=9)
  assert heartbeat(Home(load(ws.root / 'arborist.toml')), now=later, out=lines.append) == 1
  assert 'more than 8 days ago' in lines[0]
