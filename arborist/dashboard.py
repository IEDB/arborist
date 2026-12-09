"""The dashboard: Arborist over time, from the ledger only. Read-only, static HTML.

Shows what is published where, recent runs with their verdicts, TOTAL metrics
across runs (with a small trend line) and per-stage time and peak memory
across runs. Runs tagged `golden` are listed but left out of the trends.
"""

import html

from .metrics import TOTAL
from .report import CSS, _dur, _num, seconds_between


def _e(value):
  return html.escape(str(value))


def _spark(values, width=160, height=28):
  points = [v for v in values if v is not None]
  if len(points) < 2:
    return ''
  lo, hi = min(points), max(points)
  span = (hi - lo) or 1.0
  step = width / (len(values) - 1)
  coords = [f'{i * step:.1f},{height - 2 - (v - lo) / span * (height - 4):.1f}'
            for i, v in enumerate(values) if v is not None]
  return (f'<svg width="{width}" height="{height}" viewBox="0 0 {width} {height}">'
          f'<polyline fill="none" stroke="#1565c0" stroke-width="1.5" points="{" ".join(coords)}"/></svg>')


def collect_dashboard(home, limit=30, env=None):
  ledger = home.ledger
  where, args = ('WHERE env=?', (env,)) if env else ('', ())
  runs = [dict(r) for r in ledger.q(
    f'SELECT * FROM runs {where} ORDER BY started DESC, rowid DESC LIMIT ?', *args, limit)]
  for run in runs:
    run['tags'] = ledger.tags(run['id'])
    gate = ledger.gate(run['id'])
    run['level'] = 'RED' if run['status'] != 'done' else (gate['level'] if gate else 'GREEN')
    run['duration'] = seconds_between(run['started'], run['ended'])
  trend_runs = [r for r in reversed(runs)
                if r['status'] == 'done' and 'golden' not in r['tags'] and r['kind'] in ('weekly', 'refresh')]
  totals = {}
  for run in trend_runs:
    for row in ledger.q('SELECT metric, value FROM metrics WHERE run_id=? AND species=?', run['id'], TOTAL):
      totals.setdefault(row['metric'], {})[run['id']] = row['value']
  stage_rows = {}
  for run in trend_runs[-10:]:
    for row in ledger.q("SELECT stage, SUM(seconds) s, MAX(peak_rss_kb) rss FROM jobs "
                        "WHERE run_id=? AND status='built' GROUP BY stage", run['id']):
      stage_rows.setdefault(row['stage'], {})[run['id']] = (row['s'], row['rss'])
  return {'runs': runs, 'trend_runs': [r['id'] for r in trend_runs], 'totals': totals,
          'stages': stage_rows, 'published': [dict(r) for r in ledger.published()]}


def write_dashboard(home, limit=30):
  d = collect_dashboard(home, limit)
  labels = home.pipeline.metric_labels
  parts = [f'<!doctype html><meta charset="utf-8"><title>Arborist dashboard</title><style>{CSS}</style>',
           '<h1>Arborist</h1>']
  if d['published']:
    parts.append('<p>' + ' · '.join(
      f'<b>{_e(p["env"])}/{_e(p["slot"])}</b>: <a href="../runs/{_e(p["run_id"])}/report.html">{_e(p["run_id"])}</a>'
      f' <span class="muted">({_e(p["at"])})</span>' for p in d['published']) + '</p>')
  else:
    parts.append('<p class="muted">Nothing published yet.</p>')

  parts.append('<h2>Runs</h2><table><tr><th>run</th><th>verdict</th><th>status</th><th>tags</th>'
               '<th>started</th><th>duration</th></tr>')
  for r in d['runs']:
    parts.append(f'<tr><td><a href="../runs/{_e(r["id"])}/report.html">{_e(r["id"])}</a></td>'
                 f'<td><span class="v {r["level"]}">{r["level"]}</span></td><td>{_e(r["status"])}</td>'
                 f'<td>{_e(", ".join(r["tags"]))}</td><td>{_e(r["started"])}</td>'
                 f'<td class="n">{_e(_dur(r["duration"]))}</td></tr>')
  parts.append('</table>')

  if d['totals']:
    ids = d['trend_runs']
    parts.append('<h2>Totals over time</h2><table><tr><th>metric</th><th>trend</th>'
                 + ''.join(f'<th>{_e(i)}</th>' for i in ids[-6:]) + '</tr>')
    for metric, values in sorted(d['totals'].items()):
      series = [values.get(i) for i in ids]
      parts.append(f'<tr><td>{_e(labels.get(metric, metric))}</td><td>{_spark(series)}</td>'
                   + ''.join(f'<td class="n">{_e(_num(values.get(i)))}</td>' for i in ids[-6:]) + '</tr>')
    parts.append('</table>')

  if d['stages']:
    ids = d['trend_runs'][-10:]
    parts.append('<h2>Stage time and peak memory (built jobs)</h2><table><tr><th>stage</th>'
                 + ''.join(f'<th>{_e(i)}</th>' for i in ids[-6:]) + '</tr>')
    for stage in home.pipeline.order():
      if stage not in d['stages']:
        continue
      cells = []
      for i in ids[-6:]:
        secs, rss = d['stages'][stage].get(i, (None, None))
        cells.append('<td class="n">' + ('-' if secs is None else
                     f'{_e(_dur(secs))}<br><span class="muted">{(rss or 0) / 1024:,.0f} MiB</span>') + '</td>')
      parts.append(f'<tr><td>{_e(stage)}</td>{"".join(cells)}</tr>')
    parts.append('</table>')

  out_dir = home.root / 'dashboard'
  out_dir.mkdir(exist_ok=True)
  path = out_dir / 'index.html'
  path.write_text('\n'.join(parts) + '\n')
  return path
