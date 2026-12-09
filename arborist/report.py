"""The run report: one page per run, generated from the ledger.

`text_report` is what `arborist report` prints (and what a mail would carry);
`write_report` writes runs/<id>/report.html.
"""

import html
import json


def _stage_rows(home, run_id):
  rows = home.ledger.q(
    'SELECT stage, status, COUNT(*) n, SUM(seconds) secs, MAX(peak_rss_kb) rss, MAX(mem_gb) mem '
    'FROM jobs WHERE run_id=? GROUP BY stage, status', run_id)
  stages = {}
  for r in rows:
    s = stages.setdefault(r['stage'], {'counts': {}, 'secs': 0.0, 'rss': 0, 'mem': r['mem']})
    s['counts'][r['status']] = r['n']
    s['secs'] += r['secs'] or 0
    s['rss'] = max(s['rss'], r['rss'] or 0)
    s['mem'] = max(s['mem'] or 0, r['mem'] or 0)
  return stages


def _verdict(home, run):
  if run['status'] != 'done':
    return 'RED', f'run {run["status"]}'
  return 'GREEN', 'run finished'


def text_report(home, run_id):
  run = home.ledger.run(run_id)
  manifest = json.loads(run['manifest'])
  level, reason = _verdict(home, run)
  lines = [f'[{run["env"].upper()}] Arborist {run_id} {level} - {reason}',
           f'started {run["started"]}  ended {run["ended"] or "-"}  code {manifest.get("code") or "?"}',
           'inputs  ' + '  '.join(f'{k}={v}' for k, v in sorted(manifest['resolved'].items()))]
  stages = _stage_rows(home, run_id)
  order = home.pipeline.order(manifest['stages'])
  lines.append('')
  for name in order:
    s = stages.get(name)
    if not s:
      lines.append(f'  {name:<16} not reached')
      continue
    counts = ', '.join(f'{k} {v}' for k, v in sorted(s['counts'].items()))
    peak = f'  peak {s["rss"] / 1024:.0f} MiB of {s["mem"]:g} GiB declared' if s['rss'] else ''
    lines.append(f'  {name:<16} {counts}  {s["secs"]:.1f}s{peak}')
  failed = home.ledger.q("SELECT * FROM jobs WHERE run_id=? AND status='failed'", run_id)
  for job in failed:
    label = job['stage'] + (f' [{job["item"]}]' if job['item'] else '')
    lines += ['', f'FAILED {label}', '  ' + (job['error'] or '').strip().replace('\n', '\n  '),
              f'  log {job["log"]}', f'  resume: arborist resume {run_id}']
  return '\n'.join(lines)


def write_report(home, run_id):
  path = home.runs / run_id / 'report.html'
  body = html.escape(text_report(home, run_id))
  path.write_text(f'<!doctype html><meta charset="utf-8"><title>Arborist {html.escape(run_id)}</title>'
                  f'<pre>{body}</pre>\n')
  return path
