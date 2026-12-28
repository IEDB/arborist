"""The run report: one page per run, built only from the ledger.

`collect` gathers everything; `text_report` renders it for the terminal and
for mail; `write_report` renders runs/<id>/report.html. The verdict is one
line: [ENV] Arborist <run> <GREEN|YELLOW|RED> - <reason>.
"""

import html
import json
from datetime import datetime

from .metrics import TOTAL

LEVELS = ('GREEN', 'YELLOW', 'ORANGE', 'RED')


def seconds_between(start, end):
  if not start or not end:
    return None
  return (datetime.fromisoformat(end) - datetime.fromisoformat(start)).total_seconds()


def _stages(home, run_id, order):
  rows = home.ledger.q(
    'SELECT stage, status, COUNT(*) n, SUM(seconds) secs, MAX(peak_rss_kb) rss, MAX(mem_gb) mem '
    'FROM jobs WHERE run_id=? GROUP BY stage, status', run_id)
  found = {}
  for r in rows:
    s = found.setdefault(r['stage'], {'counts': {}, 'secs': 0.0, 'rss_kb': 0, 'mem_gb': 0.0})
    s['counts'][r['status']] = r['n']
    s['secs'] += r['secs'] or 0
    s['rss_kb'] = max(s['rss_kb'], r['rss'] or 0)
    s['mem_gb'] = max(s['mem_gb'], r['mem'] or 0)
  result = []
  for name in order:
    stage = home.pipeline.stages[name]
    s = found.get(name, {'counts': {}, 'secs': 0.0, 'rss_kb': 0, 'mem_gb': 0.0})
    s.update(name=name, description=stage.description, declared_gb=stage.mem_gb,
             over_budget=bool(s['rss_kb'] and s['rss_kb'] / 1048576 > stage.mem_gb))
    result.append(s)
  return result


def _metric_rows(current, baseline, labels):
  totals, changes = [], []
  keys = sorted(set(current) | set(baseline or {}))
  for species, metric in keys:
    now = current.get((species, metric))
    prev = (baseline or {}).get((species, metric))
    delta = None if now is None or prev is None else now - prev
    pct = None if delta is None or not prev else 100.0 * delta / prev
    row = {'species': species, 'metric': metric, 'label': labels.get(metric, metric),
           'prev': prev, 'now': now, 'delta': delta, 'pct': pct}
    if species == TOTAL:
      totals.append(row)
    elif baseline and prev != now:      # changed, appeared or disappeared
      changes.append(row)
  changes.sort(key=lambda r: -abs(r['pct'] if r['pct'] is not None else 1e9))
  return totals, changes


def collect(home, run_id):
  ledger = home.ledger
  run = ledger.run(run_id)
  if run is None:
    raise KeyError(run_id)
  manifest = json.loads(run['manifest'])
  order = home.pipeline.order(manifest['stages'])
  gate = ledger.gate(run_id)
  failures = [dict(r) for r in ledger.q("SELECT * FROM jobs WHERE run_id=? AND status='failed'", run_id)]

  if run['status'] == 'running':
    counts = {r['status']: r['n']
              for r in ledger.q('SELECT status, COUNT(*) n FROM jobs WHERE run_id=? GROUP BY status', run_id)}
    level = 'RUNNING'
    reason = 'running: ' + ', '.join(f'{n} {s}' for s, n in sorted(counts.items())) + (
      f' (failed so far: {failures[0]["stage"]})' if failures else '')
  elif run['status'] != 'done':
    level = 'RED'
    if failures:
      f = failures[0]
      reason = f'run {run["status"]} at {f["stage"]}' + (f' [{f["item"]}]' if f['item'] else '')
    else:
      reason = f'run {run["status"]}'
  elif gate:
    level = gate['level']
    reason = gate['findings'][0] if gate['findings'] else 'no findings'
  else:
    level, reason = 'GREEN', 'finished (no gate in this target)'

  current, schema = ledger.metric_map(run_id)
  baseline_id = gate['baseline'] if gate else ledger.baseline(run_id)
  baseline, base_schema = ledger.metric_map(baseline_id) if baseline_id else ({}, None)
  note = ''
  if baseline_id and base_schema is not None and schema is not None and base_schema != schema:
    note = f'metrics schema changed ({base_schema} -> {schema}): no comparison'
    baseline = None
  totals, changes = _metric_rows(current, baseline, home.pipeline.metric_labels)

  outputs = []
  for name in manifest['stages']:
    for job in ledger.q("SELECT * FROM jobs WHERE run_id=? AND stage=? AND status IN ('built','reused')",
                        run_id, name):
      art = ledger.artifact(job['key'])
      if art:
        path = home.store.path(name, job['item'] or None, job['key'])
        for rel, size, sha in json.loads(art['files']):
          outputs.append({'stage': name, 'item': job['item'], 'file': rel, 'size': size,
                          'sha256': sha, 'path': str(path / rel)})

  published = {r['env'] + '/' + r['slot']: r['run_id'] for r in ledger.published()}
  slowest = [dict(r) for r in ledger.q(
    "SELECT stage, item, seconds, peak_rss_kb FROM jobs WHERE run_id=? AND status='built' AND item<>'' "
    'ORDER BY seconds DESC LIMIT 10', run_id)]
  return {
    'run': dict(run), 'manifest': manifest, 'tags': ledger.tags(run_id),
    'level': level, 'reason': reason, 'gate': gate, 'baseline': baseline_id, 'note': note,
    'stages': _stages(home, run_id, order), 'totals': totals, 'changes': changes[:20],
    'failures': failures, 'outputs': outputs, 'published': published, 'slowest': slowest,
    'sections': _sections(home, run_id, baseline_id),
    'duration': seconds_between(run['started'], run['ended']),
  }


def _artifacts(home, run_id, stage):
  """{item: artifact directory} of `stage` in a run ('' for a single job)."""
  if not run_id:
    return {}
  rows = home.ledger.q("SELECT item, key FROM jobs WHERE run_id=? AND stage=? AND status IN ('built','reused')",
                       run_id, stage)
  return {r['item']: home.store.path(stage, r['item'] or None, r['key']) for r in rows}


def _sections(home, run_id, baseline_id):
  """The pipeline's own report sections: [(title, lines)]. A section that fails says so
  in the report instead of taking the whole report down."""
  result = []
  for title, fn in home.pipeline.sections.items():
    try:
      lines = fn(lambda run, stage: _artifacts(home, run, stage), run_id, baseline_id)
    except Exception as error:
      lines = [f'(section not available: {type(error).__name__}: {error})']
    if lines:
      result.append((title, lines))
  return result


def subject(data):
  run = data['run']
  return f'[{run["env"].upper()}] Arborist {run["id"]} {data["level"]} - {data["reason"]}'


def _num(value):
  if value is None:
    return '-'
  return f'{value:,.0f}' if float(value).is_integer() else f'{value:,.4g}'


def _pct(value):
  return '-' if value is None else f'{value:+.2f}%'


def _dur(seconds):
  if seconds is None:
    return '-'
  if seconds < 60:
    return f'{seconds:.1f}s'
  m, s = divmod(int(seconds), 60)
  h, m = divmod(m, 60)
  return f'{h}h{m:02d}m' if h else f'{m}m{s:02d}s'


def _stage_line(s):
  counts = ', '.join(f'{k} {v}' for k, v in sorted(s['counts'].items())) or 'not reached'
  peak = f'  peak {s["rss_kb"] / 1024:,.0f} MiB / {s["declared_gb"]:g} GiB declared' if s['rss_kb'] else ''
  warn = '  OVER BUDGET' if s['over_budget'] else ''
  return f'  {s["name"]:<16} {counts:<28} {_dur(s["secs"]) if s["counts"] else "":>8}{peak}{warn}'


def text_report(home, run_id, data=None):
  d = data or collect(home, run_id)
  run, m = d['run'], d['manifest']
  lines = [subject(d),
           f'started {run["started"]}  ended {run["ended"] or "-"}  ({_dur(d["duration"])})  '
           f'code {m.get("code") or "?"}  tags {",".join(d["tags"])}',
           'inputs  ' + '  '.join(f'{k}={v}' for k, v in sorted(m['resolved'].items())), '', 'stages']
  lines += [_stage_line(s) for s in d['stages']]
  if d['totals']:
    lines += ['', f'metrics (vs {d["baseline"] or "nothing"})' + (f'  {d["note"]}' if d['note'] else '')]
    for t in d['totals']:
      lines.append(f'  {t["label"]:<32} {_num(t["prev"]):>14} -> {_num(t["now"]):>14}  {_pct(t["pct"])}')
  if d['gate'] and d['gate']['findings']:
    lines += ['', f'gate {d["gate"]["level"]}'] + [f'  - {f}' for f in d['gate']['findings']]
  if d['changes']:
    lines += ['', 'largest species changes']
    for c in d['changes'][:10]:
      lines.append(f'  {c["species"]:<12} {c["label"]:<28} {_num(c["prev"]):>12} -> {_num(c["now"]):>12}  {_pct(c["pct"])}')
  for f in d['failures']:
    label = f['stage'] + (f' [{f["item"]}]' if f['item'] else '')
    tail = (f['error'] or '').strip().splitlines()[-6:]
    lines += ['', f'FAILED {label}'] + [f'  {t}' for t in tail]
    lines += [f'  log    {f["log"]}', f'  next   arborist resume {run["id"]}']
  if d['published']:
    lines += ['', 'published  ' + '   '.join(f'{k}: {v}' for k, v in sorted(d['published'].items()))]
  for title, section in d['sections']:
    lines += ['', title.lower()] + [f'  {line}' for line in section]
  if d['slowest']:
    lines += ['', 'slowest jobs'] + [f'  {_dur(j["seconds"]):>8}  {j["stage"]} [{j["item"]}]'
                                     + (f'  peak {j["peak_rss_kb"] / 1024:,.0f} MiB' if j['peak_rss_kb'] else '')
                                     for j in d['slowest']]
  return '\n'.join(lines)


CSS = """
body{font:14px/1.45 system-ui,sans-serif;margin:24px;max-width:1100px;color:#222}
h1{font-size:20px;margin:0 0 4px} h2{font-size:16px;margin:22px 0 6px}
.v{display:inline-block;padding:2px 10px;border-radius:4px;color:#fff;font-weight:600}
.RUNNING{background:#1565c0}.GREEN{background:#2e7d32}.YELLOW{background:#b38600}.ORANGE{background:#e65100}.RED{background:#c62828}
table{border-collapse:collapse;width:100%} td,th{padding:3px 8px;border-bottom:1px solid #e3e3e3;text-align:left}
th{background:#f5f5f5} td.n{text-align:right;font-variant-numeric:tabular-nums}
.muted{color:#777} pre{background:#f7f7f7;padding:8px;overflow:auto} .warn{color:#c62828;font-weight:600}
"""


def _e(value):
  return html.escape(str(value))


def _table(head, rows, numeric=()):
  out = ['<table><tr>' + ''.join(f'<th>{_e(h)}</th>' for h in head) + '</tr>']
  for row in rows:
    cells = []
    for i, cell in enumerate(row):
      cls = ' class="n"' if i in numeric else ''
      cells.append(f'<td{cls}>{cell}</td>')
    out.append('<tr>' + ''.join(cells) + '</tr>')
  return '\n'.join(out) + '</table>'


def html_report(home, run_id, data=None):
  d = data or collect(home, run_id)
  run, m = d['run'], d['manifest']
  parts = [f'<!doctype html><meta charset="utf-8"><title>{_e(subject(d))}</title><style>{CSS}</style>',
           f'<h1><span class="v {d["level"]}">{d["level"]}</span> Arborist {_e(run["id"])} '
           f'<span class="muted">({_e(run["env"])})</span></h1>',
           f'<p>{_e(d["reason"])}</p>',
           f'<p class="muted">started {_e(run["started"])} · ended {_e(run["ended"] or "-")} · '
           f'{_e(_dur(d["duration"]))} · code {_e(m.get("code") or "?")} · tags {_e(", ".join(d["tags"]))}</p>',
           '<h2>Inputs</h2>',
           _table(['parameter', 'value'], [[_e(k), _e(v)] for k, v in sorted(m['resolved'].items())])]

  rows = []
  for s in d['stages']:
    counts = ', '.join(f'{k} {v}' for k, v in sorted(s['counts'].items())) or '<span class="muted">not reached</span>'
    peak = f'{s["rss_kb"] / 1024:,.0f} MiB' if s['rss_kb'] else '-'
    if s['over_budget']:
      peak = f'<span class="warn">{peak}</span>'
    rows.append([_e(s['name']), _e(s['description']), counts, _e(_dur(s['secs']) if s['counts'] else '-'),
                 peak, _e(f'{s["declared_gb"]:g} GiB')])
  parts += ['<h2>Stages</h2>', _table(['stage', 'what', 'jobs', 'time', 'peak RSS', 'declared'], rows, (3, 4, 5))]

  for f in d['failures']:
    label = f['stage'] + (f' [{f["item"]}]' if f['item'] else '')
    parts += [f'<h2 class="warn">Failed: {_e(label)}</h2>', f'<pre>{_e((f["error"] or "").strip())}</pre>',
              f'<p>log <code>{_e(f["log"])}</code> · next: <code>arborist resume {_e(run["id"])}</code></p>']

  if d['gate']:
    parts += [f'<h2>Gate <span class="v {d["gate"]["level"]}">{d["gate"]["level"]}</span></h2>',
              '<ul>' + ''.join(f'<li>{_e(x)}</li>' for x in d['gate']['findings']) + '</ul>'
              if d['gate']['findings'] else '<p>No findings.</p>']

  if d['totals']:
    head = f'<h2>Metrics <span class="muted">vs {_e(d["baseline"] or "nothing")}</span></h2>'
    if d['note']:
      head += f'<p class="warn">{_e(d["note"])}</p>'
    rows = [[_e(t['label']), _e(_num(t['prev'])), _e(_num(t['now'])), _e(_num(t['delta'])), _e(_pct(t['pct']))]
            for t in d['totals']]
    parts += [head, _table(['metric', 'previous', 'this run', 'delta', 'change'], rows, (1, 2, 3, 4))]
  if d['changes']:
    rows = [[_e(c['species']), _e(c['label']), _e(_num(c['prev'])), _e(_num(c['now'])), _e(_pct(c['pct']))]
            for c in d['changes']]
    parts += ['<h2>Largest species changes</h2>',
              _table(['species', 'metric', 'previous', 'this run', 'change'], rows, (2, 3, 4))]

  if d['outputs']:
    rows = [[_e(o['stage']), _e(o['item'] or ''), f'<code>{_e(o["file"])}</code>', _e(f'{o["size"]:,}'),
             f'<code>{_e(o["sha256"][:12])}</code>'] for o in d['outputs'][:200]]
    parts += ['<h2>Outputs</h2>', _table(['stage', 'item', 'file', 'bytes', 'sha256'], rows, (3,))]
  if d['published']:
    parts += ['<h2>Published</h2>',
              _table(['where', 'run'], [[_e(k), _e(v)] for k, v in sorted(d['published'].items())])]
  for title, section in d['sections']:
    parts += [f'<h2>{_e(title)}</h2>', '<pre>' + _e('\n'.join(section)) + '</pre>']
  if d['slowest']:
    rows = [[_e(j['stage']), _e(j['item']), _e(_dur(j['seconds'])),
             _e(f'{j["peak_rss_kb"] / 1024:,.0f} MiB' if j['peak_rss_kb'] else '-')] for j in d['slowest']]
    parts += ['<h2>Slowest jobs</h2>', _table(['stage', 'item', 'time', 'peak RSS'], rows, (2, 3))]
  return '\n'.join(parts) + '\n'


def write_report(home, run_id):
  data = collect(home, run_id)
  path = home.runs / run_id / 'report.html'
  path.write_text(html_report(home, run_id, data))
  return path
