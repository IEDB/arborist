"""arborist: the one command for running, watching and publishing Arborist builds.

  arborist run weekly                 plan, then build what is not in place
  arborist run organism --check       show the plan only
  arborist run protein --no-deps      refuse to build anything upstream of protein
  arborist run weekly --force organism
  arborist run refresh --uniprot 2026_05
  arborist resume [RUN]               continue an unfinished run (failed, interrupted, or its process died)
  arborist rerun assign --species 9606
  arborist status                     what is running / last run / what is published
  arborist runs                       recent runs
  arborist report [RUN]               print the run report; writes runs/<id>/report.html
  arborist publish RUN --to dev       gate must be green, or --approve
  arborist rollback dev
  arborist gc --keep 4                delete stored outputs no kept run uses
  arborist ledger rebuild             rebuild state.db from the store and runs/
  arborist dashboard                  write the dashboard page
  arborist diff RUN REF_DIR           row-level comparison of the golden set (exit 1 on any difference)
  arborist diff --twice weekly --work DIR      build twice from scratch and compare (noise check)
"""

import argparse
import json
import os
import signal
import sys

from .config import ConfigError, load
from .ledger import rebuild
from .plan import PlanError, format_plan, make_plan
from .runner import Home, RunError, Stopped, raise_stopped, resume, start
from .safety import SafetyError
from .stage import DeclarationError


def _alive(pid):
  try:
    os.kill(pid, 0)
    return True
  except (ProcessLookupError, TypeError):
    return False
  except PermissionError:
    return True


def cmd_run(home, args):
  pipeline = home.pipeline
  force = set(args.force or [])
  kind = 'refresh' if args.uniprot else args.target
  stages = pipeline.expand(args.target)
  if args.check:
    plan = make_plan(pipeline, home.config, home.ledger, home.store, stages, force=force, salt='check',
                     only=args.species or None)
    print(format_plan(plan, pipeline, header=f'plan {args.target}  ({home.config.env})  [--check: nothing runs]'))
    for name, value in sorted(plan.resolved.items()):
      print(f'    {name} = {value}')
    return 0
  run_id, failed = start(home, args.target, kind=kind, force=force, tags=args.tag or (),
                         no_deps=args.no_deps, only=args.species or None)
  return _summary(home, run_id, failed)


def cmd_resume(home, args):
  run_id, failed = resume(home, args.run)
  return _summary(home, run_id, failed)


def cmd_rerun(home, args):
  force = {(args.stage, s) for s in args.species} if args.species else {args.stage}
  run_id, failed = start(home, args.target or args.stage, kind='rerun', force=force, tags=args.tag or (),
                         only=args.species or None)
  return _summary(home, run_id, failed)


def _summary(home, run_id, failed):
  if failed:
    job = failed[0]
    label = job.stage + (f' [{job.item}]' if job.item else '')
    row = home.ledger.one('SELECT * FROM jobs WHERE run_id=? AND stage=? AND item=?',
                          run_id, job.stage, job.item or '')
    print(f'\nFAILED  {run_id}  {label}')
    if row and row['error']:
      print('  ' + row['error'].strip().replace('\n', '\n  '))
    if row and row['log']:
      print(f'  log   {row["log"]}')
    print(f'  next  arborist resume {run_id}')
    if job.item:
      print(f'        arborist rerun {job.stage} --species {job.item}')
    return 1
  print(f'\ndone  {run_id}')
  report = home.runs / run_id / 'report.html'
  if report.exists():
    print(f'report  {report}')
  return 0


def cmd_status(home, args):
  ledger = home.ledger
  run = ledger.latest_run()
  if run is None:
    print('no runs yet')
  else:
    status, note = run['status'], ''
    if status == 'running' and not _alive(run['pid']):
      status, note = 'stale', '  (its process is gone: arborist resume)'
    print(f'{status.upper():<8} {run["id"]}  {run["env"]}  started {run["started"]}'
          + (f'  ended {run["ended"]}' if run['ended'] else '') + note)
    stages = json.loads(run['manifest'])['stages']
    order = home.pipeline.order(stages)
    rows = ledger.q('SELECT stage, status, COUNT(*) n, SUM(seconds) s, MAX(peak_rss_kb) rss '
                    'FROM jobs WHERE run_id=? GROUP BY stage, status', run['id'])
    by_stage = {}
    for r in rows:
      by_stage.setdefault(r['stage'], {})[r['status']] = r
    for name in order:
      counts = by_stage.get(name, {})
      if not counts:
        print(f'  ·  {name}')
        continue
      total = sum(r['n'] for r in counts.values())
      mark = '✗' if 'failed' in counts else '▶' if 'running' in counts else '✓'
      parts = [f'{st} {r["n"]}' for st, r in sorted(counts.items())]
      rss = max((r['rss'] or 0) for r in counts.values())
      secs = sum((r['s'] or 0) for r in counts.values())
      print(f'  {mark}  {name:<16} {total:>5} jobs  {", ".join(parts)}'
            + (f'  {secs:.1f}s' if secs else '') + (f'  peak {rss / 1024:.0f} MiB' if rss else ''))
  pubs = ledger.published()
  if pubs:
    print('published  ' + '   '.join(f'{p["env"]}/{p["slot"]}: {p["run_id"]}' for p in pubs))
  from .watch import describe
  line = describe(home)
  if line:
    print(f'watch      {line}')
  return 0


def cmd_runs(home, args):
  for r in home.ledger.q('SELECT * FROM runs ORDER BY started DESC, rowid DESC LIMIT ?', args.limit):
    tags = ','.join(home.ledger.tags(r['id']))
    print(f'{r["id"]:<32} {r["status"]:<12} {r["started"]}  [{tags}]')
  return 0


def cmd_report(home, args):
  from .report import text_report, write_report
  run = home.ledger.run(args.run) if args.run else home.ledger.latest_run()
  if run is None:
    raise RunError('no such run')
  path = write_report(home, run['id'])
  print(text_report(home, run['id']))
  print(f'\nreport  {path}')
  return 0


def cmd_publish(home, args):
  from .publish import publish
  if args.remote:
    from .safety import remote_target
    remote_target(args.remote)               # refuse a bad target before anything is published
  publish(home, args.run, args.to, approve=args.approve)
  if args.remote:
    from .remote import push
    push(home, args.run, args.to, args.remote)
  return 0


def cmd_rollback(home, args):
  if args.remote:
    from .remote import rollback
    rollback(home, args.env, args.remote)
  else:
    from .publish import rollback
    rollback(home, args.env)
  return 0


def cmd_gc(home, args):
  from .publish import gc
  with home.lock():
    gc(home, keep=args.keep, dry_run=args.dry_run)
  return 0


def cmd_ledger(home, args):
  counts = rebuild(home.ledger, home.store, home.runs)
  print('ledger rebuilt: ' + ', '.join(f'{k} {v}' for k, v in counts.items()))
  return 0


def cmd_dashboard(home, args):
  from .dashboard import write_dashboard
  print(write_dashboard(home, limit=args.limit))
  return 0


def cmd_heartbeat(home, args):
  from .notify import heartbeat
  return heartbeat(home, max_age_days=args.max_age_days)


def cmd_watch(home, args):
  from .watch import watch
  return watch(home, stability_hours=args.stability_hours, notify=not args.no_notify)


def cmd_diff(home, args):
  from . import diff
  modes = [bool(args.left or args.right), bool(args.twice), bool(args.twice_cmd)]
  if sum(modes) != 1:
    raise RunError('give LEFT and RIGHT, or --twice TARGET, or --twice-cmd COMMAND')
  if args.twice or args.twice_cmd:
    if not args.work:
      raise RunError('--twice and --twice-cmd need --work DIR (a fresh directory)')
    if args.twice:
      left, right = diff.twice(home, args.twice, args.work)
    else:
      if not args.seed:
        raise RunError('--twice-cmd needs --seed DIR (copied once per run)')
      left, right = diff.twice_cmd(args.twice_cmd, args.seed, args.work)
  else:
    if not (args.left and args.right):
      raise RunError('give both LEFT and RIGHT')
    left = diff.resolve_side(home, args.left, args.previous)
    try:
      right = diff.resolve_side(home, args.right, args.previous)
    except BaseException:
      left.close()
      raise
  try:
    names = args.file or home.pipeline.compared
    if not names:
      raise RunError('this pipeline declares no compared files; name them with --file')
    unordered = () if args.strict_order else home.pipeline.unordered
    failed = diff.compare(left, right, names, ignores=args.ignore_lines, ignore_order=args.ignore_order,
                          examples=args.examples, robot=args.robot, keys=args.key or (), unordered=unordered)
  finally:
    left.close()
    right.close()
  return 1 if failed else 0


def parser():
  p = argparse.ArgumentParser(prog='arborist', description=__doc__,
                              formatter_class=argparse.RawDescriptionHelpFormatter)
  p.add_argument('--config', default='arborist.toml', help='TOML config (default ./arborist.toml)')
  p.add_argument('--set', action='append', default=[], metavar='KEY=VALUE',
                 help='override a config parameter for this command')
  sub = p.add_subparsers(dest='command', required=True)

  r = sub.add_parser('run', help='plan and build a target')
  r.add_argument('target')
  r.add_argument('--check', action='store_true', help='print the plan; run nothing')
  r.add_argument('--no-deps', action='store_true', help='fail if anything upstream is not in place')
  r.add_argument('--force', action='append', metavar='STAGE', help='rebuild STAGE even if in place')
  r.add_argument('--uniprot', metavar='RELEASE', help='UniProt release (a refresh run)')
  r.add_argument('--tag', action='append', help='extra run tag (e.g. golden)')
  r.add_argument('--species', action='append', default=[], help='only these species (repeatable)')
  r.set_defaults(fn=cmd_run)

  r = sub.add_parser('resume', help='continue an unfinished run (failed, interrupted, or its process died)')
  r.add_argument('run', nargs='?')
  r.set_defaults(fn=cmd_resume)

  r = sub.add_parser('rerun', help='rebuild one stage (optionally for some species)')
  r.add_argument('stage')
  r.add_argument('--species', action='append', default=[])
  r.add_argument('--target', help='also rebuild what depends on it up to TARGET')
  r.add_argument('--tag', action='append')
  r.set_defaults(fn=cmd_rerun)

  sub.add_parser('status', help='current or last run, and what is published').set_defaults(fn=cmd_status)

  r = sub.add_parser('runs', help='list recent runs')
  r.add_argument('--limit', type=int, default=20)
  r.set_defaults(fn=cmd_runs)

  r = sub.add_parser('report', help='write and print the run report')
  r.add_argument('run', nargs='?')
  r.set_defaults(fn=cmd_report)

  r = sub.add_parser('publish', help='publish a finished run')
  r.add_argument('run')
  r.add_argument('--to', required=True, choices=['dev', 'prod', 'test'])
  r.add_argument('--approve', action='store_true', help='publish although the gate is not green')
  r.add_argument('--remote', metavar='[USER@]HOST:/ROOT',
                 help='also put the run live under ROOT/<env>/ on that host (dev only), sha256-verified')
  r.set_defaults(fn=cmd_publish)

  r = sub.add_parser('rollback', help='point published/latest back to previous')
  r.add_argument('env', choices=['dev', 'prod', 'test'])
  r.add_argument('--remote', metavar='[USER@]HOST:/ROOT', help='roll back that host instead of this one')
  r.set_defaults(fn=cmd_rollback)

  r = sub.add_parser('ledger', help='ledger maintenance')
  r.add_argument('action', choices=['rebuild'])
  r.set_defaults(fn=cmd_ledger)

  r = sub.add_parser('dashboard', help='write home/dashboard/index.html (runs and trends)')
  r.add_argument('--limit', type=int, default=30)
  r.set_defaults(fn=cmd_dashboard)

  r = sub.add_parser('heartbeat', help='exit 1 (and mail) if no weekly/refresh run finished in N days')
  r.add_argument('--max-age-days', type=float, default=8)
  r.set_defaults(fn=cmd_heartbeat)

  r = sub.add_parser('watch', help='poll UniProt once: is there a new, settled release? (builds nothing)')
  r.add_argument('--stability-hours', type=int, default=48,
                 help='how long a new release must hold before it counts (default 48)')
  r.add_argument('--no-notify', action='store_true', help='no mail; print and record only')
  r.set_defaults(fn=cmd_watch)

  r = sub.add_parser('gc', help='delete stored outputs that no kept run uses')
  r.add_argument('--keep', type=int, default=4, help='finished runs to keep per env (default 4)')
  r.add_argument('--dry-run', action='store_true')
  r.set_defaults(fn=cmd_gc)

  r = sub.add_parser('diff', help='row-level comparison of two runs or directories (golden check)')
  r.add_argument('left', nargs='?', help='run id, or DIR[:DIR...]')
  r.add_argument('right', nargs='?', help='run id, or DIR[:DIR...]')
  r.add_argument('--file', action='append', metavar='NAME', help="compare these files (default: the pipeline's golden set)")
  r.add_argument('--ignore-order', action='store_true', help='accept the same rows in another order (reported)')
  r.add_argument('--strict-order', action='store_true',
                 help="compare row order for every file, including the pipeline's order-insensitive ones")
  r.add_argument('--previous', metavar='DIR',
                 help='derive publish-time files (epitope-mappings_new.tsv) for run sides against DIR, '
                      'a directory laid out like a published run')
  r.add_argument('--ignore-lines', action='append', default=[], metavar='REGEX',
                 help='leave out lines matching REGEX (reported with counts)')
  r.add_argument('--examples', type=int, default=5, help='example rows shown per side (default 5)')
  r.add_argument('--key', action='append', metavar='COLUMN',
                 help='TSV column(s) pairing differing rows for the per-column count (default: the first column)')
  r.add_argument('--robot', metavar='PATH', help='also run `robot diff` on OWL files that differ')
  r.add_argument('--twice', metavar='TARGET', help='build TARGET twice in fresh homes under --work, then compare')
  r.add_argument('--twice-cmd', metavar='COMMAND',
                 help='run COMMAND twice, each in a fresh copy of --seed ({dir} = the copy), then compare')
  r.add_argument('--seed', metavar='DIR')
  r.add_argument('--work', metavar='DIR')
  r.set_defaults(fn=cmd_diff)
  return p


def main(argv=None):
  args = parser().parse_args(argv)
  overrides = list(args.set)
  if getattr(args, 'uniprot', None):
    overrides.append(f'uniprot.release={args.uniprot}')
  previous = signal.signal(signal.SIGTERM, raise_stopped)     # systemctl stop = Ctrl-C
  try:
    home = Home(load(args.config, overrides))
    return args.fn(home, args)
  except (ConfigError, DeclarationError, PlanError, RunError, SafetyError) as error:
    print(f'arborist: {error}', file=sys.stderr)
    return 2
  except Stopped:
    return 143
  except KeyboardInterrupt:
    return 130
  finally:
    signal.signal(signal.SIGTERM, previous)
