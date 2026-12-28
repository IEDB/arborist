"""Publishing, rollback and garbage collection.

published/<env>/runs/<run-id>/   the published stage's files (hard links into the
                                 read-only store) plus files the pipeline derives
                                 at publish time (e.g. a delta vs what was live)
published/<env>/latest           symlink to the live run directory
published/<env>/previous         symlink to the one before

The web server serves through `latest`. Publishing and rollback switch the
symlinks with an atomic rename, so readers see the old or the new tree,
never a mix. Every change is a ledger event.
"""

import os
import shutil

from .runner import RunError
from .safety import refuse_env
from .store import _make_read_only, remove_tree


def _swap(link, target):
  tmp = link.with_name(f'.{link.name}.tmp')
  if tmp.is_symlink() or tmp.exists():
    tmp.unlink()
  tmp.symlink_to(target)
  os.replace(tmp, link)


def _link_tree(src, dest):
  for path in sorted(src.rglob('*')):
    target = dest / path.relative_to(src)
    if path.is_dir():
      target.mkdir(parents=True, exist_ok=True)
    else:
      target.parent.mkdir(parents=True, exist_ok=True)
      try:
        os.link(path, target)
      except OSError:
        shutil.copy2(path, target)


def publish(home, run_id, env, approve=False, out=print):
  refuse_env(env)
  pipeline, ledger, config = home.pipeline, home.ledger, home.config
  stage = pipeline.publishes
  if not stage:
    raise RunError('this pipeline declares no published stage')
  if env != config.env:
    raise RunError(f'this config is the {config.env} deployment; publishing to {env} runs with the {env} '
                   f'config on its own host (copying a run to another host is not wired yet)')
  run = ledger.run(run_id)
  if run is None:
    raise RunError(f'no run {run_id}')
  if run['status'] != 'done':
    raise RunError(f'run {run_id} is {run["status"]}; only finished runs can be published')
  job = ledger.one("SELECT key FROM jobs WHERE run_id=? AND stage=? AND status IN ('built','reused')",
                   run_id, stage)
  if job is None:
    raise RunError(f'run {run_id} did not produce {stage}; run a target that includes it')
  gate = ledger.gate(run_id)
  level = gate['level'] if gate else 'no gate'
  if level != 'GREEN' and not approve:
    findings = '; '.join(gate['findings'][:3]) if gate else 'this run has no gate verdict'
    raise RunError(f'gate is {level} ({findings}). Read runs/{run_id}/report.html, '
                   f'then publish with --approve to accept it')

  root = home.root / 'published' / env
  (root / 'runs').mkdir(parents=True, exist_ok=True)
  latest, previous = root / 'latest', root / 'previous'
  live = latest.resolve() if latest.is_symlink() else None
  if live and live.name == run_id:
    out(f'{run_id} is already live on {env}')
    return
  dest = root / 'runs' / run_id
  if not dest.exists():
    staging = root / 'runs' / f'.{run_id}.staging'
    remove_tree(staging)
    _link_tree(home.store.path(stage, None, job['key']), staging)
    if pipeline.publish_fn:
      pipeline.publish_fn(staging, live)
    _make_read_only(staging)
    os.rename(staging, dest)
  if live:
    _swap(previous, live)
    ledger.set_published(env, 'previous', live.name)
  _swap(latest, dest)
  ledger.set_published(env, 'latest', run_id)
  ledger.event(run_id, 'publish', f'{env}: {live.name if live else "nothing"} -> {run_id} (gate {level}'
                                  + (', approved' if level != 'GREEN' else '') + ')')
  out(f'published {run_id} to {env} (gate {level}{", approved" if level != "GREEN" else ""})')
  out(f'  latest   -> {dest}')
  if live:
    out(f'  previous -> {live}')


def rollback(home, env, out=print):
  refuse_env(env)
  root = home.root / 'published' / env
  latest, previous = root / 'latest', root / 'previous'
  if not previous.is_symlink():
    raise RunError(f'nothing to roll back to on {env}')
  live, back = latest.resolve(), previous.resolve()
  _swap(latest, back)
  _swap(previous, live)
  home.ledger.set_published(env, 'latest', back.name)
  home.ledger.set_published(env, 'previous', live.name)
  home.ledger.event(back.name, 'rollback', f'{env}: {live.name} -> {back.name}')
  out(f'rolled back {env}: latest -> {back.name} (was {live.name})')


def gc(home, keep=4, dry_run=False, out=print):
  """Delete store artifacts no kept run uses. Kept: the last `keep` finished runs per env,
  anything published, and the newest failed/interrupted run (so it can be resumed)."""
  ledger = home.ledger
  kept = set()
  for (env,) in ledger.q('SELECT DISTINCT env FROM runs'):
    kept |= {r['id'] for r in ledger.q(
      "SELECT id FROM runs WHERE env=? AND status='done' ORDER BY started DESC, rowid DESC LIMIT ?", env, keep)}
  kept |= {r['run_id'] for r in ledger.published()}
  unfinished = ledger.latest_run(['failed', 'interrupted', 'running'])
  if unfinished:
    kept.add(unfinished['id'])
  marks = ','.join('?' * len(kept)) or "''"
  used = {r['key'] for r in ledger.q(f"SELECT DISTINCT key FROM jobs WHERE run_id IN ({marks})", *kept)}

  removed, freed = 0, 0
  for stage, item, key, path in home.store.scan():
    if key in used:
      continue
    size = sum(p.stat().st_size for p in path.rglob('*') if p.is_file())
    removed, freed = removed + 1, freed + size
    if not dry_run:
      remove_tree(path)
      ledger.db.execute('DELETE FROM artifacts WHERE key=?', (key,))
  verb = 'would remove' if dry_run else 'removed'
  out(f'{verb} {removed} artifacts ({freed / 1048576:,.1f} MiB); kept runs: {", ".join(sorted(kept)) or "none"}')
  if not dry_run:
    ledger.event(None, 'gc', f'{removed} artifacts, {freed} bytes, keep={keep}')
  return removed
