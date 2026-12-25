"""Remote publishing: put a published run on another host and switch its symlinks there.

Layout under the remote root R (the same as published/<env>/ locally):
  R/<env>/runs/<run-id>/    the run's published files, read-only
  R/<env>/latest, previous  symlinks into runs/

A push copies the locally published run into R/<env>/runs/.<run-id>.staging with
rsync over ssh, hard-linked against the run that is live there (unchanged files cost
no space), checks every file's sha256 on the remote against the local manifest, makes
it read-only, renames it into place, then switches latest/previous by atomic renames.
Readers see the old run or the new one, never a mix; a failed check leaves the live
run untouched. Only the dev host is allowed (safety.remote_target): prod is out of scope.
"""

import shlex
import subprocess

from .runner import RunError
from .safety import refuse_env, remote_target
from .store import file_manifest

SSH = ['ssh', '-o', 'BatchMode=yes']
q = shlex.quote


def _ssh(login, script, stdin=None):
  done = subprocess.run([*SSH, login, script], input=stdin, capture_output=True, text=True)
  if done.returncode != 0:
    raise RunError(f'on {login}: `{script}` failed (exit {done.returncode}): '
                   f'{(done.stderr or done.stdout).strip()[-400:]}')
  return done.stdout


def _live(login, base):
  """(latest, previous) run ids under base on the remote; None where absent."""
  text = _ssh(login, f'mkdir -p {q(base)}/runs && cd {q(base)} && '
                     'echo "latest=$(readlink latest)" && echo "previous=$(readlink previous)"')
  links = dict(line.split('=', 1) for line in text.splitlines() if '=' in line)
  return tuple(links.get(slot, '').rsplit('/', 1)[-1] or None for slot in ('latest', 'previous'))


def _switch(login, base, latest, previous):
  steps = [f'cd {q(base)}']
  if previous:
    steps.append(f'ln -sfn runs/{q(previous)} .previous.tmp && mv -T .previous.tmp previous')
  steps.append(f'ln -sfn runs/{q(latest)} .latest.tmp && mv -T .latest.tmp latest')
  _ssh(login, ' && '.join(steps))


def push(home, run_id, env, target, out=print):
  """Put run_id (already published locally on env) live on the remote target."""
  refuse_env(env)
  login, root = remote_target(target)
  local = home.root / 'published' / env / 'runs' / run_id
  if not local.is_dir():
    raise RunError(f'{run_id} is not published on {env} here; publish it locally first')
  base = f'{root}/{env}'
  live, _ = _live(login, base)
  if live == run_id:
    out(f'{run_id} is already live on {login}:{base}')
    return
  final, staging = f'{base}/runs/{run_id}', f'{base}/runs/.{run_id}.staging'
  manifest = ''.join(f'{sha}  {rel}\n' for rel, _, sha in file_manifest(local))
  if _ssh(login, f'test -d {q(final)} && echo present || true').strip() != 'present':
    _ssh(login, f'if [ -e {q(staging)} ]; then chmod -R u+w {q(staging)} && rm -rf {q(staging)}; fi')
    args = ['rsync', '-a', '-e', ' '.join(SSH)]
    if live:
      args.append(f'--link-dest=../{live}')                 # relative to the staging directory
    done = subprocess.run([*args, f'{local}/', f'{login}:{staging}/'], capture_output=True, text=True)
    if done.returncode != 0:
      raise RunError(f'rsync to {login}:{staging} failed (exit {done.returncode}): {done.stderr.strip()[-400:]}')
    try:
      _ssh(login, f'cd {q(staging)} && sha256sum --quiet -c -', stdin=manifest)
    except RunError as error:
      raise RunError(f'the copy on {login} does not match {run_id}; nothing was switched. {error}')
    _ssh(login, f'chmod -R a-w {q(staging)} && chmod u+w {q(staging)} && mv -T {q(staging)} {q(final)} '
                f'&& chmod u-w {q(final)}')
  else:
    _ssh(login, f'cd {q(final)} && sha256sum --quiet -c -', stdin=manifest)
  _switch(login, base, run_id, live)
  home.ledger.event(run_id, 'publish-remote', f'{env} on {login}:{root}: {live or "nothing"} -> {run_id}')
  out(f'published {run_id} to {login}:{base} (sha256 verified on the remote)')
  out(f'  latest   -> runs/{run_id}' + (f'\n  previous -> runs/{live}' if live else ''))


def rollback(home, env, target, out=print):
  """Point the remote latest back to previous (and previous to what was latest)."""
  refuse_env(env)
  login, root = remote_target(target)
  base = f'{root}/{env}'
  latest, previous = _live(login, base)
  if not (latest and previous):
    raise RunError(f'nothing to roll back to on {login}:{base}')
  _switch(login, base, previous, latest)
  home.ledger.event(previous, 'rollback-remote', f'{env} on {login}:{root}: {latest} -> {previous}')
  out(f'rolled back {login}:{base}: latest -> {previous} (was {latest})')
