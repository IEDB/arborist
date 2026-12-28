"""What this branch may never reach (Dan, 2026-12-25).

Prod (arborist.lji.org) is Jason Cantrell's weekly build host: nothing here may read,
write, publish or promote to it. Remote publishing goes only to the dev host, and
never into dev's live tree (/mnt/data/arborist), which belongs to the Makefile build.
"""

from pathlib import PurePosixPath

REFUSED_ENVS = ('prod',)
REMOTE_HOSTS = ('arborist-dev', 'arborist-dev.lji.org')      # the only hosts a remote publish may target
LIVE_TREES = (PurePosixPath('/mnt/data/arborist'),)           # dev's Makefile checkout and build


class SafetyError(Exception):
  """A request that would reach prod, or dev's live tree."""


def refuse_env(env):
  if env in REFUSED_ENVS:
    raise SafetyError(f'env {env!r} is disabled on this branch: prod (arborist.lji.org) is out of scope '
                      '(Dan, 2026-12-25)')


def remote_target(spec):
  """Parse and vet '[user@]host:/absolute/path'; return (user_at_host, path)."""
  login, sep, path = spec.partition(':')
  if not sep or not login or not path:
    raise SafetyError(f'remote target must look like [user@]host:/path, got {spec!r}')
  host = login.rpartition('@')[2]
  if host not in REMOTE_HOSTS:
    raise SafetyError(f'remote host {host!r} is not allowed; only {", ".join(REMOTE_HOSTS)} '
                      '(prod is out of scope)')
  remote = PurePosixPath(path)
  if not remote.is_absolute() or '..' in remote.parts:
    raise SafetyError(f'remote path must be absolute and without "..", got {path!r}')
  for live in LIVE_TREES:
    if remote == live or live in remote.parents:
      raise SafetyError(f'remote path {path} is inside the live tree {live}; publish elsewhere')
  return login, str(remote)
