"""Publishing finished runs (wired in a later step).

Planned: published/<env>/latest and previous are symlinks to a run's export
artifact; publish switches them atomically after the gate passes (or with
--approve), rollback swaps them back, and every change is a ledger event.
"""

from .runner import RunError


def publish(home, run_id, env, approve=False):
  raise RunError('publish is not wired yet: it needs the export and gate stages')


def rollback(home, env):
  raise RunError('rollback is not wired yet: it needs publish')
