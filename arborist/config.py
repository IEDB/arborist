"""One TOML file configures one deployment (dev, prod or test).

Stage code never reads environment variables: every value a stage uses is a
declared parameter taken from this file (or a `--set key=value` override), and
the resolved values are written into each run's manifest.
"""

import tomllib
from dataclasses import dataclass
from pathlib import Path

from .safety import SafetyError, refuse_env

ENVS = ('dev', 'prod', 'test')


class ConfigError(Exception):
  pass


@dataclass(frozen=True)
class Config:
  path: Path
  env: str
  home: Path
  pipeline: str
  pipeline_path: tuple
  memory_gb: float
  workers: int
  params: dict
  notify: dict      # [notify]: to (list), from, smtp_host, smtp_port; empty `to` = no mail


def _flatten(table, prefix=''):
  flat = {}
  for key, value in table.items():
    name = f'{prefix}{key}'
    if isinstance(value, dict):
      flat.update(_flatten(value, f'{name}.'))
    else:
      flat[name] = value
  return flat


def _parse_value(text):
  try:
    return tomllib.loads(f'v = {text}')['v']
  except tomllib.TOMLDecodeError:
    return text


def load(path, overrides=()):
  """Load `path`; `overrides` are 'section.key=value' strings from the CLI."""
  path = Path(path).resolve()
  if not path.is_file():
    raise ConfigError(f'config file not found: {path}')
  raw = tomllib.loads(path.read_text())
  core = raw.pop('arborist', {})
  notify = raw.pop('notify', {})
  if isinstance(notify.get('to', []), str):
    notify['to'] = [notify['to']]
  env = core.get('env')
  if env not in ENVS:
    raise ConfigError(f'{path}: [arborist] env must be one of {", ".join(ENVS)}, got {env!r}')
  try:
    refuse_env(env)
  except SafetyError as error:
    raise ConfigError(f'{path}: {error}')
  if 'home' not in core:
    raise ConfigError(f'{path}: [arborist] home is required')

  def resolve(p):
    p = Path(p).expanduser()
    return p if p.is_absolute() else (path.parent / p).resolve()

  params = _flatten(raw)
  for item in overrides:
    key, sep, value = item.partition('=')
    if not sep or not key:
      raise ConfigError(f'--set expects key=value, got {item!r}')
    params[key.strip()] = _parse_value(value.strip())

  return Config(
    path=path,
    env=env,
    home=resolve(core['home']),
    pipeline=core.get('pipeline', 'arborist.pipeline'),
    pipeline_path=tuple(str(resolve(p)) for p in core.get('pipeline_path', [])),
    memory_gb=float(core.get('memory_gb', 24)),
    workers=int(core.get('workers', 4)),
    params=params,
    notify={'to': list(notify.get('to', [])), 'from': notify.get('from', 'arborist@lji.org'),
            'smtp_host': notify.get('smtp_host', 'smtp.lji.org'), 'smtp_port': int(notify.get('smtp_port', 25))},
  )
