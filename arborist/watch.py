"""`arborist watch`: is there a new, settled UniProt release? (port of ops/uniprot-cron/watch-release.py)

Three independent signals must agree before a release counts:
  1. FTP reldate.txt          (conditional GET on the stored ETag)
  2. rest.uniprot.org header  x-uniprot-release (what proteome selection reads)
  3. reference_proteomes/RELEASE.metalink <version>
A new release is confirmed once it has held for `stability_hours` (default 48): by its
own Last-Modified when the FTP sends one, else by two polls that far apart.

Same rules as the script; what changed is where state lives and what it does:
  - state is in the ledger (table `watch`), not /var/lib/arborist-uniprot-watch;
    every poll is a ledger event, so "what does the watch think" is `arborist status`
  - it builds nothing: on confirmation it prints and mails the exact refresh command
    (`arborist run refresh --uniprot RELEASE`)
  - mail goes to [notify] of the deployment config (empty = no mail)
"""

import re
import socket
import urllib.error
import urllib.request
from datetime import datetime, timedelta, timezone
from email.utils import parsedate_to_datetime

from .notify import send_text

RELDATE_URL = ('https://ftp.uniprot.org/pub/databases/uniprot/current_release/'
               'knowledgebase/complete/reldate.txt')
REST_URL = 'https://rest.uniprot.org/uniprotkb/P05067.json'
METALINK_URL = ('https://ftp.uniprot.org/pub/databases/uniprot/current_release/'
                'knowledgebase/reference_proteomes/RELEASE.metalink')
RELEASE_RE = re.compile(r'Release (\d{4}_\d{2})')
SWISSPROT_DATE_RE = re.compile(r'Swiss-Prot Release \d{4}_\d{2} of (\S+)')
METALINK_VERSION_RE = re.compile(r'<version>\s*(\d{4}_\d{2})\s*</version>')
HTTP_TIMEOUT = 30
USER_AGENT = 'arborist-watch/1 (+dmarrama@lji.org)'
EXIT_FETCH_FAILED = 70


class FetchError(RuntimeError):
  pass


def iso(moment):
  return moment.strftime('%Y-%m-%dT%H:%M:%SZ')


def parse_iso(value):
  return datetime.strptime(value, '%Y-%m-%dT%H:%M:%SZ').replace(tzinfo=timezone.utc) if value else None


def parse_http_date(value):
  if not value:
    return None
  try:
    moment = parsedate_to_datetime(value)
  except (TypeError, ValueError):
    return None
  return moment if moment.tzinfo else moment.replace(tzinfo=timezone.utc)


def _open(request):
  try:
    return urllib.request.urlopen(request, timeout=HTTP_TIMEOUT)
  except urllib.error.HTTPError as error:
    if error.code == 304:
      return error
    raise FetchError(f'{request.full_url}: HTTP {error.code}') from error
  except (urllib.error.URLError, socket.timeout, OSError) as error:
    raise FetchError(f'{request.full_url}: {error}') from error


def fetch_reldate(etag):
  headers = {'User-Agent': USER_AGENT}
  if etag:
    headers['If-None-Match'] = etag
  response = _open(urllib.request.Request(RELDATE_URL, headers=headers))
  if getattr(response, 'code', None) == 304:
    return {'not_modified': True}
  body = response.read().decode('utf-8', 'replace')
  release = RELEASE_RE.search(body)
  if not release:
    raise FetchError(f'reldate.txt has no release string: {body[:200]!r}')
  date = SWISSPROT_DATE_RE.search(body)
  return {'not_modified': False, 'release': release.group(1), 'release_date': date.group(1) if date else None,
          'etag': response.headers.get('ETag', ''), 'last_modified': response.headers.get('Last-Modified', '')}


def fetch_rest_release():
  request = urllib.request.Request(REST_URL, headers={'User-Agent': USER_AGENT}, method='HEAD')
  release = _open(request).headers.get('x-uniprot-release')
  if not release:
    raise FetchError('rest.uniprot.org sent no x-uniprot-release header')
  return release.strip()


def fetch_metalink_version():
  body = _open(urllib.request.Request(METALINK_URL, headers={'User-Agent': USER_AGENT})).read()
  version = METALINK_VERSION_RE.search(body.decode('utf-8', 'replace'))
  if not version:
    raise FetchError('RELEASE.metalink has no <version>')
  return version.group(1)


FETCHERS = {'reldate': fetch_reldate, 'rest': fetch_rest_release, 'metalink': fetch_metalink_version}


def decide(state, release, now, stability_hours, released_at=None):
  """known | sighted | settling | confirmed, for a release all three sources agree on."""
  if release == state.get('last_seen_release'):
    return 'known'
  window = timedelta(hours=stability_hours)
  if released_at and now - released_at >= window:
    return 'confirmed'
  if state.get('pending_release') != release:
    return 'sighted'
  first_seen = parse_iso(state.get('pending_first_seen_at'))
  if first_seen and now - first_seen >= window:
    return 'confirmed'
  return 'settling'


def poll(state, now, stability_hours, fetch=FETCHERS):
  """One poll: (verdict, release, message lines). Updates `state` in place.
  verdicts: failed, disagree, baseline, known, sighted, settling, confirmed."""
  fresh = not state
  released_at = None
  try:
    reldate = fetch['reldate'](state.get('reldate_etag', ''))
    if reldate['not_modified']:
      reldate_release = state.get('last_seen_release')
      if not reldate_release:
        raise FetchError('reldate.txt returned 304 but no release is stored yet')
    else:
      reldate_release = reldate['release']
      state['reldate_etag'] = reldate['etag']
      state['reldate_last_modified'] = reldate['last_modified']
      state['last_seen_release_date'] = reldate['release_date']
    released_at = parse_http_date(state.get('reldate_last_modified', ''))
    rest_release, metalink_release = fetch['rest'](), fetch['metalink']()
  except FetchError as error:
    state['last_poll_at'], state['last_poll_error'] = iso(now), str(error)
    return 'failed', None, [f'Release poll failed, no release decision made: {error}']

  state['last_poll_at'] = iso(now)
  state.pop('last_poll_error', None)
  state['rest_release_header'], state['metalink_version'] = rest_release, metalink_release
  sources = {reldate_release, rest_release, metalink_release}
  seen = f'reldate.txt={reldate_release} rest={rest_release} metalink={metalink_release}'
  if len(sources) != 1:
    state['pending_release'] = state['pending_first_seen_at'] = None
    return 'disagree', None, [seen, 'Sources disagree (likely a mirror mid-sync); the next poll re-checks.']

  release = sources.pop()
  if fresh:
    state.update(last_seen_release=release, first_seen_at=iso(released_at or now), confirmed_at=iso(now),
                 pending_release=None, pending_first_seen_at=None)
    return 'baseline', release, [seen, f'Adopted {release} as the baseline; nothing to refresh.']
  verdict = decide(state, release, now, stability_hours, released_at)
  if verdict == 'known':
    return verdict, release, [seen, f'No new release (still {release}).']
  if verdict == 'sighted':
    state['pending_release'], state['pending_first_seen_at'] = release, iso(now)
    return verdict, release, [seen, f'{release} sighted (was {state.get("last_seen_release")}); holding for '
                                    f'{stability_hours}h of stability before confirming.']
  if verdict == 'settling':
    return verdict, release, [seen, f'{release} still settling since {state.get("pending_first_seen_at")}.']
  previous = state.get('last_seen_release')
  state.update(last_seen_release=release, first_seen_at=state.get('pending_first_seen_at') or iso(released_at or now),
               confirmed_at=iso(now), pending_release=None, pending_first_seen_at=None)
  age = f'released {iso(released_at)}' if released_at else 'release date unknown'
  return 'confirmed', release, [seen, f'UniProt {release} is settled ({age}; previous {previous}).',
                                'Nothing was built. To refresh proteomes for it:',
                                f'  arborist run refresh --uniprot {release}']


def watch(home, stability_hours=48, notify=True, out=print, fetch=FETCHERS, now=None):
  """Poll once, store the state and the outcome in the ledger, mail the outcome; return an exit code."""
  ledger = home.ledger
  state = ledger.watch_state('uniprot')
  now = now or datetime.now(timezone.utc)
  verdict, release, lines = poll(state, now, stability_hours, fetch)
  ledger.set_watch_state('uniprot', state)
  ledger.event(None, 'watch', f'{verdict}' + (f' {release}' if release else '') + ': ' + ' | '.join(lines))
  for line in lines:
    out(line)
  if notify and verdict != 'settling':
    subject = {'failed': 'Arborist UniProt watch FAILED', 'disagree': 'Arborist UniProt watch: sources disagree',
               'confirmed': f'Arborist UniProt watch: {release} CONFIRMED'}.get(
                 verdict, f'Arborist UniProt watch: {verdict} {release}')
    send_text(home.config.notify, f'[{home.config.env.upper()}] {subject}', '\n'.join(lines),
              urgent=verdict in ('failed', 'confirmed'), out=out)
  return EXIT_FETCH_FAILED if verdict == 'failed' else 0


def describe(home):
  """One status line for `arborist status`."""
  state = home.ledger.watch_state('uniprot')
  if not state:
    return None
  line = f'uniprot  {state.get("last_seen_release")} (confirmed {state.get("confirmed_at")})'
  if state.get('pending_release'):
    line += f'; {state["pending_release"]} pending since {state["pending_first_seen_at"]}'
  if state.get('last_poll_error'):
    line += f'; last poll FAILED: {state["last_poll_error"]}'
  return line + f'; last poll {state.get("last_poll_at")}'
