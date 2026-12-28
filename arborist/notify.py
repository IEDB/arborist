"""Mail from the CLI: one mail per finished run, and the UniProt watch's verdicts.

A run mail's subject is the report's verdict line ("[DEV] Arborist <run> RED - <reason>"),
so a success digest and a failure alert are the same message with a different verdict;
the body is the text report, report.html is attached. Recipients come from [notify] in
the deployment config; an empty list sends nothing (the default, and what dev should use
unless asked). A mail that cannot be sent is reported, never raised: it must not change
the run's own result.
"""

import smtplib
from datetime import datetime, timedelta
from email.message import EmailMessage

from .report import collect, html_report, subject, text_report


def send(settings, message, out=print, what='mail'):
  """Send `message` to [notify] to; False (with a warning) when unset or unsent."""
  if not settings['to']:
    return False
  message['From'] = settings['from']
  message['To'] = ', '.join(settings['to'])
  try:
    with smtplib.SMTP(settings['smtp_host'], settings['smtp_port'], timeout=30) as smtp:
      smtp.send_message(message)
  except OSError as error:
    out(f'warning: {what} not sent ({settings["smtp_host"]}): {error}')
    return False
  out(f'mailed  {message["Subject"]}  -> {message["To"]}')
  return True


def send_text(settings, subject_line, body, urgent=False, out=print):
  message = EmailMessage()
  message['Subject'] = subject_line
  if urgent:
    message['X-Priority'] = '1'
  message.set_content(body)
  return send(settings, message, out)


def send_run_mail(home, run_id, out=print):
  if not home.config.notify['to']:
    return False
  data = collect(home, run_id)
  message = EmailMessage()
  message['Subject'] = subject(data)
  if data['level'] == 'RED':
    message['X-Priority'] = '1'
  message.set_content(text_report(home, run_id, data))
  message.add_attachment(html_report(home, run_id, data).encode(), maintype='text', subtype='html',
                         filename=f'arborist-{run_id}.html')
  return send(home.config.notify, message, out, what='run mail')


def heartbeat(home, max_age_days=8, kinds=('weekly', 'refresh'), now=None, out=print):
  """0 if a run of `kinds` finished in this env within max_age_days; else say so, mail, and
  return 1. Run it from a timer separate from the build (design §5: silence is not success)."""
  ledger, env, what = home.ledger, home.config.env, '/'.join(kinds)
  marks = ','.join('?' * len(kinds))
  row = ledger.one(f"SELECT id, ended FROM runs WHERE env=? AND status='done' AND kind IN ({marks}) "
                   'ORDER BY ended DESC LIMIT 1', env, *kinds)
  now = now or datetime.now().astimezone()
  if row and now - datetime.fromisoformat(row['ended']) <= timedelta(days=max_age_days):
    out(f'ok: {row["id"]} finished {row["ended"]}')
    return 0
  last = (f'last finished {what} run: {row["id"]} at {row["ended"]}, more than {max_age_days} days ago'
          if row else f'no finished {what} run in {env} at all')
  out(f'STALE: {last}')
  send_text(home.config.notify, f'[{env.upper()}] Arborist heartbeat: no finished run in {max_age_days} days',
            f'{last}.\nCheck the timer, the host and `arborist status`.', urgent=True, out=out)
  return 1
