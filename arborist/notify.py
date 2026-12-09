"""One mail per finished run: the report's text as the body, report.html attached.

Subject = the report's verdict line ("[DEV] Arborist <run> RED - <reason>"),
so a success digest and a failure alert are the same message with a different
verdict. Recipients come from [notify] in the deployment config; an empty
list sends nothing (the default, and what dev should use unless asked).
A mail that cannot be sent is reported, never raised: it must not change
the run's own result.
"""

import smtplib
from email.message import EmailMessage

from .report import collect, html_report, subject, text_report


def send_run_mail(home, run_id, out=print):
  settings = home.config.notify
  if not settings['to']:
    return False
  data = collect(home, run_id)
  message = EmailMessage()
  message['Subject'] = subject(data)
  message['From'] = settings['from']
  message['To'] = ', '.join(settings['to'])
  if data['level'] == 'RED':
    message['X-Priority'] = '1'
  message.set_content(text_report(home, run_id, data))
  message.add_attachment(html_report(home, run_id, data).encode(), maintype='text', subtype='html',
                         filename=f'arborist-{run_id}.html')
  try:
    with smtplib.SMTP(settings['smtp_host'], settings['smtp_port'], timeout=30) as smtp:
      smtp.send_message(message)
  except OSError as error:
    out(f'warning: run mail not sent ({settings["smtp_host"]}): {error}')
    return False
  out(f'mailed  {message["Subject"]}  -> {message["To"]}')
  return True
