import sys

from .cli import main

sys.stdout.reconfigure(line_buffering=True)   # a run's log file (nohup, systemd) shows each line as it happens
sys.exit(main())
