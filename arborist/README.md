# arborist (orchestration CLI)

One command to run, watch, resume and publish Arborist builds. Work in progress on branch `rewrite/arborist-cli`. The existing Makefile pipeline is untouched.

```
python -m arborist --config dev.toml run weekly --check   # the plan: what is in place, what will be built and why
python -m arborist --config dev.toml run weekly
python -m arborist --config dev.toml status
python -m arborist --config dev.toml resume               # after a failure
python -m arborist --config dev.toml rerun assign --species 9606
python -m arborist --config dev.toml report
```

## How it decides what to build
- **Declarations.** Every stage declares its inputs (other stages), outputs (file names), parameters and fan-out (per species). The plan is derived from these alone.
- **Keys.** Every job's output is stored under a key: a hash of the stage code, its parameter values, the content of declared input files, and the keys of its inputs.
- **In place.** A job is *in place* when an output with that key was committed and is still there. Otherwise the plan says `BUILD` and why: never built, code changed, parameter changed, input file changed, input changed, forced.
- **Atomic commit.** A job writes to a private temp directory. Only a finished job is renamed into the store, so the store never holds partial output. Stored outputs are read-only.
- **The ledger.** `home/state.db` records runs, jobs, outputs, metrics and publishes. `arborist ledger rebuild` recreates it from disk.

## Layout under `home`
```
store/<stage>/<item>/<key>/   outputs (item "_" for single jobs)
runs/<run-id>/                manifest.json, result.json, jobs.jsonl, log/<stage>/<item>.log, report.html
tmp/                          jobs in progress
state.db                      the ledger
```

## Tests
```
_venv/bin/python -m pytest arborist/tests -q -p no:cacheprovider
```
Offline, on a toy pipeline with the same shape as Arborist (`arborist/tests/toy/`).

`python -m arborist dashboard` writes `home/dashboard/index.html`: what is published, recent runs with verdicts, totals over time, stage time and memory across runs. Every run also writes `runs/<id>/report.html`.

Decisions and reasons: [DECISIONS.md](DECISIONS.md).
