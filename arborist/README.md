# arborist (orchestration CLI)

One command to run, watch, resume and publish Arborist builds. Branch `rewrite/arborist-cli`. The existing Makefile pipeline is untouched and still runs.

```
python -m arborist --config dev.toml run weekly --check     # the plan: in place / BUILD + why / pending + what it waits for
python -m arborist --config dev.toml run weekly             # everything a publish needs, plus metrics and the gate
python -m arborist --config dev.toml run refresh --uniprot 2026_05
python -m arborist --config dev.toml status                 # what is running or ran last, per stage; what is published
python -m arborist --config dev.toml resume                 # after a failure: only what is not in place runs
python -m arborist --config dev.toml rerun assign --species 9606
python -m arborist --config dev.toml run assign --species 9606 --species 1773
python -m arborist --config dev.toml report                 # verdict, stages, memory, metrics vs baseline, outputs
python -m arborist --config dev.toml publish RUN --to dev   # gate must be GREEN, or --approve
python -m arborist --config dev.toml rollback dev
python -m arborist --config dev.toml dashboard              # home/dashboard/index.html
python -m arborist --config dev.toml gc --keep 4            # delete stored outputs no kept run uses
```

Configuration: one TOML per deployment; see [config.example.toml](config.example.toml). Stages never read environment variables.

## How it decides what to build
- **Declarations.** Every stage declares its inputs (other stages), outputs (file names), parameters and fan-out (per species). The graph and the plan come from these alone.
- **Keys.** Every job's output is stored under a key: a hash of the stage's code, its parameter values, the content of declared input files and the *content* of its inputs' outputs. A stage rebuilt to identical bytes therefore leaves everything downstream in place.
- **The plan.** A job is *in place* when an output with its key is committed and still there. Otherwise the plan says `BUILD` and why: never built, code changed, parameter changed, input file changed, input changed, forced. A stage whose input must be (re)built first is `pending`, and the plan names the input it waits for.
- **Atomic commit.** A job writes into a private temp directory. Only a finished job is renamed into the store, which is read-only, so the store never holds partial output.
- **The ledger.** `home/state.db` records runs, jobs, outputs, metrics, gate verdicts and publishes. `arborist ledger rebuild` recreates it from disk.

## Layout under `home`
```
store/<stage>/<item>/<key>/      outputs (item "_" for single jobs), read-only
runs/<run-id>/                   manifest.json, result.json, jobs.jsonl, log/<stage>/<item>.log, report.html
published/<env>/latest|previous  symlinks to published/<env>/runs/<run-id>/ (what nginx serves)
dashboard/index.html             runs, verdicts, totals over time, stage time and memory
tmp/                             jobs in progress
state.db                         the ledger
```

## The pipeline
`arborist/pipeline/` declares the Arborist stages:
- iedb, taxdmp
- iedb_tables, organism, organism_owl
- protein_inputs, species_data
- proteome, assign, combine
- metrics, mappings, protein_tree
- molecule, disease, export

What is ported and what is wrapped, and why: [DECISIONS.md](DECISIONS.md). `arborist/ops/` has the systemd unit (hard memory ceiling) and the weekly timer; root installs them once.

## Tests
```
_venv/bin/python -m pytest arborist/tests -q -p no:cacheprovider
```
Offline. The framework is tested on a toy pipeline (`arborist/tests/toy/`); the real stages on fixtures (`arborist/tests/real_fixtures.py`: an IEDB dump rebuilt from `tests/build`, a synthetic taxdump, tiny ontologies). Assignment tests need blastp, mmseqs and PEPMatch; the full weekly also needs Java, ROBOT and LDTab. They are skipped where missing.
