# arborist (orchestration CLI)

One command to run, watch, resume and publish Arborist builds. Branch `rewrite/arborist-cli`. The existing Makefile pipeline is untouched and still runs.

```
python -m arborist --config dev.toml run weekly --check     # the plan: in place / BUILD + why / pending + what it waits for
python -m arborist --config dev.toml run weekly             # everything a publish needs, plus metrics and the gate
python -m arborist --config dev.toml run refresh --uniprot 2026_05
python -m arborist --config dev.toml status                 # what is running or ran last, per stage; what is published
python -m arborist --config dev.toml resume                 # after a failure, a stop or a killed process: only what is not in place runs
python -m arborist --config dev.toml rerun assign --species 9606
python -m arborist --config dev.toml run assign --species 9606 --species 1773
python -m arborist --config dev.toml report                 # verdict, stages, memory, metrics vs baseline, outputs
python -m arborist --config dev.toml publish RUN --to dev   # gate must be GREEN, or --approve
python -m arborist --config dev.toml rollback dev
python -m arborist --config test.toml publish RUN --to test --remote dmarrama@arborist-dev:/home/dmarrama/arborist-published   # dev host only
python -m arborist --config dev.toml dashboard              # home/dashboard/index.html
python -m arborist --config dev.toml gc --keep 4            # delete stored outputs no kept run uses
python -m arborist --config dev.toml watch                  # one UniProt poll: new settled release? builds nothing
python -m arborist --config dev.toml heartbeat --max-age-days 8   # exit 1 + mail if no weekly finished lately
python -m arborist --config dev.toml diff RUN /mnt/golden/proteins:/mnt/golden/organisms:/mnt/golden/arborist
python -m arborist --config dev.toml diff --twice weekly --work /tmp/noise   # same inputs, two fresh builds: the noise list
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

## The golden check (`arborist diff`)
- **What it compares:** the pipeline's golden set (`PIPELINE.compare(...)` in `pipeline/__init__.py`): the 4 consumer TSVs, the 3 combined tables and the 4 consumer OWLs. `--file NAME` picks others.
- **Sides:** a run id (its published dir, then the published stage's artifact, then its other single-job artifacts), or `DIR[:DIR...]` searched by file name.
- **Criterion:** row-identical. Without ignores, a file passes only if its bytes are identical. Otherwise the report lists header changes, rows only on one side (exact counts), the first differing row, row order, the final newline, and for TSVs the columns that differ between rows paired on a unique key (the first column, or `--key COL`). Exit 1 on any difference.
- **Ignores:** nothing is normalized. `--ignore-order` and `--ignore-lines REGEX` exist for differences Dan accepts, and every use is printed with counts.
- **Golden criterion (Dan, 2026-12-24):** `all-peptide-assignments.tsv`, `epitope-mappings.tsv`, `source-parents.tsv` and `parent-proteins.tsv` are compared as multisets of rows (today's code does not write them in a stable order); the output names them and marks each one. `--strict-order` compares their order too. Every other file is byte-exact.
- **`--previous DIR`:** derives `epitope-mappings_new.tsv` for a run that was not published, against DIR (laid out like a published run), so it can be compared too.
- **Noise:** `--twice TARGET` builds twice in fresh homes; `--twice-cmd 'CMD {dir}' --seed DIR` runs any command (the old code) twice, each in its own copy of DIR.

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
