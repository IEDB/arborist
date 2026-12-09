# Arborist CLI: design decisions

Branch `rewrite/arborist-cli`. Design source: `~/reports/1209-arborist-oom/rewrite_design_v2_37177.md` and the follow-up answers (`dan_followup_37177.md`). Each entry: decision, reason, consequence.

## Framework

1. **Custom thin framework, no workflow engine.**
   - **Why:** the checks needed (content keys, release identity, gate, publish/rollback, one report) are not provided by Snakemake, Nextflow, Dagster, Prefect, Luigi, Airflow, DVC or doit (v2 §6). The DAG is small: about 15 stages and one species fan-out.
   - **Consequence:** the framework is ours to maintain (about 1,600 lines including the CLI at the first milestone; the v2 budget of ≤1,500 for the core is tracked in each milestone). If it needs distributed execution, an engine can sit behind the same CLI.
2. **Stdlib only in the framework** (`sqlite3`, `tomllib`, `hashlib`, `subprocess`, `fcntl`).
   - **Why:** nothing to install on EL8 beyond Python ≥3.11 (dev has 3.11.5), and nothing that can drift.
   - **Consequence:** stages may use polars and the existing tools; the orchestrator does not.
3. **A stage is a Python function with declared `inputs`, `outputs`, `params`, `files`, `per`, `mem_gb`, `threads`, `code`.**
   - **Why:** the dependency graph, the keys and the plan come from declarations only. Nothing is inferred from paths.
   - **Consequence:** a stage that reads something undeclared fails with `UndeclaredError`.
4. **Content key = sha256 of (stage, code version, parameter values, content of declared input files, fan-out item, keys of declared inputs, force salt).**
   - **Why:** "in place" must mean "built from exactly these inputs and this code". Timestamps lie, and file existence lies more.
   - **Consequence:** a new FASTA means a new proteome key, which means a new index key. A stale index can never be used next to it.
5. **Code version = hash of the stage's module file plus declared extra files (`code=` globs).**
   - **Why:** this is the safe choice offered to Dan: any edit rebuilds, while a forgotten manual version bump would reuse stale output.
   - **Consequence:** cosmetic edits to a stage module rebuild that stage and its dependents.
6. **External input files are keyed by content (`files=`), cached by (path, size, mtime) in the ledger.**
   - **Why:** touching a file must not rebuild anything; changing its bytes must.
   - **Consequence:** the first plan after a change re-hashes that file once.
7. **Atomic commit by rename, no marker files.**
   - **How:** a job writes into `home/tmp/<uuid>/`; on success the directory is renamed to `store/<stage>/<item>/<key>/` and made read-only.
   - **Why:** Dan rejected `done.json`. Rename is atomic on one filesystem, so a directory in the store is complete by construction.
   - **Consequence:** `home/` must be one filesystem; `tmp/` is cleared at the start of every run, under the run lock.
8. **One SQLite ledger (`home/state.db`)** holds runs, jobs, artifacts (file list, sizes, sha256, code, params, inputs), metrics, published pointers and events.
   - **Why:** one place for status, reports and the dashboard.
   - **Consequence:** "in place" = ledger row for the key, plus the directory exists, plus file sizes match. No hashing at check time. `arborist ledger rebuild` restores it from the store and `runs/<id>/{manifest.json,result.json,jobs.jsonl}`.
9. **One child process per job** (`python -m arborist.job SPEC`).
   - **Why:** isolation (a crash or OOM kills one job, not the orchestrator), one log per job, and kernel-measured peak RSS via `wait4`.
   - **Consequence:** small per-job start-up cost. Peak RSS is the job's process tree as reported by the kernel for that child.
10. **Scheduling uses declared `mem_gb` against `memory_gb` from the config, and `workers` for concurrency.**
    - **Why:** a soft budget the scheduler respects, with measured peaks in the report.
    - **Consequence:** the hard ceiling is still the system unit's `MemoryMax=` (to be installed by root once; not part of this branch's code).
11. **Fan-out items come from a declared stage output** (`@pipeline.fan_out('species', stage='organism')`).
    - **Why:** the species list is data. Its jobs are planned once the list exists.
    - **Consequence:** the plan shows per-species stages as `pending` until `organism` is in place.
12. **`--force` salts the forced jobs' keys with the run id.**
    - **Why:** the store is append-only. A forced rebuild gets a new key and dependents follow, and `resume` of the same run reuses what it already rebuilt.
13. **Resume = re-plan the same run.**
    - **Why:** a single rule for every stage. Finished keys are in place, so only the rest runs.
    - **Consequence:** there is no per-stage resume logic anywhere.
14. **Config is one TOML per deployment** (`[arborist]` core keys plus stage parameter tables). `--set key=value` overrides one value. Stage code reads only declared params via `ctx.param`.
15. **Metrics are a pipeline output** (`metrics.tsv`, long format, `#arborist-metrics schema=N` header), loaded into the ledger per run, including runs that reuse the artifact.
    - **Why:** the report and the dashboard read one table; history is a query across runs.
16. **Runs are tagged** with env, kind and any `--tag` (e.g. `golden`), so trends can exclude test and replay runs.

## Reporting and the dashboard

17. **The gate is a pipeline function, run by the framework after the jobs, not a stage.**
    - **Why:** the gate compares with a *baseline run* chosen from the ledger. A stage's output must depend only on its declared inputs, or content keys would lie.
    - **Consequence:** `@pipeline.gate fn(current, baseline, config) -> (level, findings)`. The verdict is stored in the ledger `gates` table. A run whose target produces no metrics is not gated.
18. **Baseline = what is published for the env; otherwise the last finished weekly/refresh run of the env with metrics, never one tagged `golden`.** Runs with a different metrics schema version are not compared; the report says so.
19. **One verdict line per run:** `[ENV] Arborist <run> GREEN|YELLOW|RED - <reason>`. A failed or interrupted run is RED with the failing stage/item. Otherwise the gate's level and first finding. With no gate in the target, GREEN "finished (no gate in this target)".
20. **Report** (`runs/<id>/report.html`, `arborist report`) is generated from the ledger only. Sections:
    - verdict and identity (inputs, code, tags)
    - stages: job counts, summed job time, peak RSS vs declared memory, flagged when over budget
    - failures with log tail and the exact resume command
    - gate findings
    - TOTAL metrics vs baseline, largest per-species changes
    - output files with sizes and sha256
    - what is published
21. **Dashboard** (`home/dashboard/index.html`, `arborist dashboard`, rewritten after every run):
    - **Contents:** published pointers, recent runs with verdicts, TOTAL metrics over time with a trend line, per-stage time and peak memory across runs.
    - **Form:** static HTML with no server and no JavaScript. Golden and non-weekly runs stay out of the trends.

## Modules (port or wrap)
Filled in as stages are wired.
