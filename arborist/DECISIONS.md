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
4. **Job key = sha256 of (stage, code version, parameter values, content of declared input files, fan-out item, *content* of declared inputs' outputs, force salt).**
   - **Why:** "in place" must mean "built from exactly these inputs and this code". Timestamps lie, and file existence lies more.
   - **Consequence:** a new FASTA means a new proteome key, which means a new index key. A stale index can never be used next to it.
   - **Early cutoff** (changed in milestone 3, found by a test): an input counts by the sha256 of its output files, not by its own key. A rebuilt stage that produces identical bytes leaves everything downstream in place. Example: the organism tree is rebuilt every week, but assign only reruns when what it reads actually changed.
   - **Cost:** a stage whose input must still be (re)built shows as `pending (waits for X, then decided by its output)`. The plan says so, rather than guessing.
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
   - **Consequence:** "in place" = ledger row for the key, plus the directory exists, plus file sizes match. No hashing at check time. `arborist ledger rebuild` restores it from the store, `runs/<id>/{manifest.json,result.json,jobs.jsonl,gate.json}` and the `published/<env>/{latest,previous}` symlinks; only events are lost.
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
    - **Why:** the store is append-only. A forced rebuild gets a new key, and `resume` of the same run reuses what it already rebuilt.
    - **Consequence:** dependents rebuild only if the forced output differs (early cutoff).
13. **Resume = re-plan the same run.**
    - **Why:** a single rule for every stage. Finished keys are in place, so only the rest runs.
    - **Consequence:** there is no per-stage resume logic anywhere.
14. **Config is one TOML per deployment** (`[arborist]` core keys plus stage parameter tables). `--set key=value` overrides one value. Stage code reads only declared params via `ctx.param`.
15. **Metrics are a pipeline output** (`metrics.tsv`, long format, `#arborist-metrics schema=N` header), loaded into the ledger per run, including runs that reuse the artifact.
    - **Why:** the report and the dashboard read one table; history is a query across runs.
16. **Runs are tagged** with env, kind and any `--tag` (e.g. `golden`), so trends can exclude test and replay runs.

### Added in milestone 3

- **Hints** (`hints=[...]`): an upstream stage a stage may read without it entering the key. Used once, for proteome selection: a selection is identified by UniProt release + species, as today. The species row and peptides used for the tiebreak are read as hints, so the weekly IEDB update does not reselect proteomes.
- **Secrets** (`secrets=[...]`): params passed to the stage but never keyed or recorded (the MySQL password file path).
- **Split stages** (`split='species'`): one job writes `<first output>/<item>/` per item. A per-item consumer is keyed only on its own item directory, so a species whose peptides and sources did not change keeps its assign result. Test: one peptide of species 108 changed, only assign [108] reran.
- **Explicit version** (`version='...'`): replaces source hashing for one stage. Used only for proteome. A UniProt fetch for every species must not be triggered by a code edit. Reselection happens on a new release, a version bump, or `arborist rerun proteome --species X`. **Decision for Dan**, kept at today's behaviour until he says otherwise.
- **`--species`** on `run` and `rerun`: restrict per-species stages to some species. Stages that need every species (combine) are listed as pending and not run.
- **Resolvers see every value**, not just `auto`: they pick (newest readable IEDB snapshot) and refuse (an unreadable snapshot, with the readable list) at plan time, before anything runs.

### Added after milestone 4 (task 37177, increment 2)

- **SIGTERM is Ctrl-C.** `systemctl stop` (or `kill`) stops the running jobs, records the run as `interrupted` and exits 143. Before, the run stayed `running` and its jobs kept going.
- **Plain `resume` continues any unfinished run:** failed, interrupted, or still marked `running` although its process is gone (SIGKILL, OOM, reboot). A run that really runs is refused by the lock, as a second `run` is.
- **`tmp/` is cleared of everything** at the start of a run or resume, including job spec files a killed orchestrator left behind. Before, one leftover spec file made every later run crash.
- **`arborist diff` is the golden check** (design increment 2). Criterion: row-identical (Dan, question 7).
  - **Nothing is normalized.** A row is a line; quoting, line endings and the final newline count.
  - **Ignores:** `--ignore-order` and `--ignore-lines REGEX` exist only for differences Dan accepts, and each use is printed with what it ignored.
  - **The golden set is a pipeline declaration** (`PIPELINE.compare`): the 4 consumer TSVs (`epitope-mappings`, `_new`, `parent-proteins`, `source-parents`), the 3 combined tables (`all-peptide-assignments`, `all-source-data`, `all-species-data`) and the 4 consumer OWLs (`disease-tree`, `molecule-tree`, `molecule-tree-with-gene`, `subspecies-tree`). The design said "6 TSVs" without naming them; all 7 TSVs behind the consumer files are compared.
  - **Noise:** `--twice` builds twice from scratch; `--twice-cmd` runs any command (the old code) twice on copies of a seed directory. A difference between two identical-input builds goes on the noise list Dan signs.
  - **Memory:** one 16-byte digest per distinct row. It holds no file in memory, but scales with row count.
  - **Golden criterion (Dan, 2026-12-24):** the four files whose row order today's code does not keep stable (`all-peptide-assignments`, `epitope-mappings`, `source-parents`, `parent-proteins`) are declared `unordered` in `PIPELINE.compare` and compared as multisets; the diff output names them. `epitope-mappings_new.tsv` stays byte-exact (the stricter choice; a difference there is listed for Dan).
  - **`--previous DIR`** derives publish-time files for an unpublished run with the pipeline's own publish function, in a temporary directory removed after the comparison.
- **Prod is refused in code** (`arborist/safety.py`, Dan 2026-12-25): a config with `env = "prod"` does not load; `publish`/`rollback` refuse `prod`; remote targets must be the dev host and outside dev's live tree.
- **Memory budgets from measurement:** the scheduler reserves max(declared `mem_gb`, 1.25 × the highest peak RSS this stage and item ever reached). A species that once peaked high (human) is not started beside jobs the budget cannot hold; the reservation is recorded per job.
- **Retry of incomplete outputs:** a stage may declare `retry=fn(output dir)`; proteome uses it for `fetch-skipped.tsv`, so a selection with a skipped UniProt fetch is redone by the next run, as main's assign does.
- **Jobs follow their orchestrator:** each job arms PR_SET_PDEATHSIG and stops its process group when the orchestrator dies or stops it, so no orphan keeps writing after a SIGKILL or an OOM kill.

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

| Stage | Today | Decision | Reason |
|---|---|---|---|
| `iedb` | `update-cache`, `mysql2tsv` (MySQL → TSV.gz cache) | **rewrite** (small) | the piping itself. Snapshot chosen/validated at plan time; password via a 0600 option file, never on argv; `iedb.dump` replays a saved dump offline. Output formatting keeps mysql2tsv's quirks (CR stripped; `NULL` removed from every field, substrings included, as `qsv replace` does). |
| `taxdmp` | Makefile curl + hand-edited `TAXDMP_VERSION` | **rewrite** (small) | param `taxdmp.version`; `taxdmp.file` for an offline copy |
| `uniprot.release` | read from headers only by the watch | **param + resolver** | `auto` reads `x-uniprot-release`; the release keys proteome selections |
| `iedb_tables` | Nanobot DB + `peptide.sql`, `peptide_source.sql`, `map_structure_ids.py` | **port the piping, keep the SQL and the mapping code** | plain SQLite with Nanobot's column types (from `src/iedb/column.tsv`/`datatype.tsv`), so SQL sorts identically. Keeps a Makefile quirk on purpose: peptide counts come from the unmapped rows. |
| `organism` | `src/organism/*.py` (James) | **wrap, scripts unchanged** | same arguments as the Makefile recipes, a private SQLite file; `qsv sort` done in Python. No Nanobot. The output database also gets the prefix table ldtab needs. |
| `organism_owl` | `ldtab export` + `robot merge` recipes | **wrap** | same commands; Java tools from `bin/` |
| `protein_inputs` | allergen.org curl, `csv2tsv.py`, `allergen_species_map.py`, copies of curated TSVs | **wrap** | scripts unchanged, run in a private `build/arborist` |
| `species_data` | each assign process read the full peptide table | **new (piping)** | one pass writes per-species Parquet slices (dtypes exactly as the full-table read). Enables per-species keys. |
| `proteome` | `select_proteome.py` loop, mutable `build/species` | **adapter, selector unchanged** | `ProteomeSelector` per species in a private build dir. Only selection files are kept, so `*mers` indexes and old ARC caches can never travel. PEPMatch indexes are their own per-species stage, `index` (2026-12-27, Dan): production holds `proteome_5mers.pepidx` in every `build/species/<id>/` (prod: 1,607 files, 65.11 GB; k=3 for the 8 species pepmatch-curation serves, 3.61 GB), and promote ships them to pepmatch-curation. `index` builds them with the same PEPMatch call as `select_proteome` (k=5) and `preprocess_3mers` (k=3), keyed on the selected FASTA's content, so an index is never stale; assign links it into the species dir and uses it, as today. `pepmatch.index = "scratch"` stores none and lets assign build k=5 in its scratch: only for a host without room for ~65 GB (the dev golden). `proteome.source` = `uniprot` or a directory to import (an existing `build/species`, a golden copy). |
| `assign` | `assign.py` loop with module globals | **adapter, handler unchanged** | `AssignmentHandler` per species in a private build dir, with symlinks to the read-only selection. Reproduces `expected-assignments.tsv` for the two non-vertebrate fixture species. |
| `combine` | `assign.combine_data` (all species in memory) | **port** | assignments and sources streamed line by line, in numeric species order; species-data keeps the polars logic. Only active species are combined; today every directory under `build/species` is, including inactive ones. Difference to be measured on the golden build. |
| `metrics` | `stats.py` appending a column to a mutable sheet in the repo root | **port the I/O, keep `compute_week_stats`** | written as the run's `metrics.tsv` and loaded into the ledger; history is across runs, not a sheet |
| gate | `alert.py` comparing the last two sheet columns; `diff_metrics.py` for promotion | **adapter, grading unchanged** | `compute_findings` + `compute_overview_findings` + `overall_status` on this run vs its baseline run; levels GREEN/YELLOW/ORANGE/RED; thresholds overridable under `[gate]` |
| `mappings` | `immunomebrowser.py` (writes into `build/arborist`) | **wrap** | run unchanged with `-b` on a private build dir linked to the combine output |
| `protein_tree` | `build.py` `__main__` against the shared Nanobot DB, then ldtab + ROBOT | **port `__main__` (I/O only), `build_tree` unchanged** | organism tree read from the organism stage's database (read-only); private database with the prefix table; same indexes, ldtab export, robot convert |
| `molecule` | ROBOT recipe, version IRI from `date` | **wrap** | same command; the date is the parameter `ontology.version_date` ("auto" = today, recorded), so a run is reproducible |
| `disease` | `src/disease/Makefile` (DOID, ONTIE `master`, Google Sheet; network) | **wrap** | the Makefile runs unchanged in a private copy with `ROBOT` and `TODAY` passed in. `disease.file` uses a given disease-tree.owl offline. |
| `export` | `make leidos` (rotation by `rm -rf`/`mv`) + e2e tests | **rewrite** | the consumer files under the same names (`proteins/`, `organisms/`), checked against the contract `tests/test_protein_output.py` asserted |
| publish | `make leidos` rotation; `promote-to-prod.sh` | **rewrite** | hard-linked run directory + atomic `latest`/`previous` symlinks. `epitope-mappings_new.tsv` is derived at publish time against what was live (as `generate_new_mappings.py`). Every change is a ledger event; `rollback` swaps back. |
| run mail | `notify_failure.py`, `alert.py` digest, `notify_email.py` | **rewrite** | one mail per run: subject = the verdict line, body = the text report, report.html attached. `[notify] to` is empty by default, so dev mails nobody unless configured. A failed send is a warning, never a run failure. |

**Not verified on this workstation:**
- **vertebrate assignment:** ARC imports `Bio.Blast.Applications`, which the local Biopython lacks; dev's environment has it
- **network and MySQL paths:** snapshot listing, table fetch, taxdmp/allergen download, UniProt selection, the disease tree from DOID/ONTIE/sheet
- **byte equality with today's outputs:** needs the golden build
- **ARC cache (changed behaviour, open for Dan):** today, a vertebrate's `arc-results.tsv` stays in the mutable species directory and is reused by the next run. Here it is not carried over, which is hidden state. A vertebrate whose slice changed reruns ARC.
  - **Measured on dev with the 12/08 inputs:**
    - assign over 1,710 species took 7h19m here, against 3h45m for today's code (old B, same box);
    - human alone took 2h29m, mostly mmseqs and then ARC: `mp.Pool(8)`, one blastp per sequence.
  - **The old cache also changes results.** When `arc-results.tsv` lacks some sources, `run_arc` rewrites `sources.fasta` with only those sources. The allergen BLAST that follows reads `sources.fasta`, so allergen names then depend on the cache's history. Old B lost them for 6,460 rows (9031, 9913, 9606). This build BLASTs all sources, as the 12/08 reference does.
  - **Options:** fresh ARC every run (today here), or an ARC result cache keyed on (sequence, ARC version) as an artifact. Dan's call.

## Not built yet (needs a decision, dev access or real data)
1. **Golden comparison on real data.** The tool exists (`arborist diff`, tested on fixtures). Still to do: run `weekly` on dev against a frozen copy of the 12/08–09 build, with `proteome.source` = that build's species and `iedb.dump` = its IEDB tables. Then `arborist diff` the run against that build, with `--robot` for the OWLs. Measure old-code noise with `--twice-cmd`. Dan brings the dev plan.
2. **Publishing to prod, and the pepmatch-curation `.pepidx` sync.** `publish --remote` exists (arborist/remote.py: rsync over ssh hard-linked against the live run, sha256 checked on the remote, atomic `latest`/`previous` switch, `rollback --remote`), but `safety.py` allows only the dev host and refuses dev's live tree: prod is out of scope (Dan, 2026-12-25). `promote-to-prod.sh` stays the way to prod.
3. **The full proteome selection report** (`report_proteomes.py`: candidates per species). The run report has a Proteomes section (species with a proteome, empty, skipped fetches, by proteome type; proteome changes and species that lost their proteome vs the baseline run) and the slowest jobs; it is rewritten whenever a stage finishes, so it is live during a run (verdict RUNNING).
4. **Installing `arborist watch`** as the weekly UniProt check. The command exists (a port of `ops/uniprot-cron/watch-release.py`, same three signals and stability rule, state in the ledger, builds nothing, prints the `arborist run refresh --uniprot R` command); the old timer on dev stays until a cutover.
5. **Install:** service account, `/etc/arborist/dev.toml`, and the systemd unit in `arborist/ops/` (root, once), plus the nginx root pointing at `published/<env>/latest`.
6. **Retiring** the Makefile, `arborist.sh`, `refresh-run.sh` and `promote-to-prod.sh`, after shadow runs agree. James's approval is needed before `main`.
