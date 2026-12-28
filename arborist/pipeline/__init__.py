"""The Arborist pipeline, declared for the arborist CLI.

Stage modules register themselves on PIPELINE when imported. One module per
costly stage, because a stage's code version is the hash of its own module
file: editing assign must never invalidate proteome selections.

  iedb (snapshot) ─> iedb_tables ─┬─> organism ─┬─> proteome [species] ───────────────┐
  taxdmp ─────────────────────────┘      │      └─> species_data [split] ─> assign [species] ─> combine
  allergens + curated files ─────> protein_inputs ────────────────────────────────────┘     │
                                                                                            ├─> metrics (+ gate)
  organism ─> organism_owl ──────────────────────────────┐                                  ├─> mappings
  disease (DOID, ONTIE, sheet) ──────────────────────────┤                                  └─> protein_tree ─> molecule
                                                         └──────── export <── mappings, molecule, disease

Targets: weekly (everything a publish needs, plus metrics), refresh (the same,
run with --uniprot), protein, proteomes, trees, inputs.
"""

import sys
from pathlib import Path

from arborist.stage import Pipeline

REPO = Path(__file__).resolve().parents[2]
if str(REPO / 'src' / 'protein') not in sys.path:
  sys.path.insert(0, str(REPO / 'src' / 'protein'))      # the protein_tree package, unchanged

PIPELINE = Pipeline(root=REPO)

from . import (inputs, iedb_tables, organism, protein_inputs, proteome, species_data,  # noqa: E402,F401
               assign, combine, tree, mappings, ontology, export)

PIPELINE.target('weekly', ['export', 'metrics'])
PIPELINE.target('refresh', ['export', 'metrics'])
PIPELINE.target('inputs', ['iedb_tables', 'taxdmp'])
PIPELINE.target('trees', ['organism_owl', 'protein_tree'])
PIPELINE.target('proteomes', ['proteome'])
PIPELINE.target('protein', ['combine', 'metrics'])

# What `arborist diff` compares by default (the golden set): the files consumers pull
# from /proteins/latest and /organisms/latest, and the combined tables behind them.
# Golden criterion (Dan, 2026-12-24): these four are compared as multisets of rows,
# because today's assign.py and immunomebrowser.py do not write them in a stable order
# (measured on fixtures); every other file is byte-exact.
PIPELINE.compare(
  'epitope-mappings.tsv', 'epitope-mappings_new.tsv', 'parent-proteins.tsv', 'source-parents.tsv',
  'all-peptide-assignments.tsv', 'all-source-data.tsv', 'all-species-data.tsv',
  'disease-tree.owl', 'molecule-tree.owl', 'molecule-tree-with-gene.owl', 'subspecies-tree.owl',
  unordered=('all-peptide-assignments.tsv', 'epitope-mappings.tsv', 'source-parents.tsv', 'parent-proteins.tsv'))
