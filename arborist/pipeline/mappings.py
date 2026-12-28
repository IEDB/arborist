"""Epitope mappings and parent tables: immunomebrowser.py run unchanged with -b.

The script reads build/arborist/all-*.tsv and writes its three outputs next to
them; here build/ is private to the job, with links to the combine artifact.
"""

import shutil

from . import PIPELINE
from .common import python

OUTPUTS = ('epitope-mappings.tsv', 'parent-proteins.tsv', 'source-parents.tsv')


@PIPELINE.stage(inputs=['combine'], code=['src/protein/protein_tree/immunomebrowser.py'],
                outputs=list(OUTPUTS), mem_gb=16)
def mappings(ctx):
  """Epitope positions on parent proteins, parent-proteins.tsv and source-parents.tsv."""
  build = ctx.scratch() / 'build'
  arborist = build / 'arborist'
  arborist.mkdir(parents=True)
  for name in ('all-peptide-assignments.tsv', 'all-source-data.tsv', 'all-species-data.tsv'):
    (arborist / name).symlink_to(ctx.input('combine', name))
  python('protein/protein_tree/immunomebrowser.py', '-b', build)
  for name in OUTPUTS:
    shutil.move(arborist / name, ctx.out(name))
