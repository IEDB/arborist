"""Accessions with stray whitespace in the IEDB tables (prod weekly 2026-12-27).

IEDB carried the source accession ' A4TIF8' (leading space). BLAST reports the
query as 'A4TIF8', so the Query -> length lookup in select_top_proteins missed
and polars raised "incomplete mapping specified for `replace_strict`". Offline:
real DataFetcher on tiny TSVs, frozen aligner output, no bins/MySQL/network.
"""

import polars as pl
import pytest

from protein_tree.data_fetch import DataFetcher

SOURCE_HEADER = 'Source ID\tSource Accession\tDatabase\tName\tAliases\tSynonyms\tSequence\tOrganism ID\tOrganism Name\tIRI\n'
PEPTIDE_HEADER = 'Epitope ID\tSequence\tStarting Position\tEnding Position\tSource Accession\tOrganism ID\tOrganism Name\n'

SEQ = 'MSIINFEKLGGKLVAALKAGGRRRR'

PROTEOME_TSV = (
  'Database\tGene\tProtein ID\tEntry Name\tIsoform Count\tProtein Name\t'
  'Protein Existence Level\tSequence\n'
  f'sp\tgeneA\tP0001\tGENEA_TEST\t1\tAlpha protein\t1\t{SEQ}\n'
)
# BLAST drops the padding: the Query column says 'SRC1', never ' SRC1'.
ALIGNMENTS_CSV = 'SRC1,sp|P0001|GENEA_TEST,100.0,25,0,0,1,25,1,25,1e-30,60.0\n'


def _fetcher(tmp_path, sources, peptides):
  iedb = tmp_path / 'build' / 'iedb'
  iedb.mkdir(parents=True)
  (iedb / 'peptide_source.tsv').write_text(SOURCE_HEADER + ''.join(
    f'{i}\t{acc}\tUniProt\tname\t\t\t{SEQ}\t9\tOrg\tiri\n' for i, acc in sources
  ))
  (iedb / 'peptide.tsv').write_text(PEPTIDE_HEADER + ''.join(
    f'{i}\tSEIWRDIDF\t1\t9\t{acc}\t9\tOrg\n' for i, acc in peptides
  ))
  return DataFetcher(tmp_path / 'build')


def test_data_fetcher_trims_accessions_on_both_tables(tmp_path):
  fetcher = _fetcher(tmp_path, [(1, ' SRC1'), (2, 'SRC2 ')], [(10, ' SRC1'), (11, 'SRC2  ')])
  assert fetcher.get_all_sources()['Source Accession'].to_list() == ['SRC1', 'SRC2']
  assert fetcher.get_all_peptides()['Source Accession'].to_list() == ['SRC1', 'SRC2']


def test_padded_source_does_not_duplicate_its_unpadded_twin(tmp_path):
  # prod: C9JME2.2 exists as source 630167 and again, padded, as 738748; peptides use the clean one.
  fetcher = _fetcher(tmp_path, [(1, 'SRC1'), (2, ' SRC1')], [(10, 'SRC1')])
  assert fetcher.get_all_sources()['Source ID'].to_list() == [1]


def test_untouched_data_is_returned_as_is(tmp_path):
  fetcher = _fetcher(tmp_path, [(1, 'SRC1'), (2, 'SRC1')], [(10, 'SRC1'), (10, 'SRC1')])
  # IEDB's own duplicates are not ours to drop.
  assert fetcher.get_all_sources().height == 2
  assert fetcher.get_all_peptides().height == 2


def _processor(silo, sources, alignments=ALIGNMENTS_CSV):
  species_path = silo.species_path(108)
  (species_path / 'proteome.tsv').write_text(PROTEOME_TSV)
  (species_path / 'alignments.csv').write_text(alignments)
  return silo.assign.SourceProcessor(
    taxon_id=108, group='bacterium', sources=sources, num_threads=1, species_path=species_path,
  )


def test_padded_source_accession_gets_a_top_protein(silo, tmp_path):
  """Fails before the fix with polars' 'incomplete mapping specified for replace_strict'."""
  fetcher = _fetcher(tmp_path, [(1, ' SRC1')], [(10, ' SRC1')])
  sources = fetcher.get_all_sources().with_columns(pl.col('Sequence').str.len_chars().alias('Length'))
  top = _processor(silo, sources).select_top_proteins()
  assert top['Query'].to_list() == ['SRC1']
  assert top.item(0, 'Subject') == 'P0001'


def test_unmatched_aligner_query_is_reported_by_name(silo):
  sources = pl.DataFrame({'Source Accession': ['OTHER'], 'Sequence': [SEQ], 'Length': [25]})
  with pytest.raises(ValueError, match=r"taxon 108.*\['SRC1'\]"):
    _processor(silo, sources).select_top_proteins()
