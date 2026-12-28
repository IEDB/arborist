import polars as pl
from pathlib import Path


class DataFetcher:
  def __init__(self, build_path: Path = Path(__file__).parent.parent / 'build') -> None:
    self.build_path = build_path
  
  # IEDB loads accessions without validation (`tsv2sqlite`, see the Makefile), so a
  # curator-typed ' A4TIF8' reaches us padded. BLAST/mmseqs2 strip the padding from
  # the query IDs they report, so both tables are trimmed here and every later join
  # keys on the same value.
  def get_all_peptides(self) -> pl.DataFrame:
    peptides = pl.read_csv(self.build_path / 'iedb' / 'peptide.tsv', separator='\t')
    return peptides.with_columns(pl.col('Source Accession').cast(pl.String).str.strip_chars())

  def get_all_sources(self) -> pl.DataFrame:
    sources = pl.read_csv(self.build_path / 'iedb' / 'peptide_source.tsv', separator='\t')
    raw = pl.col('Source Accession').cast(pl.String)
    sources = sources.with_columns(
      raw.str.strip_chars().alias('Source Accession'), (raw != raw.str.strip_chars()).alias('_padded')
    )
    # A padded record whose trimmed accession already exists unpadded is a duplicate of it;
    # keeping both would double that source's rows downstream (before the trim it was never matched).
    unpadded = sources.filter(~pl.col('_padded'))['Source Accession']
    return sources.filter(~(pl.col('_padded') & pl.col('Source Accession').is_in(unpadded.implode()))).drop('_padded')

  def get_peptides_for_species(self, all_peptides: pl.DataFrame, all_taxa: list) -> pl.DataFrame:
    return all_peptides.filter(pl.col('Organism ID').is_in(all_taxa))

  def get_sources_for_species(self, all_sources: pl.DataFrame, accessions: list) -> pl.DataFrame:
    return all_sources.filter(pl.col('Source Accession').is_in(accessions))