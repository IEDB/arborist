import argparse
import re
import requests
import gzip
import json
import shutil
import sys
import time
import polars as pl

from pathlib import Path
from requests.exceptions import ChunkedEncodingError, HTTPError, ReadTimeout, ConnectionError

from pepmatch import Preprocessor, Matcher
from protein_tree.data_fetch import DataFetcher
from protein_tree import skipped_proteomes


ALLERGEN_SPECIES_IDS = [15957, 13101, 13451, 3369, 3505, 3513, 3617, 3818, 3847, 39584, 4045, 4212, 4214, 4522, 4565, 6689, 6954, 6956, 6973, 6978, 746128]
REPLACEMENT_TAXON_IDS = {
  3240504: 146500, 3240514: 12232, 3240520: 29271, 3240552: 322053, 3240600: 12211, 3240642: 12216,
  3240644: 270478, 3241303: 390157, 10002316: 694009, 10002383: 1415852, 10002948: 2015376
}
MAX_HTTP_ATTEMPTS = 8
# A 200 response with no FASTA records is retried once, not MAX_HTTP_ATTEMPTS
# times. Most are permanently hollow candidates: 655 of 2838 fetches in the
# 2026_04 run burned all 8 attempts (~254 s each, 46 h of a 75.7 h stage), and
# no real recovery needed more than 4. After this the record-less file is kept
# and the caller falls back to orphans.
MAX_EMPTY_BODY_ATTEMPTS = 2
# Connect/read timeouts per HTTP request. The read timeout bounds the wait
# between stream chunks, not total transfer time, so large FASTA streams are
# unaffected; without it a server half-closed connection blocks forever
# (observed 2026-10-08: 54min+ stall on a CLOSE-WAIT socket to UniProt).
HTTP_TIMEOUT = (10, 30)

def is_retryable_error(e: Exception) -> bool:
  """Transient UniProt failures worth a backoff retry: HTTP 5xx/429, dropped
  connections, and HTTP 200 payloads that failed to parse (UniProt endpoints
  can return an error page with status 200, which raise_for_status misses)."""
  if isinstance(e, HTTPError):
    code = e.response.status_code if e.response is not None else 0
    return code == 429 or code >= 500
  return isinstance(e, (ValueError, OSError, EOFError, ChunkedEncodingError, ReadTimeout, ConnectionError))

# Network failures a UniProt fetch can raise; is_retryable_error() decides which
# of them are worth a backoff retry.
UNIPROT_FETCH_ERRORS = (HTTPError, ChunkedEncodingError, ReadTimeout, ConnectionError)
# When a taxon has more than 20 candidates the best-BUSCO one is taken without a
# tiebreak. If its fetch fails, fall back to the next best, but only this many
# deep so a UniProt outage cannot stall the build on every candidate.
MAX_BUSCO_FETCH_CANDIDATES = 3

class ProteomeFetchError(Exception):
  """A UniProt proteome fetch failed for good (retries exhausted, or a
  non-retryable HTTP error), or no usable candidate remained. Callers skip the
  proteome (or the taxon) instead of letting the build crash on a FASTA that
  was never written. str(e) is the reason; `attempts` is 0 when no single fetch
  is to blame."""
  def __init__(self, proteome_id: str, attempts: int, cause):
    self.proteome_id = proteome_id
    self.attempts = attempts
    self.cause = cause
    reason = f'{type(cause).__name__}: {cause}' if isinstance(cause, Exception) else str(cause)
    super().__init__(reason)

SELECT_FETCH_ERRORS = (ProteomeFetchError,) + UNIPROT_FETCH_ERRORS

class ProteomeSelector:
  def __init__(self, taxon_id: int, species_name: str, group: str, peptides: pl.DataFrame, build_path: Path):
    if taxon_id in REPLACEMENT_TAXON_IDS.keys():
      self.taxon_id = REPLACEMENT_TAXON_IDS[taxon_id]
    else:
      self.taxon_id = taxon_id

    self.species_name = species_name
    self.group = group
    self.peptides = peptides
    self.species_path = build_path / 'species' / str(taxon_id)
    self.species_path.mkdir(parents=True, exist_ok=True)
    self.session = requests.Session()
    # Never reuse a pooled keep-alive connection: urllib3 happily re-serves a
    # pooled connection that the server has half-closed, which wedges the run
    # (2026-10-08/09 CLOSE-WAIT stalls). Connection: close gives every request
    # a fresh TCP connection; per-request HTTP_TIMEOUT still bounds it.
    self.session.headers['Connection'] = 'close'

    # The candidate list is a UniProt fetch too: if it fails for good, select()
    # skips the taxon rather than the constructor crashing the build.
    self._list_error = None
    try:
      self.proteome_list = self._get_candidate_proteomes()
      self.num_proteomes = len(self.proteome_list) + 1
    except UNIPROT_FETCH_ERRORS + (ValueError, EOFError, OSError) as e:
      self.proteome_list = None
      self.num_proteomes = 0
      self._list_error = ProteomeFetchError('', MAX_HTTP_ATTEMPTS if is_retryable_error(e) else 1, e)

  def select(self):
    # A UniProt fetch that cannot be completed must never crash the whole build
    # (2026-11-01: eight HTTP 500s on one candidate proteome ended in a PEPMatch
    # panic on a FASTA that was never written). Skip the taxon instead: it gets
    # the same empty proteome.fasta as any other empty taxon, and the
    # fetch-skipped.tsv record makes the next build retry it.
    skipped_proteomes.clear_skips(self.species_path)
    try:
      if getattr(self, '_list_error', None) is not None:
        raise self._list_error
      self._select()
    except SELECT_FETCH_ERRORS as e:
      self._record_skip(getattr(e, 'proteome_id', ''), e, skipped_proteomes.OUTCOME_TAXON_SKIPPED)
      self._skip_taxon()

  def _select(self):
    if self.proteome_list.is_empty() or self.taxon_id in ALLERGEN_SPECIES_IDS:
      self._use_orphans()
    else:
      proteome_types = [
        'Reference and representative proteome',
        'Representative proteome',
        'Reference proteome',
        'Other proteome',
        'Non Reference proteome',
        'Redundant proteome',
      ]

      selected_proteomes = self.proteome_list
      selected_proteome_type = ''

      for proteome_type in proteome_types:
        proteomes = self.proteome_list.filter(
          pl.col('Proteome Type') == proteome_type
        )
        if not proteomes.is_empty():
          selected_proteomes = proteomes
          selected_proteome_type = proteome_type
          break

      if selected_proteomes.height > 1:
        proteome_id, proteome_taxon, proteome_label = self._proteome_tiebreak(selected_proteomes)
        self._remove_unselected_proteomes(proteome_id)
      else:
        proteome_id = selected_proteomes.item(0, 'Proteome ID')
        proteome_taxon = selected_proteomes.item(0, 'Proteome Taxon ID')
        proteome_label = selected_proteomes.item(0, 'Proteome Label')
        self._fetch_proteome_file(proteome_id)
        self._invalidate_pepidx()  # parity with the multi-candidate path

      self._rename_proteome_file(proteome_id)
      # UniProt demoted non-reference proteomes to UniParc, so a selected
      # proteome can return an empty UniProtKB fetch. Fall back to taxon-level
      # orphans (all UniProtKB proteins for the species) when that happens.
      proteome_fasta = self.species_path / 'proteome.fasta'
      if not self._has_fasta_records(proteome_fasta):
        self._use_orphans()
        return
      self._fetch_fragment_data(proteome_id)
      self._fetch_synonym_data(proteome_id)
      self._preprocess_proteome()
      self._write_metadata(proteome_id, proteome_taxon, selected_proteome_type, proteome_label)

  def _use_orphans(self):
    # Orphan/fallback finisher: refetch, rebuild the index only if we got records.
    self._fetch_orphans()
    if self._has_fasta_records(self.species_path / 'proteome.fasta'):
      self._preprocess_proteome()
    self._write_metadata('', self.taxon_id, 'Orphans', self.species_name)

  def _fetch_orphans(self):
    # Rewrite proteome.fasta from scratch so orphans never append onto a prior
    # selection; open('w') truncates even when the taxon has zero orphans.
    proteome_fasta = self.species_path / 'proteome.fasta'
    self._invalidate_pepidx()
    url = f'https://rest.uniprot.org/uniprotkb/search?format=fasta&query=taxonomy_id:{self.taxon_id}&size=500'
    with open(proteome_fasta, 'w') as f:
      for batch in self._get_batches(url):
        f.write(batch.text)

  def _get_batches(self, batch_url: str):
    attempt = 1
    while batch_url:
      try:
        r = self.session.get(batch_url, timeout=HTTP_TIMEOUT)
        r.raise_for_status()
        yield r
        batch_url = self._get_next_link(r.headers)
        attempt = 1  # each page gets a fresh retry budget
      except (HTTPError, ChunkedEncodingError, ReadTimeout, ConnectionError) as e:
        if attempt < MAX_HTTP_ATTEMPTS and is_retryable_error(e):
          wait = min(2 ** attempt, 60)
          print(f'[retry] _get_batches attempt {attempt}/{MAX_HTTP_ATTEMPTS} after {type(e).__name__}: {e}; sleeping {wait}s', file=sys.stderr, flush=True)
          time.sleep(wait)
          attempt += 1
        else:
          raise

  def _get_next_link(self, headers: dict):
    re_next_link = re.compile(r'<(.+)>; rel="next"') # regex to extract URL
    if 'Link' in headers:
      match = re_next_link.match(headers['Link'])
      if match:
        return match.group(1)

  def _proteome_tiebreak(self, selected_proteomes: pl.DataFrame):
    proteome_counts = {}
    # Linear epitopes go to pepmatch (k=5). Discontinuous (digits, e.g. R87 or
    # "H15, G16, …") score by residue-at-position on the candidate FASTA.
    seqs = [s for s in self.peptides['Sequence'].to_list() if s]
    linear_seqs = [s for s in seqs if not re.search(r'\d', s) and len(s) >= 5]
    disc_epitopes = [
      self._parse_discontinuous(s) for s in seqs if re.search(r'\d', s)
    ]
    disc_epitopes = [e for e in disc_epitopes if e]
    if selected_proteomes.height > 20 and not selected_proteomes.select(pl.col('BUSCO Score').is_null().all()).item(0,0):
      best_first = selected_proteomes.sort('BUSCO Score').tail(MAX_BUSCO_FETCH_CANDIDATES).reverse()
      for proteome in best_first.rows(named=True):
        proteome_id = proteome['Proteome ID']
        try:
          self._fetch_proteome_file(proteome_id)
        except ProteomeFetchError as e:
          self._record_skip(proteome_id, e, skipped_proteomes.OUTCOME_CANDIDATE_DROPPED)
          continue
        return proteome_id, proteome['Proteome Taxon ID'], proteome['Proteome Label']
      raise ProteomeFetchError('', 0, f'the {best_first.height} best-BUSCO candidate proteomes all failed to fetch')
    else:
      if selected_proteomes.height > 200:
        selected_proteomes = selected_proteomes.sort('Protein Count', descending=True).head(200) # get top 200 proteomes
      for proteome in selected_proteomes.rows(named=True):
        proteome_id = proteome['Proteome ID']
        proteome_taxon = proteome['Proteome Taxon ID']
        proteome_label = proteome['Proteome Label']

        if not (self.species_path / f'{proteome_id}.fasta').exists():
          try:
            self._fetch_proteome_file(proteome_id)
          except ProteomeFetchError as e:
            # Drop this candidate and score the rest; never score a FASTA that
            # was not written.
            self._record_skip(proteome_id, e, skipped_proteomes.OUTCOME_CANDIDATE_DROPPED)
            continue

        match_count = self._get_match_count(linear_seqs, disc_epitopes, proteome_id)
        proteome_counts[(proteome_id, proteome_taxon, proteome_label)] = match_count

      if not proteome_counts:
        raise ProteomeFetchError('', 0, f'all {selected_proteomes.height} candidate proteomes failed to fetch')

    return max(proteome_counts.items(), key=lambda item: item[1])[0]

  def _parse_discontinuous(self, seq: str):
    """Parse 'R87' / 'H15, G16, Y20' into [(aa, pos), ...]."""
    return [(m.group(1).upper(), int(m.group(2))) for m in re.finditer(r'([A-Za-z])(\d+)', seq)]

  def _discontinuous_match_count(self, disc_epitopes: list, proteome_file: Path) -> int:
    """Count discontinuous epitopes whose every residue matches some protein at pos."""
    if not disc_epitopes or not proteome_file.exists():
      return 0
    proteins = []
    seq_chunks = []
    with open(proteome_file) as f:
      for line in f:
        if line.startswith('>'):
          if seq_chunks:
            proteins.append(''.join(seq_chunks).upper())
            seq_chunks = []
        else:
          seq_chunks.append(line.strip())
      if seq_chunks:
        proteins.append(''.join(seq_chunks).upper())
    if not proteins:
      return 0
    hits = 0
    for tokens in disc_epitopes:
      for prot in proteins:
        if all(0 < pos <= len(prot) and prot[pos - 1] == aa for aa, pos in tokens):
          hits += 1
          break
    return hits

  def _get_match_count(self, linear_seqs: list, disc_epitopes: list, proteome_id: str):
    proteome_file = self.species_path / f'{proteome_id}.fasta'
    linear_hits = 0
    # Guard: PEPMatch's Rust preprocess panics (not an exception) on a missing
    # FASTA, so only hand it a file that exists and has records.
    if linear_seqs and self._has_fasta_records(proteome_file):
      matches = Matcher(
        query = linear_seqs,
        proteome_file = proteome_file,
        max_mismatches = 0,
        k = 5,
        preprocessed_files_path = self.species_path,
      ).match()
      linear_hits = matches.filter(
        pl.col('Matched Sequence').is_not_null()
      ).unique('Query Sequence').height
    return linear_hits + self._discontinuous_match_count(disc_epitopes, proteome_file)


  def _fetch_proteome_file(self, proteome_id: str):
    """Stream one proteome's UniProtKB FASTA to <id>.fasta.

    Writes <id>.fasta.part and renames it only on success, so a failed or
    interrupted fetch never leaves a missing or partial <id>.fasta behind (the
    tiebreak treats an existing <id>.fasta as fetched). Raises
    ProteomeFetchError when the retry budget is spent or on a non-retryable
    HTTP error; a failure is never cached, the next build fetches again."""
    url = f'https://rest.uniprot.org/uniprotkb/stream?format=fasta&includeIsoform=true&query=(proteome:{proteome_id})'
    proteome_file = self.species_path / f'{proteome_id}.fasta'
    part_file = self.species_path / f'{proteome_id}.fasta.part'
    empty_bodies = 0
    for attempt in range(1, MAX_HTTP_ATTEMPTS + 1):
      print(f'[fetch] streaming proteome {proteome_id} (candidate {attempt} phase)', file=sys.stderr, flush=True)
      try:
        with self.session.get(url, stream=True, timeout=HTTP_TIMEOUT) as r:
          r.raise_for_status()
          with open(part_file, 'w') as f:
            for chunk in r.iter_content(chunk_size=65536):
              if chunk:  # filter out keep-alive new chunks
                f.write(chunk.decode())
      except UNIPROT_FETCH_ERRORS as e:
        if part_file.exists():
          part_file.unlink()
        if attempt >= MAX_HTTP_ATTEMPTS or not is_retryable_error(e):
          raise ProteomeFetchError(proteome_id, attempt, e) from e
        wait = min(2 ** attempt, 60)
        print(f'[retry] _fetch_proteome_file attempt {attempt}/{MAX_HTTP_ATTEMPTS} after {type(e).__name__}: {e}; sleeping {wait}s', file=sys.stderr, flush=True)
        time.sleep(wait)
        continue
      # UniProt's /stream can return a transient error as an HTTP 200 body
      # ('Error encountered when streaming data. Please try again later.'), which
      # raise_for_status cannot catch. Validate we actually got FASTA and retry
      # with backoff; if it never recovers the (record-less) file is kept, and
      # the caller falls back to orphans.
      if not self._has_fasta_records(part_file):
        empty_bodies += 1
        if empty_bodies < MAX_EMPTY_BODY_ATTEMPTS and attempt < MAX_HTTP_ATTEMPTS:
          time.sleep(2 ** attempt)
          continue
      part_file.replace(proteome_file)
      return

  def _has_fasta_records(self, proteome_file) -> bool:
    if not proteome_file.exists() or proteome_file.stat().st_size == 0:
      return False
    with open(proteome_file) as f:
      return any(line.startswith('>') for line in f)

  def _remove_unselected_proteomes(self, proteome_id: str):
    for file in self.species_path.glob('*.fasta'):
      if file.name != f'{proteome_id}.fasta':
        file.unlink()
    for file in self.species_path.glob('*.fasta.part'):
      file.unlink()
    self._invalidate_pepidx()

  def _invalidate_pepidx(self):
    # assign.py reuses proteome_5mers.pepidx if present, so purge stale indexes.
    for file in self.species_path.glob('*.pepidx'):
      file.unlink()

  def _record_skip(self, proteome_id: str, error, outcome: str):
    """Log a visible [skip] line and persist it for the retry and the summary."""
    attempts = getattr(error, 'attempts', None)
    if attempts is None:  # raw network error from a batch fetch, not a ProteomeFetchError
      attempts = MAX_HTTP_ATTEMPTS if is_retryable_error(error) else 1
    reason = str(error) if isinstance(error, ProteomeFetchError) else f'{type(error).__name__}: {error}'
    detail = f'fetch failed after {attempts} attempts: {reason}' if attempts else reason
    target = f'proteome {proteome_id}' if proteome_id else 'all proteomes'
    print(f'[skip] {target} for taxon {self.taxon_id} ({self.species_name}): {detail}', file=sys.stderr, flush=True)
    skipped_proteomes.record_skip(
      self.species_path, self.taxon_id, self.species_name, proteome_id, outcome, detail,
    )

  def _skip_taxon(self):
    """No usable proteome: leave the species in the state check_for_skips already
    skips ('Proteome is empty'): an empty proteome.fasta, no index, no candidate
    or partial FASTA and no done-marker (species-data.tsv). fetch-skipped.tsv is
    kept; it is what makes the next build try this taxon again."""
    for pattern in ('*.fasta', '*.fasta.part', '*.pepidx'):
      for file in self.species_path.glob(pattern):
        file.unlink()
    for name in ('species-data.tsv', 'fragment-data.json', 'synonym-data.json'):
      stale = self.species_path / name
      if stale.exists():
        stale.unlink()
    (self.species_path / 'proteome.fasta').write_text('')

  def _preprocess_proteome(self):
    proteome = self.species_path / 'proteome.fasta'
    if not self._has_fasta_records(proteome):
      # Nothing to index; PEPMatch panics on a missing or empty FASTA.
      self._invalidate_pepidx()
      return
    Preprocessor(
      proteome = proteome,
      preprocessed_files_path = self.species_path,
    ).preprocess(k = 5)

  def _rename_proteome_file(self, proteome_id: str):
    src = self.species_path / f'{proteome_id}.fasta'
    dst = self.species_path / 'proteome.fasta'
    if src.exists():
      src.rename(dst)
    else:
      # No FASTA to promote. Leave an empty proteome.fasta so select()'s
      # _has_fasta_records check falls back to orphans instead of raising
      # FileNotFoundError here.
      dst.touch()

  def _fetch_fragment_data(self, proteome_id: str):
    url = f'https://rest.uniprot.org/uniprotkb/search?format=json&query=proteome:{proteome_id}&fields=ft_chain,ft_peptide,ft_propep,ft_signal,ft_transit&size=500'
    data = {'results': []}
    for batch in self._get_batches(url):
      data['results'].extend(json.loads(batch.text)['results'])

    fragment_map = {}
    for entry in data['results']: # protein entry loop
      uniprot_id = entry['primaryAccession']
      fragments = []
      features = entry.get('features', [])
      for feature in features: # fragment loop
        fragment_data = {
          'type': feature['type'],
          'start': feature['location']['start']['value'],
          'end': feature['location']['end']['value'],
          'description': feature.get('description', 'N/A'),
          'feature_id': feature.get('featureId', 'N/A')
        }
        fragments.append(fragment_data)

      if len(fragments) > 1:
        fragments = self._filter_fragment_data(fragments)

      fragment_map[uniprot_id] = fragments

    cleaned_fragment_map = {uniprot_id: frags for uniprot_id, frags in fragment_map.items() if frags}
    with open(self.species_path / 'fragment-data.json', 'w') as f:
      json.dump(cleaned_fragment_map, f, indent=2)

    return cleaned_fragment_map

  def _filter_fragment_data(self, fragments: list):
    if all(f['type'] == 'Chain' for f in fragments[:2]) and \
      fragments[0]['start'] == 1 and fragments[1]['start'] == 2 and \
      fragments[0]['end'] == fragments[1]['end']: # remove overlapping chains that differ by 1st residue
        fragments = [fragments[0]] + fragments[2:] if len(fragments) > 2 else [fragments[0]]
    return fragments 

  def _fetch_synonym_data(self, proteome_id: str):
    url = f'https://rest.uniprot.org/uniprotkb/search?format=json&query=proteome:{proteome_id}&fields=protein_name&size=500'
    data = {'results': []}
    for batch in self._get_batches(url):
      data['results'].extend(json.loads(batch.text)['results'])

    synonym_map = {}
    for entry in data['results']:
      uniprot_id = entry['primaryAccession']
      alternative_names = [
        name['fullName']['value'] 
        for name in entry.get('proteinDescription', {}).get('alternativeNames', [])
        if 'fullName' in name and 'value' in name['fullName']
      ]
      if alternative_names:
        synonym_map[uniprot_id] = alternative_names

    with open(self.species_path / 'synonym-data.json', 'w') as f:
      json.dump(synonym_map, f, indent=2)

    return synonym_map

  def _write_metadata(self, proteome_id: str, proteome_taxon: int, proteome_type: str, proteome_label: str):
    pl.DataFrame({
      'Species Taxon ID': self.taxon_id, 'Species Name': self.species_name, 'Proteome ID': proteome_id,
      'Proteome Taxon ID': proteome_taxon, 'Proteome Type': proteome_type, 'Proteome Label': proteome_label
    }).write_csv(self.species_path / 'species-data.tsv', separator='\t')

  def _get_candidate_proteomes(self):
    url = f'https://rest.uniprot.org/proteomes/stream?format=json&compressed=true&query=taxonomy_id:{self.taxon_id}'
    attempt = 1
    while True:
      try:
        r = self.session.get(url, timeout=HTTP_TIMEOUT)
        r.raise_for_status()
        data = gzip.decompress(r.content).decode('utf-8')
        proteome_list = self._parse_proteome_json(data)
        break
      except (HTTPError, ValueError, OSError, EOFError, ChunkedEncodingError, ReadTimeout, ConnectionError) as e:
        if attempt < MAX_HTTP_ATTEMPTS and is_retryable_error(e):
          wait = min(2 ** attempt, 60)
          print(f'[retry] _get_candidate_proteomes attempt {attempt}/{MAX_HTTP_ATTEMPTS} after {type(e).__name__}: {e}; sleeping {wait}s', file=sys.stderr, flush=True)
          time.sleep(wait)
          attempt += 1
        else:
          raise

    proteome_list = proteome_list.filter(pl.col('Proteome Type') != 'Excluded')
    proteome_list.write_csv(self.species_path / 'proteome-list.tsv', separator='\t')

    return proteome_list

  def _parse_proteome_json(self, json_text: str):
    data = json.loads(json_text)

    rows = []
    for proteome in data['results']:
      row = {
        'Species Taxon ID': self.taxon_id,
        'Proteome ID': proteome.get('id'),
        'Proteome Type': proteome.get('proteomeType'),
        'Proteome Taxon ID': proteome.get('taxonomy', {}).get('taxonId'),
        'Proteome Label': proteome.get('taxonomy', {}).get('scientificName'),
        'Gene Count': proteome.get('geneCount'),
        'Protein Count': proteome.get('proteinCount'),
        'BUSCO Score': proteome.get('proteomeCompletenessReport', {}).get('buscoReport', {}).get('score'),
        'Annotation Score': proteome.get('annotationScore')
      }
      rows.append(row)

    proteome_list = pl.DataFrame(rows)
    if proteome_list.is_empty():
      proteome_list = pl.DataFrame([{
        'Species Taxon ID': None, 'Proteome ID': None, 'Proteome Type': None, 'Proteome Taxon ID': None, 
        'Gene Count': None, 'Protein Count': None, 'BUSCO Score': None, 'Annotation Score': None
      }]).head(0)

    return proteome_list

SELECTED_SPECIES_FILES = ('proteome_5mers.pepidx', 'fragment-data.json', 'synonym-data.json')

def proteome_complete(taxon_id: int, build_path: Path) -> bool:
  """Conservative per-species resume check. species-data.tsv is written last in
  every select() path, so it is the done-marker; anything short of the full
  output set for the species' kind is partial and must be redone. EMPTY/Orphans
  species legitimately lack a pepidx when their FASTA has no records."""
  species_dir = build_path / 'species' / str(taxon_id)
  fasta = species_dir / 'proteome.fasta'
  metadata = species_dir / 'species-data.tsv'
  if not (fasta.is_file() and metadata.is_file() and metadata.stat().st_size > 0):
    return False
  if skipped_proteomes.has_skips(species_dir):  # a skipped fetch is retried, never cached
    return False
  try:
    meta = pl.read_csv(metadata, separator='\t')
    proteome_type = meta['Proteome Type'][0]
  except Exception:
    return False
  if proteome_type == 'Orphans':
    return fasta.stat().st_size == 0 or (species_dir / 'proteome_5mers.pepidx').is_file()
  if not all((species_dir / name).is_file() for name in SELECTED_SPECIES_FILES):
    return False
  try:  # a crash can truncate a JSON mid-write; unparsable means partial
    json.loads((species_dir / 'fragment-data.json').read_text())
    json.loads((species_dir / 'synonym-data.json').read_text())
  except (ValueError, OSError):
    return False
  return True

def get_proteome(taxon_id: int, build_path: Path):
  if proteome_complete(taxon_id, build_path):
    print(f'Skipping taxon {taxon_id}: species outputs complete, resume', flush=True)
    return
  species_dir = build_path / 'species' / str(taxon_id)
  if species_dir.exists():  # partial dir from a crashed run: redo from scratch
    shutil.rmtree(species_dir)
  species_row = active_species.row(by_predicate=pl.col('Species ID') == taxon_id)
  species_name = species_row[2]
  group = species_row[4]
  active_taxa = [int(taxon_id) for taxon_id in species_row[3].split(', ')]
  peptides = data_fetcher.get_peptides_for_species(all_peptides, active_taxa)
  config = {
    'taxon_id': taxon_id,
    'species_name': species_name,
    'group': group,
    'peptides': peptides,
    'build_path': build_path
  }
  print(f'Selecting the best proteome for {species_name} (ID: {taxon_id})')
  proteome_selector = ProteomeSelector(**config)
  proteome_selector.select()


if __name__ == "__main__":
  parser = argparse.ArgumentParser()
  parser.add_argument(
    '-t', '--taxon_id', type=int, help='Taxon ID of the species to process.',
  )
  parser.add_argument(
    '-b', '--build_path', type=str, help='Path for all Arborist build files.',
    default=Path(__file__).parents[3] / 'build'
  )
  parser.add_argument(
    '--shards', type=int, default=1,
    help='Total number of parallel workers partitioning the species list. '
         'Each worker processes the species whose list index is congruent to '
         'its shard index modulo --shards, so slices are disjoint and stable.'
  )
  parser.add_argument(
    '--shard-index', type=int, default=0,
    help='0-based index of this worker; must satisfy 0 <= index < --shards.'
  )
  args = parser.parse_args()
  if args.shards < 1:
    parser.error('--shards must be >= 1')
  if not 0 <= args.shard_index < args.shards:
    parser.error('--shard-index must satisfy 0 <= index < --shards')
  shards = args.shards
  shard_index = args.shard_index

  taxon_id = args.taxon_id
  build_path = Path(args.build_path)
  all_species = not bool(taxon_id)

  active_species = pl.read_csv(build_path / 'arborist' / 'active-species.tsv', separator='\t')
  data_fetcher = DataFetcher(build_path)
  all_peptides = data_fetcher.get_all_peptides()

  if all_species:
    rows = active_species.rows(named=True)
    total = len(rows)
    # Stable disjoint partition: shard k owns list indices i % shards == k,
    # independent of progress - restarting a worker re processes exactly its
    # own slice, and resume skips species another worker already completed.
    mine = [
      (index, row) for index, row in enumerate(rows, start=1)
      if index % shards == shard_index
    ]
    print(f'[shard] worker {shard_index}/{shards}: {len(mine)} of {total} species', flush=True)
    for index, row in mine:
      started = time.time()
      try:
        get_proteome(row['Species ID'], build_path)
      except Exception as e:
        # One bad species must not kill the shard run: log and continue; the
        # species has no species-data.tsv done-marker, so the report flags it
        # MISSING and a rerun redoes it via resume.
        print(f'[error] species {index}/{total} taxon {row["Species ID"]}: {type(e).__name__}: {e}', flush=True)
      print(f'[timing] shard {shard_index}/{shards} species {index}/{total} taxon {row["Species ID"]}: {time.time() - started:.1f}s', flush=True)
  else:
    started = time.time()
    get_proteome(taxon_id, build_path)
    print(f'[timing] taxon {taxon_id}: {time.time() - started:.1f}s', flush=True)
