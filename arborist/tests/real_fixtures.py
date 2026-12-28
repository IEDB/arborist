"""Offline inputs for the real Arborist stages, built from the repo's test fixtures.

- an IEDB "dump" (the six tables update-cache fetches) reconstructed from
  tests/build/iedb/peptide.tsv and peptide_source.tsv
- a synthetic NCBI taxdump holding the lineages of the fixture species
- a three-row allergen CSV
- proteome selections imported from tests/build/species
"""

import csv
import gzip
import io
import zipfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
FIXTURES = REPO / 'tests' / 'build'

# tax_id, parent, rank, scientific name
LINEAGE = [
  ('1', '1', 'no rank', 'root'),
  ('131567', '1', 'cellular root', 'cellular organisms'),
  ('2', '131567', 'domain', 'Bacteria'),
  ('1783272', '2', 'kingdom', 'Bacillati'),
  ('976', '1783272', 'phylum', 'Bacteroidota'),
  ('768503', '976', 'class', 'Cytophagia'),
  ('768507', '768503', 'order', 'Cytophagales'),
  ('1853232', '768507', 'family', 'Spirosomataceae'),
  ('107', '1853232', 'genus', 'Spirosoma'),
  ('108', '107', 'species', 'Spirosoma linguale'),
  ('2759', '131567', 'domain', 'Eukaryota'),
  ('33208', '2759', 'kingdom', 'Metazoa'),
  ('7711', '33208', 'phylum', 'Chordata'),
  ('7742', '7711', 'clade', 'Vertebrata'),
  ('40674', '7742', 'class', 'Mammalia'),
  ('9443', '40674', 'order', 'Primates'),
  ('9604', '9443', 'family', 'Hominidae'),
  ('9592', '9604', 'genus', 'Gorilla'),
  ('9593', '9592', 'species', 'Gorilla gorilla'),
  ('9595', '9593', 'subspecies', 'Gorilla gorilla gorilla'),
  ('9605', '9604', 'genus', 'Homo'),
  ('9606', '9605', 'species', 'Homo sapiens'),
  ('10239', '1', 'acellular root', 'Viruses'),
  ('2559587', '10239', 'realm', 'Riboviria'),
  ('11050', '2559587', 'family', 'Flaviviridae'),
  ('11102', '11050', 'genus', 'Hepacivirus'),
  ('3052236', '11102', 'species', 'Hepacivirus platyrrhini'),
  ('2847087', '3052236', 'no rank', 'GB virus-B'),
]
COMMON = {'9606': 'human', '9595': 'lowland gorilla', '2847087': 'GB virus B'}


def _dmp(rows):
  return ''.join('\t|\t'.join(row) + '\t|\n' for row in rows)


def make_taxdmp(path):
  nodes = [(t, p, rank, '', '0', '1', '1', '1', '0', '1', '0', '0', '') for t, p, rank, _ in LINEAGE]
  names = [(t, name, '', 'scientific name') for t, _, _, name in LINEAGE]
  names += [(t, common, '', 'genbank common name') for t, common in COMMON.items()]
  with zipfile.ZipFile(path, 'w') as z:
    z.writestr('nodes.dmp', _dmp(nodes))
    z.writestr('names.dmp', _dmp(names))
    z.writestr('merged.dmp', '')
    z.writestr('citations.dmp', '')
    z.writestr('delnodes.dmp', '')


def _columns(table):
  with open(REPO / 'src' / 'iedb' / 'column.tsv', newline='') as handle:
    return [r['column'] for r in csv.DictReader(handle, delimiter='\t') if r['table'] == table]


def _write_gz(path, header, rows):
  with gzip.open(path, 'wt', newline='') as handle:
    writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
    writer.writerow(header)
    writer.writerows(rows)


def make_iedb_dump(out):
  out.mkdir(parents=True)
  with open(FIXTURES / 'iedb' / 'peptide.tsv', newline='') as handle:
    peptides = list(csv.DictReader(handle, delimiter='\t'))
  with open(FIXTURES / 'iedb' / 'peptide_source.tsv', newline='') as handle:
    sources = list(csv.DictReader(handle, delimiter='\t'))

  obj_cols, epi_cols, src_cols = _columns('object'), _columns('epitope'), _columns('source')
  objects, epitopes, structures = [], [], []
  for i, p in enumerate(peptides, start=1):
    structure_id = str(int(float(p['Epitope ID']))) if p['Epitope ID'] else ''
    obj = dict.fromkeys(obj_cols, '')
    obj.update(object_id=str(i), reference_id='1', object_type='Epitope',
               object_sub_type='Peptide from protein', mol1_seq=p['Sequence'],
               starting_position=str(int(float(p['Starting Position']))) if p['Starting Position'] else '',
               ending_position=str(int(float(p['Ending Position']))) if p['Ending Position'] else '',
               mol2_accession=p['Source Accession'], organism2_id=p['Organism ID'],
               organism2_name=p['Organism Name'])
    objects.append([obj[c] for c in obj_cols])
    epi = dict.fromkeys(epi_cols, '')
    epi.update(epitope_id=str(i), reference_id='1', e_name=p['Sequence'], e_location='x', e_object_id=str(i))
    epitopes.append([epi[c] for c in epi_cols])
    if structure_id:
      row = [''] * 25
      row[0], row[1], row[14], row[24] = structure_id, p['Sequence'], p['Sequence'], p['Source Accession']
      structures.append(row)
  srcs = []
  for s in sources:
    row = dict.fromkeys(src_cols, '')
    row.update(source_id=s['Source ID'], accession=s['Source Accession'], database=s['Database'],
               name=s['Name'], aliases=s['Aliases'], synonyms=s['Synonyms'], sequence=s['Sequence'],
               organism_id=s['Organism ID'], organism_name=s['Organism Name'], iri=s['IRI'])
    srcs.append([row[c] for c in src_cols])

  _write_gz(out / 'object.tsv.gz', obj_cols, objects)
  _write_gz(out / 'epitope.tsv.gz', epi_cols, epitopes)
  _write_gz(out / 'source.tsv.gz', src_cols, srcs)
  _write_gz(out / 'structure.tsv.gz', ['structure_id', 'description'] + [f'c{i}' for i in range(3, 26)], structures)
  _write_gz(out / 'iedb_taxa.tsv.gz', ['iedb_id', 'parent_ids', 'label', 'rank', 'synonyms'], [])
  taxa = sorted({p['Organism ID'] for p in peptides} | {'3052236'}, key=int)
  _write_gz(out / 'ncbi_include.tsv.gz', ['taxon_id'], [[t] for t in taxa])


def make_allergens(path):
  path.write_text('Name,Species,Sequence\n'
                  'Hom s 1,Homo sapiens,MKVLAAGIVALLLAAGCSS\n'
                  'Gor g 1,Gorilla gorilla,\n')


SPECIES_META = {
  '108': ('Spirosoma linguale', 'UP000002028', '504472', 'Reference proteome', 'Spirosoma linguale DSM 74'),
  '3052236': ('Hepacivirus platyrrhini', 'UP000007049', '2847087', 'Reference proteome', 'GB virus B'),
}


def make_species(dest):
  """Selections for the two non-vertebrate fixture species, with the species-data.tsv a
  current selection writes (the repo fixtures predate it). Vertebrates get no selection,
  so assign skips them as EMPTY species: their ARC step needs dev's Biopython."""
  import shutil
  for taxon, (name, upid, ptaxon, ptype, label) in SPECIES_META.items():
    shutil.copytree(FIXTURES / 'species' / taxon, dest / taxon)
    (dest / taxon / 'species-data.tsv').write_text(
      'Species Taxon ID\tSpecies Name\tProteome ID\tProteome Taxon ID\tProteome Type\tProteome Label\n'
      f'{taxon}\t{name}\t{upid}\t{ptaxon}\t{ptype}\t{label}\n')
  return dest


OWL = """<?xml version="1.0"?>
<rdf:RDF xmlns:owl="http://www.w3.org/2002/07/owl#" xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"
         xmlns:rdfs="http://www.w3.org/2000/01/rdf-schema#">
  <owl:Ontology rdf:about="https://ontology.iedb.org/ontology/{name}.owl"/>
{classes}
</rdf:RDF>
"""
CLASS = ('  <owl:Class rdf:about="http://purl.obolibrary.org/obo/{id}"><rdfs:label>{label}</rdfs:label>'
         '{parent}</owl:Class>')


def make_owl(path, name, classes):
  rows = [CLASS.format(id=i, label=label, parent=f'<rdfs:subClassOf rdf:resource="http://purl.obolibrary.org/obo/{p}"/>'
                       if p else '') for i, label, p in classes]
  path.write_text(OWL.format(name=name, classes='\n'.join(rows)))


def make_workspace(root, home='home'):
  """Inputs plus an arborist.toml for the real pipeline, all offline. Returns the config path."""
  root = Path(root)
  make_iedb_dump(root / 'iedb_dump')
  make_taxdmp(root / 'taxdmp.zip')
  make_allergens(root / 'allergens.csv')
  make_species(root / 'species')
  make_owl(root / 'nonpeptide.owl', 'nonpeptide-tree', [
    ('BFO_0000040', 'material entity', None), ('BFO_0000023', 'role', None),
    ('CHEBI_15377', 'water', 'BFO_0000040')])
  make_owl(root / 'disease.owl', 'disease-tree', [
    ('DOID_4', 'disease', None), ('DOID_162', 'cancer', 'DOID_4')])
  config = root / 'arborist.toml'
  config.write_text(f"""
[arborist]
env = "test"
home = "{home}"
memory_gb = 8
workers = 2

[iedb]
snapshot = "iedb_query_20261129"
dump = "iedb_dump"
host = "web02.internal.iedb.org"
port = 3306
user = "iedb_query"
password_file = ""

[taxdmp]
version = "2026-08-01"
file = "taxdmp.zip"

[allergens]
file = "allergens.csv"

[uniprot]
release = "2026_04"

[proteome]
source = "species"

[pepmatch]
index = "keep"

[molecule]
nonpeptide = "nonpeptide.owl"

[disease]
file = "disease.owl"

[ontology]
version_date = "2026-12-09"
""")
  return config
