"""Verify the snapshot, embedded PNGs, manuscript coverage and data joins."""
import csv
import hashlib
import re
import zipfile
from collections import Counter
from pathlib import Path

root = Path(__file__).resolve().parents[1]


def table(name):
    with (root / name).open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def check(condition, label):
    if not condition:
        raise ValueError(label)


manifest = (root / 'SHA256SUMS.txt').read_text(encoding='utf-8').splitlines()
for line in manifest:
    expected, name = line.split('  ', 1)
    check(digest((root / name).read_bytes()) == expected, name)

figures = table('figure_index.csv')
check(len(figures) == 14, 'figure index')
word = root / 'manuscript/FAK_IN10018_zh_v3.docx'
md = (root / 'manuscript/manuscript.md').read_text(encoding='utf-8')
with zipfile.ZipFile(word) as docx:
    check(docx.testzip() is None, 'Word ZIP integrity')
    check(docx.read('word/document.xml').count(b'<w:tbl>') == 4, 'tables')
    for i, row in enumerate(figures, 1):
        svg = root / row['file']
        check(digest(svg.read_bytes()) == row['sha256_svg'], str(svg))
        check(digest(docx.read(f'word/media/image{i}.png')) == row['sha256_png_in_word'], str(i))
        check('../' + row['file'] in md, str(svg))
refs = table('manuscript/references.csv')
check(len(refs) == 42 and all(r['url'] in md for r in refs), 'references')
for f in root.rglob('*.md'):
    if 'node_modules' in f.parts or '.venv' in f.parts:
        continue
    for name in re.findall(r'\]\(([^)]+)\)', f.read_text(encoding='utf-8')):
        if not name.startswith(('https://', 'http://', '#')):
            check((f.parent / name).exists(), str(f) + ' -> ' + name)

def source_key(r):
    return tuple(r[k] for k in ('mouse','group','day','endpoint','source','cell'))


records = table('data/measurements.csv')
locators = table('provenance/measurement_cells.csv')
check(len(records) == len(locators) == len(set(map(source_key, records))) == 1296, 'measurements')
check(set(map(source_key, records)) == set(map(source_key, locators)), 'source map')
animals = table('data/animals.csv')
check(len(animals) == len({r['mouse'] for r in animals}) == 48, 'animals')
check({r['mouse'] for r in animals} == {r['mouse'] for r in records}, 'mouse IDs')
for col, organ in [('P1_liver','liver'), ('P1_spleen','spleen'), ('P2_liver',None)]:
    samples = table('data/flow_P1.csv') if organ else table('data/P2/P2_animals.csv')
    got = {r['specimen'] for r in samples if not organ or r['organ'] == organ}
    check(got == {r['specimen'] for r in animals if r[col] == '1'}, col)

cells = table('data/myeloid_barcodes_0804.csv')
check(len(cells) == len({r['cell_id'] for r in cells}) == 4774, 'cell IDs')
def cluster(r):
    return (r['sample'], r['group'], r['annotation'])


counts = {cluster(r): int(r['count']) for r in table('data/myeloid_0804.csv')}
check(Counter(map(cluster, cells)) == counts, 'myeloid counts')
print(f'PASS: {len(manifest)} checksums, 14 figures, 4 tables, 42 references, '
      '48 animals, 1296 source matches, flow subsets and 4774 cells.')
