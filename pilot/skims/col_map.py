"""Map Boyd et al. 2017 tree tips -> Table S1 rows -> ENA runs (via SRA sample accession)."""
import zipfile, re, sys, csv, xml.etree.ElementTree as ET
X, TIPS, RUNS, OUT = sys.argv[1:5]
z = zipfile.ZipFile(X); m = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
ss = [''.join(t.text or '' for t in si.iter(m + 't')) for si in ET.fromstring(z.read('xl/sharedStrings.xml')).findall(m + 'si')]
def cells(r):
    d = {}
    for c in r.findall(m + 'c'):
        col = re.match(r'[A-Z]+', c.get('r')).group(); v = c.find(m + 'v')
        d[col] = '' if v is None else (ss[int(v.text)] if c.get('t') == 's' else v.text)
    return d
rows = [cells(r) for r in ET.fromstring(z.read('xl/worksheets/sheet1.xml')).iter(m + 'row')][4:]
rows = [r for r in rows if r.get('A', '').split(' ')[0] in ('Columbicola', 'Anatoecus', 'Craspedonirmus', 'Degeeriella', 'Proechinophthirus')]
tips = [l.strip() for l in open(TIPS)]
runs = {r['secondary_sample_accession']: r for r in csv.DictReader(open(RUNS), delimiter='\t')}
FIX = {'exilicornis': 'exilixornis', 'elbeli': 'ebeli', 'mjoebergi': 'mjobergi', 'Proechinophthirus': 'Proechiophthirus'}
def tipname(r):
    name = r['A'].replace('*', '').strip()
    for a, b in FIX.items(): name = name.replace(a, b)
    name = name.replace(' ', '_')
    host = r['E'].strip().replace(' ', '_')
    for cand in (name, f"{name}_ex_{host}", f"Columbicola_sp_{host}"):
        if cand in tips: return cand
    return None
out, used = [], set()
for r in rows:
    t = tipname(r); s = r.get('N', '').strip(); run = runs.get(s, {})
    out.append((t, r['A'], r['B'], s, run.get('run_accession', ''), run.get('base_count', '')))
    used.add(t)
w = csv.writer(open(OUT, 'w'), delimiter='\t')
w.writerow(['tip', 'table_name', 'species_group', 'sra_sample', 'run', 'bases'])
for o in out: w.writerow(o)
print('rows', len(out), 'tips matched', sum(1 for o in out if o[0]), 'with run', sum(1 for o in out if o[4]))
print('unmatched rows', [o[1] for o in out if not o[0]])
print('tips not in table', [t for t in tips if t not in used])
print('runs not used', [r['run_accession'] for s, r in runs.items() if s not in {o[3] for o in out}])
