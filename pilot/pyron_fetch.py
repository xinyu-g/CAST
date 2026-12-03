"""Fetch GenBank records for the Pyron et al. 2013 accession appendix (2026-11-20, user-approved NCBI queries).

Reads the accession table (JSON rows extracted from 1471-2148-13-93-S2.docx), fetches records from NCBI efetch in
batches of 200 (GenBank flat text, no API key, generic tool name, no contact details) and keeps per accession: the
first reference (authors, title, journal), the organism and its lineage. Resumable: batches already saved are skipped.

  python pyron_fetch.py rows.json OUT_DIR  ->  OUT_DIR/batch_*.gb, OUT_DIR/records.json
"""
import json, os, re, sys, time, urllib.parse, urllib.request
rows, out = sys.argv[1], sys.argv[2]
t = [r for r in json.load(open(rows)) if len(r) == 13][1:]
acc = sorted({c.replace(" ", "_") for r in t for c in r[1:] if re.fullmatch(r"[A-Z]{1,2}[_ ]?\d{5,8}(\.\d+)?", c)})
print(len(acc), "accessions", flush=True)
URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
B = 200
for i in range(0, len(acc), B):
    f = f"{out}/batch_{i // B:03d}.gb"
    if os.path.exists(f) and os.path.getsize(f) > 0:
        continue
    data = urllib.parse.urlencode({"db": "nuccore", "id": ",".join(acc[i:i + B]), "rettype": "gb",
                                   "retmode": "text", "tool": "phylo_research_script"}).encode()
    for attempt in range(5):
        try:
            txt = urllib.request.urlopen(URL, data=data, timeout=120).read().decode()
            break
        except Exception as e:
            print("retry", i, e, flush=True); time.sleep(5 * (attempt + 1))
    else:
        sys.exit(f"failed at batch {i // B}")
    open(f, "w").write(txt)
    print("batch", i // B, txt.count("\n//"), flush=True)
    time.sleep(0.5)


def parse(rec):
    d = {}
    m = re.search(r"^ACCESSION\s+(\S+)", rec, re.M); d["acc"] = m.group(1) if m else None
    m = re.search(r"^VERSION\s+(\S+)", rec, re.M); d["version"] = m.group(1) if m else None
    m = re.search(r"^  ORGANISM\s+(.+?)\n((?:            .+\n)+)", rec, re.M)
    if m:
        d["organism"] = m.group(1).strip()
        d["lineage"] = [x.strip(" .") for x in " ".join(m.group(2).split()).split(";")]
    refs = []
    for r in re.split(r"^REFERENCE", rec, flags=re.M)[1:]:
        g = lambda k: " ".join(re.search(rf"^  {k}\s+(.+?)(?=^  [A-Z]|^[A-Z]|\Z)", r, re.M | re.S).group(1).split()) \
            if re.search(rf"^  {k}\s", r, re.M) else ""
        refs.append({"authors": g("AUTHORS") or g("CONSRTM"), "title": g("TITLE"), "journal": g("JOURNAL")})
    d["refs"] = refs
    return d


recs = {}
for f in sorted(os.listdir(out)):
    if f.startswith("batch_"):
        for rec in open(f"{out}/{f}").read().split("\n//"):
            if "ACCESSION" in rec:
                d = parse(rec)
                recs[d["acc"]] = d
json.dump(recs, open(f"{out}/records.json", "w"))
print(len(recs), "records;", len(set(acc) - set(recs)), "missing")
