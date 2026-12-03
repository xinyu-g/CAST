"""Minimal .xlsx reader (no openpyxl in the env): returns {sheet name: [rows of strings]}."""
import re, sys, zipfile, xml.etree.ElementTree as ET
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def col(ref):
    n = 0
    for ch in re.match(r"[A-Z]+", ref).group(0):
        n = n * 26 + ord(ch) - 64
    return n - 1


def read(path):
    z = zipfile.ZipFile(path)
    ss = []
    if "xl/sharedStrings.xml" in z.namelist():
        for si in ET.fromstring(z.read("xl/sharedStrings.xml")).iter(f"{NS}si"):
            ss.append("".join(t.text or "" for t in si.iter(f"{NS}t")))
    wb = ET.fromstring(z.read("xl/workbook.xml"))
    rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
    target = {r.get("Id"): r.get("Target") for r in rels}
    out = {}
    for s in wb.iter(f"{NS}sheet"):
        rid = s.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
        t = target[rid].lstrip("/")
        t = t if t.startswith("xl/") else "xl/" + t
        rows = []
        for r in ET.fromstring(z.read(t)).iter(f"{NS}row"):
            row = {}
            for c in r.iter(f"{NS}c"):
                v = c.find(f"{NS}v")
                if c.get("t") == "inlineStr":
                    val = "".join(x.text or "" for x in c.iter(f"{NS}t"))
                elif v is None:
                    continue
                else:
                    val = ss[int(v.text)] if c.get("t") == "s" else v.text
                row[col(c.get("r"))] = val
            rows.append([row.get(i, "") for i in range(max(row) + 1)] if row else [])
        out[s.get("name")] = rows
    return out


if __name__ == "__main__":
    for name, rows in read(sys.argv[1]).items():
        print("SHEET", name, len(rows))
        for r in rows[:6]:
            print(r[:16])
