"""Collect every placeholder value produced by Study 1 and Study 2 and (optionally)
write them into the manuscript.

    python3 08_fill_placeholders.py                      # writes output/placeholder_values_ALL.csv
    python3 08_fill_placeholders.py manuscript.docx      # also writes manuscript_FILLED.docx

Only tags of the form [[RERUN: NAME]] whose NAME was produced by the scripts are replaced,
and the yellow highlight is removed from filled values. In manuscript/manuscript.txt only the
RoBMA results are filled this way, because they come from the long-running 07b_robma.R; all
other numbers in the text were checked against output/ by hand.
"""
import os, sys, json, re, zipfile, html
import pandas as pd

O1 = os.environ.get("PTSD_OUT", "output/study1")
O2 = os.environ.get("PTSD_OUT2", "output/study2")
vals = {}
p1 = os.path.join(O1, "placeholder_values_study1.json")
if os.path.exists(p1):
    for k, v in json.load(open(p1)).items():
        if isinstance(v, dict):
            for kk, vv in v.items():
                vals[f"{k}_{re.sub(r'[^A-Za-z0-9]', '', kk).upper()}"] = vv
        else:
            vals[k] = v
for fn in ["placeholder_values.csv", "placeholder_values_supp.csv", "placeholder_values_robma.csv"]:
    p2 = os.path.join(O2, fn)
    if os.path.exists(p2):
        vals.update(dict(pd.read_csv(p2, dtype=str, keep_default_na=False).values))
out_dir = os.path.dirname(O1.rstrip("/")) or "."
pd.DataFrame(sorted(vals.items()), columns=["tag", "value"]).to_csv(os.path.join(out_dir, "placeholder_values_ALL.csv"), index=False)
print(f"{len(vals)} placeholder values -> {out_dir}/placeholder_values_ALL.csv")

if len(sys.argv) > 1:
    src = sys.argv[1]; dst = re.sub(r"\.docx$", "_FILLED.docx", src)
    zin = zipfile.ZipFile(src)
    xml = zin.read("word/document.xml").decode("utf8")
    run_re = re.compile(r"<w:r>(<w:rPr>(?:(?!</w:rPr>).)*</w:rPr>)?<w:t[^>]*>\[\[RERUN: ([A-Z0-9_]+)\]\]</w:t></w:r>", re.S)
    filled, missing = [], set()
    def sub(m):
        tag = m.group(2)
        if tag not in vals:
            missing.add(tag); return m.group(0)
        rpr = re.sub(r"<w:b/>|<w:bCs/>|<w:highlight [^>]*/>", "", m.group(1) or "")
        filled.append(tag)
        val = re.sub(r"(?<![\w.])-(?=\.?\d)", "\u2212", str(vals[tag]))   # typographic minus
        return f'<w:r>{rpr}<w:t xml:space="preserve">{html.escape(val)}</w:t></w:r>'
    xml = run_re.sub(sub, xml)
    with zipfile.ZipFile(dst, "w", zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            data = xml.encode("utf8") if item.filename == "word/document.xml" else zin.read(item.filename)
            zout.writestr(item, data)
    left = len(re.findall(r"\[\[RERUN", xml))
    print(f"filled {len(filled)} tags -> {dst}; {left} highlighted tags remain")
    if missing:
        print("named tags with no value (check script output / RoBMA install):", ", ".join(sorted(missing)))
