# -*- coding: utf-8 -*-
"""Check the built Word files against each other.

check_numbers.py checks values against the analysis outputs and
check_package.py checks one document at a time. Neither catches a document
disagreeing with its neighbour: a title edited in the manuscript but not on the
title page, a stated word count that no longer matches, a figure promised in
the main text that the supplement does not carry. This checks the set.

It also verifies the things a reader sees first and a structural check usually
misses: that every table is actually ruled, that every embedded image is there,
and that no document still carries a placeholder.

Usage, from the repository root:
    python "manuscript/Biology Direct/_src/check_documents.py"
"""
import io
import os
import re
import sys
import zipfile

import docx

SRC = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(SRC)
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"

fails, warns = [], []


def bad(m):
    fails.append(m)
    print("  FAIL  " + m)


def warn(m):
    warns.append(m)
    print("  warn  " + m)


def ok(m):
    print("  ok    " + m)


def text_of(name):
    d = docx.Document(os.path.join(PKG, name))
    parts = [p.text for p in d.paragraphs]
    parts += [c.text for tb in d.tables for r in tb.rows for c in r.cells]
    return "\n".join(parts)


def xml_of(name, part="word/document.xml"):
    with zipfile.ZipFile(os.path.join(PKG, name)) as z:
        return z.read(part).decode("utf-8")


DOCS = ["Title_Page.docx", "Manuscript.docx", "Supplementary_Material.docx",
        "Cover_Letter.docx", "00_Submission_Guide.docx"]
T = {n: text_of(n) for n in DOCS}
MAN, SUP, TP, CL = (T["Manuscript.docx"], T["Supplementary_Material.docx"],
                    T["Title_Page.docx"], T["Cover_Letter.docx"])

def style_borders(name):
    """styleId -> how many 'single' edges that style's tblBorders defines."""
    out = {}
    for m in re.finditer(r'<w:style [^>]*w:styleId="([^"]+)"[^>]*>(.*?)</w:style>',
                         xml_of(name, "word/styles.xml"), re.S):
        b = re.search(r"<w:tblBorders>.*?</w:tblBorders>", m.group(2), re.S)
        out[m.group(1)] = b.group(0).count('w:val="single"') if b else 0
    return out


print("\n== every table is ruled ==")
total = 0
for n in DOCS:
    prs = re.findall(r"<w:tblPr>.*?</w:tblPr>", xml_of(n), re.S)
    if not prs:
        continue
    sb = style_borders(n)
    unruled = []
    for i, p in enumerate(prs, 1):
        if p.count('w:val="single"') >= 6:
            continue
        # Word moves a table's direct borders into the referenced table style
        # when it re-saves the file, so a table that carries none of its own is
        # still ruled if its style defines the full grid.
        st = re.search(r'<w:tblStyle w:val="([^"]+)"', p)
        if st and sb.get(st.group(1), 0) >= 6:
            continue
        unruled.append(i)
    total += len(prs)
    if unruled:
        bad("%s: table(s) %s have no full grid" % (n, unruled))
    else:
        ok("%-30s %2d table(s), all four edges and both insides" % (n, len(prs)))
print("  %d tables ruled in total" % total)

print("\n== the supplement carries its own figures ==")
with zipfile.ZipFile(os.path.join(PKG, "Supplementary_Material.docx")) as z:
    media = [m for m in z.namelist() if m.startswith("word/media/")]
caps = sorted(set(re.findall(r"Figure S(\d)\.", SUP)))
if len(media) != len(caps):
    bad("%d image(s) embedded but %d figure caption(s)" % (len(media), len(caps)))
else:
    ok("%d images embedded, %d captions, S1 to S%s" % (len(media), len(caps), caps[-1]))
sizes = re.findall(r'<wp:extent cx="(\d+)" cy="(\d+)"', xml_of("Supplementary_Material.docx"))
oversize = [i for i, (cx, cy) in enumerate(sizes, 1)
            if int(cx) / 914400.0 * 2.54 > 17 or int(cy) / 914400.0 * 2.54 > 24]
if oversize:
    bad("figure(s) %s overflow the page" % oversize)
else:
    ok("every embedded figure fits the page")

print("\n== the documents agree with each other ==")
title = None
for line in io.open(os.path.join(SRC, "manuscript.md"), encoding="utf-8"):
    if line.startswith("# "):
        title = line[2:].strip()
        break
for n, t in T.items():
    if n == "00_Submission_Guide.docx":
        continue
    if title.replace("’", "'") not in t.replace("’", "'"):
        bad("%s does not carry the manuscript title" % n)
    else:
        ok("%-30s title matches" % n)

AUTHORS = ["Abhishek Anil", "Sayantan Shankar Roy", "Archana", "Debasish Hota",
           "Anand Srinivasan"]
missing = [a for a in AUTHORS if a not in TP]
if missing:
    bad("title page is missing author(s): %s" % missing)
else:
    ok("title page lists all %d authors" % len(AUTHORS))
# BMC asks for author initials in the contributions statement, not full
# names, so look for the initials as well as the surname.
CONTRIB = MAN.split("Authors' contributions")[-1][:1200] \
    if "Authors' contributions" in MAN else MAN
for a in AUTHORS:
    inits = "".join(w[0] for w in a.replace(".", "").split())
    if (a.split()[-1] not in MAN
            and not re.search(r"\b%s\b" % inits, CONTRIB)):
        warn("%s (%s) does not appear in the contributions statement"
             % (a, inits))

DOI = "10.5281/zenodo.20558774"
for n in ("Manuscript.docx", "00_Submission_Guide.docx"):
    if DOI not in T[n]:
        bad("%s does not cite the archive DOI" % n)
    else:
        ok("%-30s cites %s" % (n, DOI))
other = set(re.findall(r"zenodo\.(\d+)", "\n".join(T.values()))) - {"20558774"}
if other:
    bad("a different Zenodo record is cited somewhere: %s" % sorted(other))

print("\n== stated counts match what is there ==")
# The title page states the main text only, which is how BMC counts it, and
# the journal sets no limit on it. Measure the same span the title page names.
m = re.search(r"Main text ([\d,]+) words", TP)
stated = int(m.group(1).replace(",", "")) if m else None
_d = docx.Document(os.path.join(PKG, "Manuscript.docx"))
inside, actual = False, 0
for p in _d.paragraphs:
    t = p.text.strip()
    if t == "Background":
        inside = True
        continue
    if t == "List of abbreviations":
        inside = False
    if inside:
        actual += len(t.split())
if stated is None:
    bad("the title page states no main-text word count")
elif stated != actual:
    bad("title page states %d main-text words, the manuscript has %d"
        % (stated, actual))
else:
    ok("main text %s words as stated (no journal limit)" % f"{stated:,}")

m = re.search(r"Abstract (\d+) words", TP)
src = io.open(os.path.join(SRC, "manuscript.md"), encoding="utf-8").read()
abs_actual = len(re.sub(r"[*_^~]", "",
                        src.split("## Abstract")[1].split("**Keywords:**")[0]
                        ).split())
if m and int(m.group(1)) != abs_actual:
    bad("title page states a %s-word abstract, it is %d" % (m.group(1), abs_actual))
elif m:
    if abs_actual > 350:
        bad("abstract is %d words, over the 350-word limit" % abs_actual)
    else:
        ok("abstract %s words as stated, limit 350, headroom %d"
           % (m.group(1), 350 - abs_actual))

# Pandoc turns the reference list into a Word numbered list, so the digits
# are list formatting rather than text. Count the paragraphs between the
# References heading and the next one, and check each is actually numbered.
d = docx.Document(os.path.join(PKG, "Manuscript.docx"))
ps = d.paragraphs
i = [k for k, x in enumerate(ps) if x.text.strip() == "References"][0]
j = [k for k, x in enumerate(ps)
     if k > i and x.style.name.startswith("Heading")][0]
refs = [x for x in ps[i + 1:j] if x.text.strip()]
nref = len(refs)
unnumbered = [k for k, x in enumerate(refs, 1)
              if x._p.find(".//" + W + "numPr") is None]
if unnumbered:
    bad("reference(s) %s carry no list numbering" % unnumbered)
else:
    ok("all %d references carry Word list numbering" % nref)
m = re.search(r"References: (\d+)", TP)
if m and int(m.group(1)) != nref:
    bad("title page states %s references, the list has %d" % (m.group(1), nref))
else:
    ok("%d references, stated correctly" % nref)

m = re.search(r"(\d+) figures?, (\d+) tables?", TP)
# Counted from the document, not hardcoded: a figure added without updating the
# title page is exactly the kind of slip this checker exists to catch, and the
# count was wrong for one build on 2026-12-17 because it was a constant.
# MAN is the docx text, where markdown bold has become real bold runs, so the
# asterisks are gone and the captions read "Fig. 1 ..." and "Table 1. ...".
nfig = len(set(re.findall(r"^\s*Fig\. (\d+) ", MAN, re.M)))
ntab = len(set(re.findall(r"^\s*Table (\d+)\. ", MAN, re.M)))
if m:
    if (int(m.group(1)), int(m.group(2))) != (nfig, ntab):
        bad("title page states %s figures and %s tables; the paper has %d and %d"
            % (m.group(1), m.group(2), nfig, ntab))
    else:
        ok("display items stated correctly: %d figures, %d tables" % (nfig, ntab))

print("\n== nothing promised is missing ==")
for kind, pat, src, where in (
        ("ESM table", r"table S(\d)", MAN, SUP),
        ("ESM figure", r"figure S(\d)", MAN, SUP)):
    cited = sorted(set(re.findall(pat, MAN, re.I)))
    for c in cited:
        label = "%s S%s." % (kind.split()[1].capitalize(), c)
        if label not in where:
            bad("the manuscript cites %s S%s but the supplement has no %s"
                % (kind.split()[1], c, label))
    ok("%s: all %d cited items present in the supplement" % (kind, len(cited)))

for n, t in T.items():
    left = set(re.findall(r"\{\{[A-Z_0-9]+\}\}", t)) | set(
        re.findall(r"\[\[TBD:[A-Z_0-9]+\]\]", t))
    if left:
        bad("%s still has placeholder(s) %s" % (n, sorted(left)))
ok("no placeholders in any document")

print("\n== display items are cited in ascending order ==")
# BMC asks that figures be numbered in the order they are first mentioned. The
# running text is what counts: a caption citing its own figure, or a table
# footnote pointing forward, does not make the figure cited. Numbering drifts
# out of order whenever the argument is resequenced without the figures being
# renumbered with it, and an item can end up never cited at all.
_md = io.open(os.path.join(SRC, "manuscript.md"), encoding="utf-8").read()
_run = _md.split("## References")[0]
for kind, total, pat in (
        ("figure", 6, r"Figs?\.\s*(\d+(?:\s*(?:and|to|,)\s*\d+)*)"),
        ("table", 3, r"Tables?\s+(\d+(?:\s*(?:and|to|,)\s*\d+)*)")):
    seen = []
    for m in re.finditer(pat, _run):
        for tok in re.findall(r"\d+", m.group(1)):
            n = int(tok)
            if n not in seen:
                seen.append(n)
    missing = [i for i in range(1, total + 1) if i not in seen]
    if missing:
        bad("%s(s) %s never cited in the running text"
            % (kind, ", ".join(str(i) for i in missing)))
    if seen != sorted(seen):
        bad("%ss are first mentioned in the order %s, which is not ascending"
            % (kind, seen))
    if not missing and seen == sorted(seen):
        ok("all %d %ss cited in the running text, in ascending order"
           % (total, kind))

print("\n== repeated claims cite the same source ==")
# Renumbering the reference list is the one edit that can leave a citation
# pointing at the wrong paper while every count still adds up: the number is
# valid, the reference exists, and only the pairing is wrong. A figure legend
# is the easiest place for it to survive, because it sits after the reference
# list and reads correctly on its own. Each pin below names a claim and the
# first author who reported it, and every citation attached to that claim in
# either document must resolve to that author.
_md = io.open(os.path.join(SRC, "manuscript.md"), encoding="utf-8").read()
_refs = dict(
    (int(n), a) for n, a in
    re.findall(r"^(\d{1,2})\. ([A-Z][A-Za-z\u00c0-\u024f'\u2019-]+)", _md, re.M))

PINS = [
    ("platelet nadir window", "Rasche",
     r"(?:range|window) of 1 to 6(?: days)?\s*\[(\d+)\]"),
    ("platelet nadir depth", "Rasche",
     r"severe (?:acute kidney injury|renal failure)[^.\[]*\[(\d+)\]"),
    ("Puumala viraemia clearance", "Korva",
     r"16 days reported for Puumala infection\s*\[(\d+)\]"),
    ("CD8 effector peak", "Lindgren",
     r"(?:first fortnight of symptoms|first two weeks of symptoms)[^.\[]*\[(\d+)\]"),
    ("trial between-arm reduction", "Huggins",
     r"71\.9% unadjusted reduction[^.\[]*\[(\d+)\]"),
]
for label, author, pat in PINS:
    seen = []
    for doc, text in (("manuscript", MAN), ("supplement", SUP)):
        for m in re.finditer(pat, text):
            n = int(m.group(1))
            seen.append((doc, n, _refs.get(n, "?")))
    if not seen:
        warn("no citation found for the %s claim; the pin may be stale" % label)
        continue
    wrong = [(d, n, a) for d, n, a in seen if a != author]
    if wrong:
        for d, n, a in wrong:
            bad("the %s claim cites [%d] (%s) in the %s; it should cite %s"
                % (label, n, a, d, author))
    else:
        ok("%-32s cited as %s in all %d place(s)"
           % (label, author, len(seen)))


# ---- cross-references to main display items, in either case ---------------
# The Table S8 footnote read "table 3 and figure 5" in lower case. The
# ascending-order guard above scans "Fig."/"Table" in the running text of the
# manuscript only, so a lower-case reference, in the supplement, to a main
# display item was invisible to it, and survived the renumbering that made it
# wrong. Scan both documents, both cases, and bound the numbers.
print("\n== cross-references to main figures and tables are in range ==")
MAIN_FIGS, MAIN_TABS = 6, 3
_man = io.open(os.path.join(SRC, "manuscript.md"), encoding="utf-8").read()
_sup = io.open(os.path.join(SRC, "supplementary.md"), encoding="utf-8").read()
xref_bad = False
for doc, text in (("manuscript", _man), ("supplement", _sup)):
    for m in re.finditer(r"(?<![A-Za-z])(figure|fig\.|table)\s+(\d{1,2})(?![\d.])",
                         text, re.I):
        word, num = m.group(1).lower(), int(m.group(2))
        if re.match(r"\|\s*$", text[:m.start()].rsplit("\n", 1)[-1]):
            continue                      # a value in a table cell, not a reference
        limit = MAIN_TABS if word == "table" else MAIN_FIGS
        kind = "table" if word == "table" else "figure"
        if num > limit:
            bad("%s refers to %s %d, but the manuscript has only %d %ss"
                % (doc, kind, num, limit, kind))
            xref_bad = True
        elif m.group(1).islower() and doc == "supplement":
            warn("%s refers to '%s %d' in lower case; check it still points "
                 "at the intended item" % (doc, word, num))
if not xref_bad:
    ok("every cross-reference to a main figure or table is within range")

# ---- figure scripts must read the live bibliography ----------------------
# make_s7.R prints citation numbers inside Figure S6. It read the superseded
# BMC draft, so the published artwork named Korva [26] and Rasche [25] while
# this package numbers them [26] and [25] only by coincidence of the old list.
print("\n== figure scripts read this package's bibliography ==")
ROOT = os.path.dirname(os.path.dirname(PKG))
_s7 = os.path.join(ROOT, "R", "make_s7.R")
if os.path.exists(_s7):
    src = io.open(_s7, encoding="utf-8", errors="replace").read()
    paths = re.findall(r'file\.path\("manuscript",\s*"([^"]+)"', src)
    stray = [q for q in paths if q != os.path.basename(PKG)]
    if stray:
        bad("make_s7.R reads the bibliography from %s, not %s"
            % (", ".join(sorted(set(stray))), os.path.basename(PKG)))
    else:
        ok("make_s7.R reads %-21s bibliography" % os.path.basename(PKG))
else:
    warn("make_s7.R not found; skipped the bibliography-source check")

# ---- the built parameter table must match the live model -----------------
# Table S1 shipped "Calibrated ... Medium" for two ribavirin parameters that
# model/parameters.R records as assumed and low, because parameter_table.csv
# had not been regenerated since that edit.
print("\n== table S1 matches model/parameters.R ==")
_pt = os.path.join(ROOT, "outputs", "parameter_table.csv")
_pr = os.path.join(ROOT, "model", "parameters.R")
if os.path.exists(_pt) and os.path.exists(_pr):
    if os.path.getmtime(_pt) < os.path.getmtime(_pr):
        bad("outputs/parameter_table.csv is older than model/parameters.R; "
            "table S1 may be stale. Rebuild it before building the tables")
    else:
        ok("parameter_table.csv is newer than parameters.R")
    import csv as _csv
    with io.open(_pt, encoding="utf-8-sig") as fh:
        pt = {r["parameter"]: r for r in _csv.DictReader(fh)}
    srcR = io.open(_pr, encoding="utf-8", errors="replace").read()
    mism = []
    for name, row in pt.items():
        m = re.search(r'parameter="%s",.*?confidence="([a-z]+)"' % re.escape(name),
                      srcR, re.S)
        if m and m.group(1).lower() != row["confidence"].strip().lower():
            mism.append("%s (%s in the table, %s in the code)"
                        % (name, row["confidence"], m.group(1)))
    if mism:
        bad("confidence labels disagree with the model: " + "; ".join(mism[:5]))
    else:
        ok("all %d confidence labels agree with model/parameters.R" % len(pt))
else:
    warn("parameter_table.csv or parameters.R not found; skipped")

print("\n== summary ==")
print("  %d failures, %d warnings" % (len(fails), len(warns)))
sys.exit(1 if fails else 0)
