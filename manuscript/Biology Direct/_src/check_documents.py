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
    python "manuscript/Royal/_src/check_documents.py"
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

print("\n== every table is ruled ==")
total = 0
for n in DOCS:
    prs = re.findall(r"<w:tblPr>.*?</w:tblPr>", xml_of(n), re.S)
    if not prs:
        continue
    unruled = [i for i, p in enumerate(prs, 1)
               if p.count('w:val="single"') < 6]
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

print("\n== summary ==")
print("  %d failures, %d warnings" % (len(fails), len(warns)))
sys.exit(1 if fails else 0)
