"""Fill the word-count placeholders, then rebuild the documents that carry them.

Word counts cannot be known until the .docx files exist, so build_tables.py
leaves {{TOTAL_WORDS}}, {{TITLEPAGE_WORDS}}, {{BODY_WORDS}} and
{{ABSTRACT_WORDS}} in place and this script resolves them. Each placeholder is
a single whitespace-delimited token and is replaced by a single token, so
substituting them cannot change the count that was measured. The script
verifies that afterwards.

Order, from the repository root:
    python "manuscript/Biomedicine & Pharmacotherapy/_src/build_tables.py"
    python "manuscript/Biomedicine & Pharmacotherapy/_src/build.py"
    python "manuscript/Biomedicine & Pharmacotherapy/_src/finalise_counts.py"

The journal states no main-text word limit, so the figure reported on the
title page is the main text only (Introduction through Conclusions), which is
what a reader of that line would expect. The abstract limit is 250 words and
IS enforced here.
"""
import io
import os
import re
import subprocess
import sys

import docx

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
ABSTRACT_LIMIT = 250

# The main text: the numbered narrative sections only. Pandoc keeps the section
# number in the heading text, so the markers carry it.
MAIN_START = "1. Introduction"
MAIN_END = "Abbreviations"


def count_docx(path):
    d = docx.Document(path)
    w = sum(len(p.text.split()) for p in d.paragraphs)
    t = sum(len(p.text.split())
            for tb in d.tables for r in tb.rows for c in r.cells
            for p in c.paragraphs)
    return w + t


def main_text_words(path):
    """Words between the Introduction and Abbreviations headings."""
    d = docx.Document(path)
    inside, n = False, 0
    for p in d.paragraphs:
        txt = p.text.strip()
        if txt == MAIN_START:
            inside = True
            continue
        if txt == MAIN_END:
            inside = False
        if inside:
            n += len(txt.split())
    if n == 0:
        raise RuntimeError("could not locate the main text between %r and %r"
                           % (MAIN_START, MAIN_END))
    return n


def count_number_checks():
    """How many values check_numbers.py re-derives, counted by running it.

    Quoting the figure by hand in the submission guide is exactly the kind of
    statement that goes stale when a check is added, so it is measured here.
    """
    out = subprocess.run(
        [sys.executable, "-I", os.path.join(HERE, "check_numbers.py")],
        capture_output=True, text=True, encoding="utf-8", errors="replace")
    return len(re.findall(r"^  (?:ok|FAIL)", out.stdout, re.M))


def main():
    tp = count_docx(os.path.join(PKG, "Title_Page.docx"))
    ms = count_docx(os.path.join(PKG, "Manuscript.docx"))
    main_n = main_text_words(os.path.join(PKG, "Manuscript.docx"))

    man = io.open(os.path.join(HERE, "manuscript.md"), encoding="utf-8").read()
    abstract = man.split("## Abstract")[1].split("**Keywords:**")[0]
    n_abs = len(re.sub(r"[*_^~]", "", abstract).split())

    # The submission guide quotes how many values check_numbers.py re-derives.
    # Run it and count, so the figure cannot drift away from the checker.
    n_checks = count_number_checks()

    subs = {
        "N_CHECKS": str(n_checks),
        "TOTAL_WORDS": str(main_n),
        "TITLEPAGE_WORDS": str(tp),
        "BODY_WORDS": str(ms),
        "ABSTRACT_WORDS": str(n_abs),
    }

    print("main text %d words (the journal states no limit)" % main_n)
    print("whole manuscript file %d words; title page %d" % (ms, tp))
    print("abstract %d words (limit %d, headroom %d)"
          % (n_abs, ABSTRACT_LIMIT, ABSTRACT_LIMIT - n_abs))
    if n_abs > ABSTRACT_LIMIT:
        print("FAIL: abstract is over the limit")
        return 1

    changed = []
    for src in ("manuscript.md.in", "title_page.md.in", "cover_letter.md.in",
                "readme.md.in", "supplementary.md.in", "highlights.md.in"):
        spath = os.path.join(HERE, src)
        if not os.path.exists(spath):
            continue
        text = io.open(spath, encoding="utf-8").read()
        if not any("{{%s}}" % k in text for k in subs):
            continue
        # The .md was already written by build_tables.py; patch that, not the
        # .in source, so the placeholders survive for the next build.
        dst = os.path.join(HERE, src[:-3])
        out = io.open(dst, encoding="utf-8").read()
        for k, v in subs.items():
            out = out.replace("{{%s}}" % k, v)
        left = re.findall(r"\{\{([A-Z_]+)\}\}", out)
        if left:
            print("FAIL: %s still has placeholders: %s" % (src, sorted(set(left))))
            return 1
        io.open(dst, "w", encoding="utf-8").write(out)
        changed.append(os.path.basename(dst))
    print("filled counts in: %s" % ", ".join(changed))

    print("rebuilding")
    r = subprocess.run([sys.executable, os.path.join(HERE, "build.py")],
                       capture_output=True, text=True)
    if r.returncode:
        print(r.stdout[-2000:], r.stderr[-2000:])
        return 1

    # The count must not have moved: each placeholder was one token.
    again = main_text_words(os.path.join(PKG, "Manuscript.docx"))
    if again != main_n:
        print("FAIL: main text changed on rebuild, %d -> %d" % (main_n, again))
        return 1
    print("verified: main text still %d words after the rebuild" % again)
    return 0


if __name__ == "__main__":
    sys.exit(main())
