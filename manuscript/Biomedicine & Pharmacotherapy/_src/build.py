"""Build the Biomedicine & Pharmacotherapy submission package.

Converts the Markdown sources to .docx with pandoc, so LaTeX maths becomes
native Word equations, copies the figures out of outputs/ under their
submission names, and reports anything missing.

What the journal's guide for authors asks of the files, and where it is done:

  * editable Word files in a single column: pandoc writes .docx;
  * no vertical rules or shading in tables: rule_tables() writes horizontal
    rules only, into the table style and into every table;
  * no underline or strikethrough: strip_underline() removes the underline
    pandoc's hyperlink style would otherwise carry;
  * figures as separate files with logical names: copy_figures().

The manuscript and supplement are double spaced with continuous line numbers
and a page number in the footer, which is what a reviewer needs to refer to a
line. All text, headings and links included, is black. Both are done in a
patched pandoc reference document and again on the built file, so a rebuild
cannot lose them.

Run build_tables.py first: it writes manuscript.md and supplementary.md from
the .md.in sources with every data table filled in from outputs/.

Usage, from the repository root:
    python "manuscript/Biomedicine & Pharmacotherapy/_src/build_tables.py"
    python "manuscript/Biomedicine & Pharmacotherapy/_src/build.py"
"""
import io
import os
import re
import shutil
import datetime
import subprocess
import zipfile
from xml.sax.saxutils import escape

import pypandoc

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)                       # the journal's folder
REPO = os.path.dirname(os.path.dirname(PKG))      # repository root
OUTPUTS = os.path.join(REPO, "outputs")

# The document-properties author. Every built file carries this name in
# dc:creator and cp:lastModifiedBy, so that the package metadata names a
# person rather than whatever account or template produced the file.
AUTHORS = "Dr. Abhishek Anil"
STAMP = datetime.datetime.now().strftime("%Y-%m-%dT%H:%M:%SZ")
SUPP_FIGS = os.path.join(REPO, "manuscript", "supplementary")
FIGDIR = os.path.join(PKG, "Figures")

# (source markdown, output .docx, double spaced and line numbered?)
DOCS = [
    ("title_page.md",    "Title_Page.docx",                 False),
    ("manuscript.md",    "Manuscript.docx",                 True),
    ("supplementary.md", "Supplementary_Material.docx",     True),
    ("highlights.md",    "Highlights.docx",                 False),
    ("cover_letter.md",  "Cover_Letter.docx",               False),
    ("readme.md",        "00_Submission_Guide.docx",        False),
]

FIGURES = {
    "Figure_1.png":  os.path.join(OUTPUTS, "viral_kinetics.png"),
    "Figure_2.png":  os.path.join(OUTPUTS, "identifiability_profile.png"),
    "Figure_3.png":  os.path.join(OUTPUTS, "treatment_window.png"),
    "Figure_4.png":  os.path.join(OUTPUTS, "organ_injury_heatmap.png"),
    "Figure_5.png":  os.path.join(OUTPUTS, "burnin_sensitivity.png"),
    "Figure_6.png":  os.path.join(OUTPUTS, "duration_start_interaction.png"),
    "Figure_S1.png": os.path.join(OUTPUTS, "pk_profiles.png"),
    "Figure_S2.png": os.path.join(OUTPUTS, "adaptive_immunity_heatmap.png"),
    "Figure_S3.png": os.path.join(SUPP_FIGS, "FigureS4_ribavirin_ablation.png"),
    "Figure_S4.png": os.path.join(OUTPUTS, "preexposure_viral_peak.png"),
    "Figure_S5.png": os.path.join(OUTPUTS, "gsa_prcc_tornado.png"),
    "Figure_S6.png": os.path.join(OUTPUTS, "figure_S7_external_validation.png"),
}

LN_NUM = '<w:lnNumType w:countBy="1" w:restart="continuous" w:distance="360"/>'
LINE = 'w:line="480" w:lineRule="auto"'   # 480 twentieths of a point is double
SPACED_STYLES = ("Normal", "BodyText", "FirstParagraph", "Compact")
BLACK = '<w:color w:val="000000"/>'


def _force_line_spacing(pPr_block):
    if "<w:spacing" in pPr_block:
        def fix(m):
            tag = m.group(0)
            tag = re.sub(r'\s*w:line="[^"]*"', "", tag)
            tag = re.sub(r'\s*w:lineRule="[^"]*"', "", tag)
            return tag.rstrip("/>").rstrip() + " " + LINE + "/>"
        return re.sub(r"<w:spacing[^>]*/>", fix, pPr_block, count=1)
    return pPr_block.replace("<w:pPr>", "<w:pPr><w:spacing " + LINE + "/>", 1)


def set_double_spacing(styles_xml):
    """Pandoc's body text is not the Normal style: it uses Compact, BodyText
    and FirstParagraph, each setting only before/after. Setting the line height
    on Normal alone therefore does nothing visible, so it is written into the
    document defaults and into each of those styles."""
    m = re.search(r"<w:pPrDefault>.*?</w:pPrDefault>", styles_xml, re.S)
    if m:
        styles_xml = styles_xml.replace(m.group(0), _force_line_spacing(m.group(0)), 1)
    for sid in SPACED_STYLES:
        m = re.search(r'<w:style [^>]*w:styleId="%s".*?</w:style>' % sid, styles_xml, re.S)
        if not m:
            continue
        block = m.group(0)
        if "<w:pPr>" in block:
            patched = _force_line_spacing(block)
        else:
            anchor = re.search(r"<w:qFormat\s*/>|<w:name [^>]*/>", block)
            if not anchor:
                continue
            patched = block.replace(
                anchor.group(0),
                anchor.group(0) + "<w:pPr><w:spacing " + LINE + "/></w:pPr>", 1)
        styles_xml = styles_xml.replace(block, patched, 1)
    return styles_xml


def set_black(xml):
    """Make every run colour black: headings, title, captions and links.

    Pandoc's reference document colours its headings and hyperlinks from the
    theme's accent colour. A manuscript is read in black on white, so each
    w:color element, whatever it named, is replaced by plain black.
    """
    return re.sub(r"<w:color [^>]*/>", BLACK, xml)


def strip_underline(xml):
    """Remove underline and strikethrough, which the journal asks not to see."""
    xml = re.sub(r"<w:u [^>]*/>", "", xml)
    return re.sub(r"<w:d?strike(?: [^>]*)?/>", "", xml)


# Three quarters of a point, solid black, above and below each table and
# between its rows. The journal asks for no vertical rules and no shading, so
# the left, right and inside-vertical edges are deliberately not drawn.
BORDER = '<w:%s w:val="single" w:sz="6" w:space="0" w:color="000000"/>'
NOBORDER = '<w:%s w:val="nil"/>'
# Schema order inside w:tblBorders: top, left, bottom, right, insideH, insideV.
TBL_BORDERS = ("<w:tblBorders>"
               + BORDER % "top" + NOBORDER % "left"
               + BORDER % "bottom" + NOBORDER % "right"
               + BORDER % "insideH" + NOBORDER % "insideV"
               + "</w:tblBorders>")
# Pandoc sets top and bottom cell padding to zero, which sits the text hard
# against the rules; 40 twentieths of a point lifts it clear of both.
PAD = 40


def set_table_borders(styles_xml):
    """Give the Table style its horizontal rules.

    Order matters in OOXML: inside w:tblPr, w:tblBorders must follow w:tblInd
    and precede w:tblCellMar, or Word rejects the file.
    """
    m = re.search(r'<w:style [^>]*w:styleId="Table".*?</w:style>', styles_xml,
                  re.S)
    if not m:
        raise RuntimeError("no Table style in the reference document")
    block = m.group(0)
    if "<w:tblBorders>" in block:
        return styles_xml
    if "<w:tblCellMar>" not in block:
        raise RuntimeError("Table style has no w:tblCellMar to anchor against")
    patched = block.replace("<w:tblCellMar>",
                            TBL_BORDERS + "<w:tblCellMar>", 1)

    def pad(m):
        return '<w:%s w:w="%d" w:type="dxa"/>' % (m.group(1), PAD)
    patched = re.sub(r'<w:(top|bottom) w:w="0" w:type="dxa" ?/>', pad, patched)
    return styles_xml.replace(block, patched, 1)


def make_reference_docx(path, spaced):
    """Write a pandoc reference document.

    spaced=True adds double line spacing and continuous line numbers, for the
    manuscript and the supplement; the other documents use the same styles at
    single spacing.
    """
    raw = pypandoc.get_pandoc_path()
    base = os.path.join(os.path.dirname(path), "_pandoc_default.docx")
    # subprocess, not os.system: the package path contains a space and an
    # ampersand, both of which a shell would mangle.
    res = subprocess.run([raw, "--print-default-data-file", "reference.docx"],
                         capture_output=True)
    if res.returncode != 0 or not res.stdout:
        raise RuntimeError("could not extract pandoc's default reference.docx: %s"
                           % res.stderr.decode("utf-8", "replace")[:200])
    with open(base, "wb") as fh:
        fh.write(res.stdout)
    with zipfile.ZipFile(base) as zin:
        items = {n: zin.read(n) for n in zin.namelist()}
    styles = items["word/styles.xml"].decode("utf-8")
    if spaced:
        doc = items["word/document.xml"].decode("utf-8")
        if "<w:lnNumType" not in doc:
            # lnNumType must precede w:cols inside w:sectPr to satisfy the schema.
            if "<w:cols" in doc:
                doc = doc.replace("<w:cols", LN_NUM + "<w:cols", 1)
            else:
                doc = doc.replace("</w:sectPr>", LN_NUM + "</w:sectPr>", 1)
        items["word/document.xml"] = doc.encode("utf-8")
        styles = set_double_spacing(styles)
    styles = strip_underline(set_black(set_table_borders(styles)))
    items["word/styles.xml"] = styles.encode("utf-8")
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as zout:
        for name, data in items.items():
            zout.writestr(name, data)
    os.remove(base)
    return path


def strip_frontmatter(text):
    if text.startswith("---"):
        end = text.find("\n---", 3)
        if end != -1:
            nl = text.find("\n", end + 1)
            return text[nl + 1:] if nl != -1 else ""
    return text


def _rewrite(path, edit):
    """Apply edit(name, data) -> data to every part of a .docx, in place.

    edit may also return a dict of extra parts to add under the key None.
    """
    with zipfile.ZipFile(path) as z:
        items = [(i.filename, z.read(i.filename)) for i in z.infolist()]
    extra = {}
    out = []
    for name, data in items:
        res = edit(name, data, extra)
        out.append((name, data if res is None else res))
    tmp = path + ".tmp"
    with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as z:
        for name, data in out:
            z.writestr(name, data)
        for name, data in extra.items():
            z.writestr(name, data)
    os.replace(tmp, path)


def clean_metadata(path, title, authors):
    """Replace the document properties pandoc inherits from the reference file.

    The reference document is a 2008-era template, so every built file would
    otherwise carry its word count, page count, application name and template
    name, none of which describe the file they are attached to. A submission
    system that reads those fields would be told the manuscript is 83 words
    long. Author and title are set from the paper itself; the counts are
    dropped rather than recomputed, and the word processor regenerates them.
    """
    core = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<cp:coreProperties'
        ' xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/'
        'core-properties"'
        ' xmlns:dc="http://purl.org/dc/elements/1.1/"'
        ' xmlns:dcterms="http://purl.org/dc/terms/"'
        ' xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">'
        '<dc:title>%s</dc:title>'
        '<dc:creator>%s</dc:creator>'
        '<cp:lastModifiedBy>%s</cp:lastModifiedBy>'
        '<dcterms:created xsi:type="dcterms:W3CDTF">%s</dcterms:created>'
        '<dcterms:modified xsi:type="dcterms:W3CDTF">%s</dcterms:modified>'
        '</cp:coreProperties>'
    ) % (escape(title), escape(authors), escape(authors), STAMP, STAMP)

    app = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Properties'
        ' xmlns="http://schemas.openxmlformats.org/officeDocument/2006/'
        'extended-properties"'
        ' xmlns:vt="http://schemas.openxmlformats.org/officeDocument/2006/'
        'docPropsVTypes">'
        '<DocSecurity>0</DocSecurity><ScaleCrop>false</ScaleCrop>'
        '<LinksUpToDate>false</LinksUpToDate><SharedDoc>false</SharedDoc>'
        '<HyperlinksChanged>false</HyperlinksChanged>'
        '</Properties>'
    )
    replace = {"docProps/core.xml": core, "docProps/app.xml": app}

    def edit(name, data, extra):
        if name in replace:
            return replace[name].encode("utf-8")
    _rewrite(path, edit)


def rule_tables(path):
    """Write the rules into every table directly, not just into the style.

    Setting borders on the Table style alone is not enough: whether a reader
    sees them then depends on the word processor resolving table-style
    inheritance, and Word, its older versions and other viewers do not agree.
    Direct table properties cannot be overridden, so the rules are written
    into each w:tblPr as well.

    Schema order inside w:tblPr puts w:tblBorders after w:tblW and w:tblInd
    and before w:tblLayout, w:tblCellMar and w:tblLook, so the insert goes in
    front of whichever of those three appears first.
    """
    AFTER = ("<w:tblLayout", "<w:tblCellMar", "<w:tblLook")
    CELLMAR = ("<w:tblCellMar>"
               + '<w:top w:w="%d" w:type="dxa"/>' % PAD
               + '<w:left w:w="108" w:type="dxa"/>'
               + '<w:bottom w:w="%d" w:type="dxa"/>' % PAD
               + '<w:right w:w="108" w:type="dxa"/>'
               + "</w:tblCellMar>")
    count = [0]

    def fix(m):
        block = m.group(0)
        if "<w:tblBorders>" in block:
            return block
        count[0] += 1
        add = TBL_BORDERS
        if "<w:tblCellMar>" not in block:
            add += CELLMAR
        for tag in AFTER:
            if tag in block:
                return block.replace(tag, add + tag, 1)
        return block.replace("</w:tblPr>", add + "</w:tblPr>", 1)

    def edit(name, data, extra):
        if name == "word/document.xml":
            doc = re.sub(r"<w:tblPr>.*?</w:tblPr>", fix, data.decode("utf-8"),
                         flags=re.S)
            return doc.encode("utf-8")
    _rewrite(path, edit)
    return count[0]


def plain_black(path):
    """Black text and no underline in the built file, whatever pandoc wrote.

    The reference document already says so, but pandoc adds styles of its own
    at conversion time, so the built file is patched as well.
    """
    def edit(name, data, extra):
        if name in ("word/styles.xml", "word/document.xml",
                    "word/footnotes.xml"):
            return strip_underline(set_black(data.decode("utf-8"))).encode("utf-8")
    _rewrite(path, edit)


def british_english(path):
    """Mark the text as British English, which is what it is written in.

    pandoc tags every document en-US, so Word underlines each British spelling
    as an error when the file is opened. The journal accepts either usage but
    not a mixture, and the text is British throughout.
    """
    def edit(name, data, extra):
        if name in ("word/styles.xml", "word/settings.xml"):
            xml = data.decode("utf-8")
            xml = re.sub(r'(<w:lang\b[^>]*?\bw:val=")en-US(")', r"\1en-GB\2", xml)
            xml = re.sub(r'(<w:themeFontLang\b[^>]*?\bw:val=")en-US(")',
                         r"\1en-GB\2", xml)
            return xml.encode("utf-8")
    _rewrite(path, edit)


FOOTER_PART = "word/footer1.xml"
FOOTER_RID = "rIdPageFooter"
FOOTER_XML = (
    '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
    '<w:ftr xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/'
    'main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/'
    'relationships">'
    '<w:p><w:pPr><w:spacing w:before="0" w:after="0" w:line="240"'
    ' w:lineRule="auto"/><w:jc w:val="center"/></w:pPr>'
    '<w:r><w:fldChar w:fldCharType="begin"/></w:r>'
    '<w:r><w:instrText xml:space="preserve"> PAGE </w:instrText></w:r>'
    '<w:r><w:fldChar w:fldCharType="separate"/></w:r>'
    '<w:r><w:t>1</w:t></w:r>'
    '<w:r><w:fldChar w:fldCharType="end"/></w:r>'
    '</w:p></w:ftr>')


def add_page_numbers(path):
    """Put a centred page number in the footer of every page.

    Three things have to agree or Word reports the file as damaged: the footer
    part itself, a relationship from the document to it, and a content-type
    entry for it. Inside w:sectPr the footer reference must come first.
    """
    def edit(name, data, extra):
        if name == "word/document.xml":
            doc = data.decode("utf-8")
            if "<w:footerReference" in doc:
                return None
            i = doc.rfind("<w:sectPr")
            if i == -1:
                raise RuntimeError("no section properties in %s" % path)
            j = doc.index(">", i) + 1
            if doc[j - 2] == "/":            # an empty <w:sectPr/>
                doc = (doc[:j - 2] + ">" + '<w:footerReference w:type="default"'
                       ' r:id="%s"/>' % FOOTER_RID + "</w:sectPr>" + doc[j:])
            else:
                doc = (doc[:j] + '<w:footerReference w:type="default" r:id="%s"/>'
                       % FOOTER_RID + doc[j:])
            if "xmlns:r=" not in doc[:doc.index(">", doc.index("<w:document")) + 1]:
                raise RuntimeError("document root does not declare xmlns:r")
            extra[FOOTER_PART] = FOOTER_XML.encode("utf-8")
            return doc.encode("utf-8")
        if name == "word/_rels/document.xml.rels":
            rels = data.decode("utf-8")
            if FOOTER_RID in rels:
                return None
            rel = ('<Relationship Id="%s" Type="http://schemas.openxmlformats.org/'
                   'officeDocument/2006/relationships/footer" Target="footer1.xml"/>'
                   % FOOTER_RID)
            return rels.replace("</Relationships>", rel + "</Relationships>", 1
                                ).encode("utf-8")
        if name == "[Content_Types].xml":
            ct = data.decode("utf-8")
            if "/word/footer1.xml" in ct:
                return None
            ov = ('<Override PartName="/word/footer1.xml" ContentType="application/'
                  'vnd.openxmlformats-officedocument.wordprocessingml.footer+xml"/>')
            return ct.replace("</Types>", ov + "</Types>", 1).encode("utf-8")
    _rewrite(path, edit)


def paper_title():
    """The title, taken from the manuscript itself rather than typed again."""
    path = os.path.join(HERE, "manuscript.md")
    for line in io.open(path, encoding="utf-8"):
        if line.startswith("# "):
            return line[2:].strip()
    raise RuntimeError("no title heading in manuscript.md")


def copy_figures():
    """Put the figures in place before the documents are built.

    The supplement embeds its own figures, so pandoc has to be able to find
    them while it converts; copying afterwards would work only by accident,
    off the previous build."""
    if not os.path.isdir(FIGDIR):
        os.makedirs(FIGDIR)
    missing = []
    for name, src in sorted(FIGURES.items(), key=lambda kv: (len(kv[0]), kv[0])):
        if not os.path.exists(src):
            missing.append((name, src))
            print("  MISSING %-14s <- %s" % (name, os.path.relpath(src, REPO)))
            continue
        shutil.copy2(src, os.path.join(FIGDIR, name))
        print("  OK      %-14s <- %-46s %6.0f KB"
              % (name, os.path.relpath(src, REPO), os.path.getsize(src) / 1024))
    return missing


def main():
    TITLE = paper_title()
    ref_spaced = make_reference_docx(
        os.path.join(HERE, "_reference_spaced.docx"), True)
    ref_plain = make_reference_docx(
        os.path.join(HERE, "_reference_plain.docx"), False)
    print("reference documents: black text, horizontal table rules; double "
          "spacing and line numbers for the manuscript and supplement")
    print("figures:")
    missing = copy_figures()

    for src, dst, spaced in DOCS:
        spath = os.path.join(HERE, src)
        if not os.path.exists(spath):
            print("  SKIP %-30s (no source)" % dst)
            continue
        text = strip_frontmatter(io.open(spath, encoding="utf-8").read())
        args = ["--standalone", "--resource-path=" + FIGDIR,
                "--reference-doc=" + (ref_spaced if spaced else ref_plain)]
        out = os.path.join(PKG, dst)
        pypandoc.convert_text(text, "docx", format="markdown",
                              outputfile=out, extra_args=args)
        clean_metadata(out, TITLE, AUTHORS)
        ruled = rule_tables(out)
        plain_black(out)
        british_english(out)
        note = ""
        if spaced:
            add_page_numbers(out)
            note = "  (double spaced, line and page numbered)"
        if ruled:
            note += "  %d table%s ruled" % (ruled, "" if ruled == 1 else "s")
        print("  OK   %-30s %6.0f KB%s"
              % (dst, os.path.getsize(out) / 1024, note))

    # The reference documents are scaffolding for pandoc and are rebuilt on
    # every run, so they are not left behind in the source folder.
    for scaffold in (ref_spaced, ref_plain):
        if os.path.exists(scaffold):
            os.remove(scaffold)

    if missing:
        print("\n%d figure(s) missing; run the generating script before "
              "submitting:" % len(missing))
        for name, src in missing:
            print("  %s <- %s" % (name, os.path.relpath(src, REPO)))
    else:
        print("\nAll %d figures present." % len(FIGURES))


if __name__ == "__main__":
    main()
