"""Typeset the preprint with headless Chrome and render every page for inspection."""
from pathlib import Path
from itertools import count
import json
import os
import re
import shutil
import subprocess
import tempfile

import pymupdf as fitz
import markdown

ROOT = Path(__file__).resolve().parent
STEM = "CRAF_14_3_3_Molecular_Glue_Preprint"
CACHE = ROOT / ".cache"
PAGES = CACHE / "pdf_pages"

CSS = """
@page { size: letter; margin: .70in .82in .76in;
  @top-left { content:'STRUCTURAL BIOLOGY   /   RESEARCH PREPRINT'; font: bold 7pt Arial; color:#526571; }
  @top-right { content:'BAILEY'; font: bold 7pt Arial; color:#526571; }
  @bottom-left { content:'14-3-3 / C-RAF'; font: 7pt Arial; color:#526571; }
  @bottom-right { content:counter(page); font: bold 8pt Arial; color:#34505c; }
}
* { box-sizing:border-box; }
html { -webkit-print-color-adjust:exact; print-color-adjust:exact; }
body { margin:0; color:#202b30; font:10.1pt/1.34 Georgia,serif; }
h1,h2,h3 { font-family:Arial,sans-serif; color:#193d4e; break-after:avoid; }
h1 { font-size:24.5pt; line-height:1.09; margin:0 0 8pt; letter-spacing:-.65pt; }
h2 { font-size:14.8pt; margin:14pt 0 5pt; }
h3 { font-size:11.3pt; margin:11pt 0 4pt; }
p { margin:0 0 6.3pt; orphans:2; widows:2; }
h1+p { color:#365f71; font:12pt/1.25 Arial,sans-serif; margin:0 0 8pt; }
h1+p+p { font:9pt/1.35 Arial,sans-serif; margin:0 0 12pt; }
a { color:#1b5269; text-decoration:none; overflow-wrap:anywhere; }
figure { margin:6pt 0 8pt; break-inside:avoid; }
figure img { display:block; width:100%; }
figcaption { font:8.6pt/1.25 Arial,sans-serif; margin:4pt 0; }
.tablelabel { font:bold 9pt/1.27 Arial,sans-serif; break-after:avoid; margin-top:6pt; }
table { width:100%; border-collapse:collapse; margin:2pt 0 8pt;
        font:8pt/1.23 Arial,sans-serif; font-variant-numeric:tabular-nums; }
thead { display:table-header-group; }
th,td { padding:3.1pt 3pt; text-align:left; border-bottom:.4pt solid #bfcbd0; vertical-align:top;}
th { background:#e2ebee; color:#183b4a; font-weight:bold; }
tr { break-inside:avoid; }
tbody tr:nth-child(even) { background:#f5f8f9; }
.t3 { font-size:7.45pt; }
.t5 { font-size:7.0pt; table-layout:fixed; break-inside:avoid; }
.t5 td,.t5 th { overflow-wrap:normal; padding:3.0pt 2.0pt; }
.t5 th:first-child { width:13.5%; } .t5 th:nth-child(2) { width:6.5%; }
.t5 th:nth-child(3) { width:35.5%; } .t5 th:nth-child(4) { width:7.5%; }
.t5 th:nth-child(5) { width:8.0%; } .t5 th:nth-child(6) { width:6.5%; }
.t5 th:nth-child(7) { width:8.0%; } .t5 th:nth-child(8) { width:5.5%; }
.t5 th:nth-child(9) { width:9.0%; }
.t5 td:nth-child(3) { font:6.8pt/1.22 Menlo,monospace; overflow-wrap:normal; word-break:normal; }
code { font:9pt Menlo,monospace; overflow-wrap:anywhere; }
ol { padding-left:17pt; font:8.8pt/1.36 Georgia,serif; }
li { margin-bottom:5pt; break-inside:avoid; }
"""


def browser():
    candidates = [os.environ.get("CHROME_BIN"), *(shutil.which(x) for x in
                  ["google-chrome","chromium","chromium-browser","chrome"]),
                  "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"]
    for path in candidates:
        if path and Path(path).is_file():
            return path
    raise RuntimeError("Set CHROME_BIN to the Chrome or Chromium executable")


def _wrap_smiles_cell(match):
    s = match.group(1)
    # Insert <wbr> strictly AFTER closing parentheses or before intact functional groups
    # so lines stay well inside the SMILES column and never split (=O), C#N, c2, c1, Br, or Cl.
    wrapped = re.sub(r"(\))", r"\1<wbr>", s)
    wrapped = wrapped.replace("S(=O)<wbr>(=O)<wbr>", "S(=O)(=O)<wbr>")
    wrapped = re.sub(r"(?<!\()S\(=O\)\(=O\)", r"<wbr>S(=O)(=O)", wrapped)
    wrapped = re.sub(r"(\(S\(=O\)\(=O\))", r"<wbr>\1", wrapped)
    wrapped = re.sub(r"(<wbr>)+", "<wbr>", wrapped)
    wrapped = re.sub(r"^<wbr>|<wbr>$", "", wrapped)
    return f"<td>{wrapped}</td>"


def _format_t5_smiles(html):
    m = re.search(r'<table class="t5">.*?</table>', html, flags=re.S)
    if not m:
        return html
    t5 = m.group(0)
    def repl_row(rm):
        row = rm.group(0)
        tds = list(re.finditer(r"<td>(.*?)</td>", row, flags=re.S))
        if len(tds) >= 3:
            td3 = tds[2]
            row = row[:td3.start()] + _wrap_smiles_cell(td3) + row[td3.end():]
        return row
    t5_new = re.sub(r"<tr>.*?</tr>", repl_row, t5, flags=re.S)
    return html[:m.start()] + t5_new + html[m.end():]


def main():
    CACHE.mkdir(exist_ok=True)
    PAGES.mkdir(exist_ok=True)
    doc=markdown.markdown((ROOT/(STEM+".md")).read_text(),extensions=["tables","sane_lists"])
    table_index=count(1)
    doc=re.sub(r"<table>",lambda _: f'<table class="t{next(table_index)}">',doc)
    doc=_format_t5_smiles(doc)
    doc=re.sub(r'<p><strong>(Table \d\..*?)</strong></p>',r'<p class="tablelabel">\1</p>',doc)
    doc=re.sub(r'<p>(<img[^>]+>)</p>\s*<p><em>(Figure \d\..*?)</em></p>',
               r'<figure>\1<figcaption>\2</figcaption></figure>',doc,flags=re.S)
    out=ROOT/(STEM+".pdf")
    source=CACHE/"preprint.html"
    source.write_text('<!doctype html><meta charset="utf-8"><title>'+STEM+
                      '</title><base href="'+ROOT.as_uri()+'/"><style>'+CSS+'</style>'+doc)
    with tempfile.TemporaryDirectory(dir=CACHE) as profile:
        subprocess.run([browser(),"--headless","--no-first-run","--disable-extensions",
                        "--no-pdf-header-footer","--allow-file-access-from-files",
                        f"--user-data-dir={profile}",f"--print-to-pdf={out}",source.as_uri()],
                       check=True,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE,timeout=120)
    with fitz.open(out) as pdf:
        pdf.set_metadata({**pdf.metadata, "title": "What the crystal structures resolve at the 14-3-3/C-RAF molecular-glue interface",
                          "author": "Jacob M. Bailey", "subject": "Retrospective computational research preprint"})
        pdf.saveIncr()
        report=[]
        for i,page in enumerate(pdf,1):
            page.get_pixmap(matrix=fitz.Matrix(1.45,1.45),alpha=False).save(PAGES/f"page_{i:02d}.png")
            spans=[s for b in page.get_text("dict")["blocks"] if "lines" in b for l in b["lines"] for s in l["spans"]]
            content=[s for s in spans if 40<s["bbox"][1]<740]
            rectangles=[s["bbox"] for s in content]+[b["bbox"] for b in page.get_text("dict")["blocks"] if b["type"]==1]
            bad=[s["text"] for s in spans if "�" in s["text"] or s["bbox"][0]<0 or s["bbox"][2]>page.rect.width+.1]
            missing=sum(1 for run in page.get_texttrace() for u,gid,_,_ in run["chars"] if gid==0 and not chr(u).isspace())
            if bad or missing:
                raise ValueError(f"Page {i}: bad spans {bad}, missing glyphs {missing}")
            report.append({"page":i,"content_bottom_pt":round(max(r[3] for r in rectangles),1),
                           "min_content_font_pt":round(min(s["size"] for s in content),2),"word_count":len(page.get_text("words"))})
        for old in PAGES.glob("page_*.png"):
            if int(old.stem.split("_")[-1])>len(pdf): old.unlink()
        (CACHE/"pdf_layout.json").write_text(json.dumps(report,indent=2))
        print(f"{len(pdf)} pages rendered; page checks in {PAGES.parent.name}/pdf_layout.json")


if __name__=="__main__":
    main()
