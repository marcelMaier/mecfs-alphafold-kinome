"""
Render ME/CFS v4.0 Technical Monographs & Plain-Language Guides (DE & EN) to Publication PDFs.

Uses markdown-it-py + headless Chrome (@page CSS with neutral DE/EN footers and automatic
landscape orientation for wide data tables >= 7 columns) + pypdfium2 PNG preview generation
for mandatory visual inspection.

License: MIT (script). Generated documents licensed under CC BY-NC 4.0 (+ AlphaGenome Terms Addendum).
"""

from __future__ import annotations

import base64
from pathlib import Path
import re
import subprocess
import sys

from markdown_it import MarkdownIt
import pypdfium2 as pdfium

REPO_ROOT = Path(__file__).resolve().parent.parent
CHROME = r"C:\Program Files\Google\Chrome\Application\chrome.exe"
BUILD_DIR = Path(r"C:\forschung\data\v4\pdf_build")
PREVIEW_DIR = BUILD_DIR / "previews"

CSS_TEMPLATE = """
@page {
    size: A4 portrait;
    margin: 15mm 14mm 17mm 14mm;
    @bottom-right {
        content: "__PAGE_LABEL__ " counter(page) " / " counter(pages);
        font-family: "Segoe UI", Arial, sans-serif;
        font-size: 7.5pt;
        color: #64748b;
    }
    @bottom-left {
        content: "__FOOTER_LEFT__";
        font-family: "Segoe UI", Arial, sans-serif;
        font-size: 7.5pt;
        color: #64748b;
    }
}
@page wide {
    size: A4 landscape;
    margin: 12mm 12mm 15mm 12mm;
    @bottom-right {
        content: "__PAGE_LABEL__ " counter(page) " / " counter(pages);
        font-family: "Segoe UI", Arial, sans-serif;
        font-size: 7.5pt;
        color: #64748b;
    }
    @bottom-left {
        content: "__FOOTER_WIDE__";
        font-family: "Segoe UI", Arial, sans-serif;
        font-size: 7.5pt;
        color: #64748b;
    }
}
* { box-sizing: border-box; }
body {
    font-family: "Segoe UI", -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 9.1pt;
    line-height: 1.46;
    color: #1e293b;
    margin: 0;
    padding: 0;
}
body.plain-guide {
    font-size: 9.8pt;
    line-height: 1.54;
    color: #1e293b;
}
h1 {
    font-size: 16.5pt;
    line-height: 1.22;
    color: #0f172a;
    border-bottom: 2.5px solid #0b4f6c;
    padding-bottom: 7px;
    margin-top: 0;
    margin-bottom: 10px;
}
body.plain-guide h1 {
    font-size: 17.5pt;
    border-bottom-color: #0f766e;
    color: #0f172a;
}
h2 {
    font-size: 12.2pt;
    color: #0b4f6c;
    border-bottom: 1px solid #cbd5e1;
    padding-bottom: 3px;
    margin-top: 15px;
    margin-bottom: 7px;
    page-break-after: avoid;
    break-after: avoid;
}
body.plain-guide h2 {
    font-size: 12.8pt;
    color: #0f766e;
    border-bottom-color: #99f6e4;
}
h3 {
    font-size: 10.2pt;
    color: #1e3a5f;
    margin-top: 11px;
    margin-bottom: 5px;
    page-break-after: avoid;
    break-after: avoid;
}
h4 {
    font-size: 9.4pt;
    color: #334155;
    margin-top: 9px;
    margin-bottom: 4px;
    page-break-after: avoid;
    break-after: avoid;
}
p { margin: 0 0 6.5px 0; text-align: left; }
ul, ol { margin: 2px 0 8px 0; padding-left: 19px; }
li { margin-bottom: 3.5px; }
hr { border: none; border-top: 1px solid #cbd5e1; margin: 11px 0; }
a { color: #0369a1; text-decoration: underline; word-break: break-word; }
code {
    font-family: Consolas, "Courier New", monospace;
    font-size: 7.9pt;
    background: #f1f5f9;
    padding: 0.5px 3px;
    border-radius: 3px;
    color: #0f172a;
}
blockquote {
    margin: 7px 0 10px 0;
    padding: 8px 12px;
    border-left: 3.8px solid #0b4f6c;
    background: #f0f9ff;
    border-radius: 0 5px 5px 0;
    font-size: 8.7pt;
    page-break-inside: avoid;
    break-inside: avoid;
}
body.plain-guide blockquote {
    font-size: 9.2pt;
    border-left-color: #0f766e;
    background: #f0fdfa;
}
blockquote.alert-important, body.plain-guide blockquote.alert-important {
    border-left-color: #b91c1c;
    background: #fef2f2;
}
blockquote.alert-warning, body.plain-guide blockquote.alert-warning {
    border-left-color: #b45309;
    background: #fffbeb;
}
blockquote.alert-note, blockquote.alert-tip, body.plain-guide blockquote.alert-note {
    border-left-color: #0369a1;
    background: #f0f9ff;
}
body.plain-guide blockquote.alert-tip {
    border-left-color: #0f766e;
    background: #f0fdfa;
}
blockquote p:last-child { margin-bottom: 0; }

table {
    width: 100%;
    border-collapse: collapse;
    margin: 7px 0 11px 0;
    font-size: 7.6pt;
    line-height: 1.32;
    table-layout: auto;
}
body.plain-guide table {
    font-size: 8.4pt;
    line-height: 1.38;
}
thead { display: table-header-group; }
tr { page-break-inside: avoid; break-inside: avoid; }
th, td {
    border: 0.6px solid #cbd5e1;
    padding: 4px 5px;
    vertical-align: top;
    overflow-wrap: break-word;
    word-break: normal;
}
th {
    background: #0b4f6c;
    color: #ffffff;
    font-weight: 600;
    text-align: left;
}
body.plain-guide th {
    background: #0f766e;
}
th code {
    background: rgba(255, 255, 255, 0.18);
    color: #ffffff;
    font-size: 7.2pt;
}
tbody tr:nth-child(even) { background: #f8fafc; }

.wide-section { page: wide; }
.wide-section h3 { margin-top: 0; }
.wide-section table { font-size: 7.0pt; line-height: 1.26; }
.wide-section th, .wide-section td { padding: 3px 4px; }

.figure-block {
    page-break-inside: avoid;
    break-inside: avoid;
    margin: 9px 0 11px 0;
    text-align: center;
    border: 0.8px solid #e2e8f0;
    border-radius: 5px;
    padding: 6px;
    background: #ffffff;
}
.figure-block img {
    max-width: 97%;
    max-height: 148mm;
    height: auto;
    display: block;
    margin: 0 auto;
}
.figure-caption {
    font-size: 7.9pt;
    color: #475569;
    margin-top: 5px;
    text-align: left;
}
"""


def embed_images_as_data_uri(html: str, base_dir: Path) -> str:
    def repl(m: re.Match) -> str:
        src = m.group(1)
        alt = m.group(2)
        p = (base_dir / src).resolve()
        if p.exists() and p.suffix.lower() in (".png", ".jpg", ".jpeg"):
            b64 = base64.b64encode(p.read_bytes()).decode("ascii")
            mime = "image/png" if p.suffix.lower() == ".png" else "image/jpeg"
            return (
                f'<div class="figure-block">'
                f'<img src="data:{mime};base64,{b64}" alt="{alt}" />'
                f'<div class="figure-caption"><strong>{alt}</strong></div>'
                f"</div>"
            )
        return m.group(0)

    return re.sub(r'<p><img\s+src="([^"]+)"\s+alt="([^"]*)"\s*/?></p>', repl, html)


def style_github_alerts(html: str, lang: str = "en") -> str:
    def repl(m: re.Match) -> str:
        kind = m.group(1).lower()
        label_map = (
            {"important": "Important", "warning": "Warning", "note": "Note", "tip": "Takeaway"}
            if lang == "en"
            else {"important": "Wichtiger Hinweis", "warning": "Warnhinweis", "note": "Hinweis", "tip": "Kurz zusammengefasst"}
        )
        lbl = label_map.get(kind, kind.upper())
        return f'<blockquote class="alert-{kind}">\n<p><strong>{lbl}:</strong> '

    return re.sub(
        r"<blockquote>\s*<p>\[!(IMPORTANT|WARNING|NOTE|TIP)\]\s*(?:<br\s*/?>|\n)?\s*",
        repl,
        html,
        flags=re.IGNORECASE,
    )


def wrap_wide_tables_with_headings(html: str) -> str:
    pattern = re.compile(
        r'((?:<h[34][^>]*>(?:(?!</h[34]>).)*</h[34]>\s*(?:<p>(?:(?!</p>).)*</p>\s*)?)?)(<table>(?:(?!</table>).)*</table>)',
        flags=re.S,
    )

    def repl(m: re.Match) -> str:
        lead = m.group(1)
        tbl = m.group(2)
        thead_m = re.search(r"<thead>(.*?)</thead>", tbl, flags=re.S)
        if thead_m:
            ncols = len(re.findall(r"<th\b", thead_m.group(1)))
            if ncols >= 7:
                return f'<div class="wide-section">\n{lead}{tbl}\n</div>'
        return m.group(0)

    return pattern.sub(repl, html)


def render_md_to_pdf(
    md_path: Path,
    pdf_path: Path,
    *,
    lang: str,
    body_class: str,
    footer_left: str,
    footer_wide: str,
    landscape_wide: bool = True,
) -> int:
    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    PREVIEW_DIR.mkdir(parents=True, exist_ok=True)

    md_text = md_path.read_text(encoding="utf-8")
    md = MarkdownIt("commonmark", {"html": True, "typographer": True}).enable(["table", "strikethrough"])
    html_body = md.render(md_text)
    html_body = style_github_alerts(html_body, lang=lang)
    html_body = embed_images_as_data_uri(html_body, md_path.parent)
    if landscape_wide:
        html_body = wrap_wide_tables_with_headings(html_body)

    page_lbl = "Page" if lang == "en" else "Seite"
    css = (
        CSS_TEMPLATE.replace("__PAGE_LABEL__", page_lbl)
        .replace("__FOOTER_LEFT__", footer_left)
        .replace("__FOOTER_WIDE__", footer_wide)
    )

    full_html = f"""<!DOCTYPE html>
<html lang="{lang}">
<head>
<meta charset="utf-8" />
<title>{md_path.stem}</title>
<style>{css}</style>
</head>
<body class="{body_class}">
{html_body}
</body>
</html>"""

    html_file = BUILD_DIR / f"{md_path.stem}.html"
    html_file.write_text(full_html, encoding="utf-8")

    cmd = [
        CHROME,
        "--headless=new",
        "--disable-gpu",
        "--no-sandbox",
        "--run-all-compositor-stages-before-draw",
        "--virtual-time-budget=6000",
        "--no-pdf-header-footer",
        f"--print-to-pdf={pdf_path}",
        html_file.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not pdf_path.exists():
        raise RuntimeError(f"Chrome PDF failed for {md_path.name}: {res.stderr}")

    stem = pdf_path.stem
    for old in PREVIEW_DIR.glob(f"{stem}_p*.png"):
        old.unlink()

    doc = pdfium.PdfDocument(str(pdf_path))
    n_pages = len(doc)
    sample_pages = sorted({0, 1, n_pages // 3, (2 * n_pages) // 3, max(0, n_pages - 2), n_pages - 1})
    for idx in sample_pages:
        if 0 <= idx < n_pages:
            bm = doc[idx].render(scale=1.5)
            bm.to_pil().save(PREVIEW_DIR / f"{stem}_p{idx + 1:02d}.png")
    doc.close()
    print(f"RENDERED: {pdf_path.name} ({n_pages} pages, {pdf_path.stat().st_size:,} bytes; previews={len(sample_pages)})")
    return n_pages


def main() -> int:
    jobs = [
        (
            REPO_ROOT / "docs" / "MECFS_v4_MultiModal_RootCause_Endotypes_DrugDesign_EN.md",
            REPO_ROOT / "docs" / "MECFS_v4_MultiModal_RootCause_Endotypes_DrugDesign_EN.pdf",
            "en",
            "whitepaper",
            "ME/CFS Open-Science Multi-Modal Audit v4.0 — Preclinical Research Only (Not Medical Advice)",
            "ME/CFS Open-Science Multi-Modal Audit v4.0 — Landscape Data Table",
            True,
        ),
        (
            REPO_ROOT / "docs" / "MECFS_v4_MultiModal_Ursachen_Endotypen_Wirkstoffdesign_DE.md",
            REPO_ROOT / "docs" / "MECFS_v4_MultiModal_Ursachen_Endotypen_Wirkstoffdesign_DE.pdf",
            "de",
            "whitepaper",
            "ME/CFS Open-Science Multi-Modale Forschungsanalyse v4.0 — Nur praeklinische Forschung (keine Arztberatung)",
            "ME/CFS Open-Science Multi-Modale Forschungsanalyse v4.0 — Querformat-Datentabelle",
            True,
        ),
        (
            REPO_ROOT / "docs" / "plain-language" / "MECFS_Forschung_Einfach_Erklaert_DE.md",
            REPO_ROOT / "docs" / "plain-language" / "MECFS_Forschung_Einfach_Erklaert_DE.pdf",
            "de",
            "plain-guide",
            "ME/CFS-Forschung einfach erklaert (v4.0) — Gemeinfreie Wissenschaftsinformation, keine medizinische Beratung",
            "ME/CFS-Forschung einfach erklaert (v4.0) — Uebersichtstabelle",
            False,
        ),
        (
            REPO_ROOT / "docs" / "plain-language" / "MECFS_Research_Plain_Language_Guide_EN.md",
            REPO_ROOT / "docs" / "plain-language" / "MECFS_Research_Plain_Language_Guide_EN.pdf",
            "en",
            "plain-guide",
            "ME/CFS Research Explained in Plain Language (v4.0) — Open-Science Summary, Not Medical Advice",
            "ME/CFS Research Explained in Plain Language (v4.0) — Summary Table",
            False,
        ),
    ]
    for md_p, pdf_p, lang, cls, fl, fw, lw in jobs:
        if not md_p.exists():
            print(f"SKIP (not written yet): {md_p}")
            continue
        render_md_to_pdf(
            md_p,
            pdf_p,
            lang=lang,
            body_class=cls,
            footer_left=fl,
            footer_wide=fw,
            landscape_wide=lw,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
