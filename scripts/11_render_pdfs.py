import base64
import re
import subprocess
from pathlib import Path

from markdown_it import MarkdownIt
import pypdfium2 as pdfium

BASE = Path(r"C:\forschung")
CHROME = r"C:\Program Files\Google\Chrome\Application\chrome.exe"
TMP_HTML = BASE / "data" / "v3" / "pdf_build"
PREVIEW_DIR = TMP_HTML / "previews"
TMP_HTML.mkdir(parents=True, exist_ok=True)
PREVIEW_DIR.mkdir(parents=True, exist_ok=True)

CSS_COMMON = """
@page {
    size: A4 portrait;
    margin: 15mm 14mm 16mm 14mm;
    @bottom-right {
        content: "Seite " counter(page) " / " counter(pages);
        font-family: "Segoe UI", Arial, sans-serif;
        font-size: 7.5pt;
        color: #64748b;
    }
    @bottom-left {
        content: "AlphaFold Kinome x ME/CFS (Charite-Fassung v3) — Praeklinische Hypothesenanalyse";
        font-family: "Segoe UI", Arial, sans-serif;
        font-size: 7.5pt;
        color: #64748b;
    }
}
@page wide {
    size: A4 landscape;
    margin: 12mm 12mm 14mm 12mm;
    @bottom-right {
        content: "Seite " counter(page) " / " counter(pages);
        font-family: "Segoe UI", Arial, sans-serif;
        font-size: 7.5pt;
        color: #64748b;
    }
    @bottom-left {
        content: "AlphaFold Kinome x ME/CFS (Charite-Fassung v3) — Querformat-Datentabelle";
        font-family: "Segoe UI", Arial, sans-serif;
        font-size: 7.5pt;
        color: #64748b;
    }
}
* { box-sizing: border-box; }
body {
    font-family: "Segoe UI", -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 9.1pt;
    line-height: 1.45;
    color: #1e293b;
    margin: 0;
    padding: 0;
}
h1 {
    font-size: 16pt;
    line-height: 1.22;
    color: #0f172a;
    border-bottom: 2.2px solid #0b4f6c;
    padding-bottom: 6px;
    margin-top: 0;
    margin-bottom: 10px;
}
h2 {
    font-size: 12pt;
    color: #0b4f6c;
    border-bottom: 1px solid #cbd5e1;
    padding-bottom: 3px;
    margin-top: 15px;
    margin-bottom: 7px;
    page-break-after: avoid;
    break-after: avoid;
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
p { margin: 0 0 6px 0; text-align: left; }
ul, ol { margin: 2px 0 7px 0; padding-left: 18px; }
li { margin-bottom: 3px; }
li > ul, li > ol { margin-top: 3px; margin-bottom: 3px; }
hr { border: none; border-top: 1px solid #cbd5e1; margin: 11px 0; }
a { color: #0369a1; text-decoration: none; word-break: break-word; }
code {
    font-family: Consolas, "Courier New", monospace;
    font-size: 8.0pt;
    background: #f1f5f9;
    padding: 0.5px 3px;
    border-radius: 3px;
    color: #0f172a;
}
pre {
    background: #f8fafc;
    border: 1px solid #e2e8f0;
    border-radius: 4px;
    padding: 8px 10px;
    font-size: 7.8pt;
    overflow-x: hidden;
    white-space: pre-wrap;
    word-break: break-word;
}
pre code { background: transparent; padding: 0; }

blockquote {
    margin: 7px 0 9px 0;
    padding: 8px 11px;
    border-left: 3.5px solid #0b4f6c;
    background: #f0f9ff;
    border-radius: 0 4px 4px 0;
    font-size: 8.6pt;
}
blockquote.alert-important {
    border-left-color: #b91c1c;
    background: #fef2f2;
}
blockquote.alert-warning {
    border-left-color: #b45309;
    background: #fffbeb;
}
blockquote.alert-note, blockquote.alert-tip {
    border-left-color: #0369a1;
    background: #f0f9ff;
}
blockquote p:last-child { margin-bottom: 0; }

table {
    width: 100%;
    border-collapse: collapse;
    margin: 7px 0 10px 0;
    font-size: 7.7pt;
    line-height: 1.32;
    table-layout: auto;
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
th code {
    background: rgba(255, 255, 255, 0.18);
    color: #ffffff;
    font-size: 7.3pt;
}
tbody tr:nth-child(even) { background: #f8fafc; }

.wide-section {
    page: wide;
}
.wide-section h3 {
    margin-top: 0;
}
.wide-section table {
    font-size: 7.1pt;
    line-height: 1.28;
}
.wide-section th, .wide-section td {
    padding: 3px 4px;
}

.figure-block {
    page-break-inside: avoid;
    break-inside: avoid;
    margin: 9px 0 11px 0;
    text-align: center;
    border: 0.8px solid #e2e8f0;
    border-radius: 4px;
    padding: 6px;
    background: #ffffff;
}
.figure-block img {
    max-width: 92%;
    max-height: 135mm;
    height: auto;
    display: block;
    margin: 0 auto;
}
.figure-block + p {
    font-size: 7.8pt;
    line-height: 1.32;
    color: #475569;
    margin-top: -4px;
    margin-bottom: 8px;
}
.figure-caption {
    font-size: 7.8pt;
    color: #475569;
    margin-top: 5px;
    text-align: left;
}

body.door-opener {
    font-size: 8.3pt;
    line-height: 1.35;
}
body.door-opener h1 { font-size: 14pt; margin-bottom: 6px; }
body.door-opener h2 { font-size: 10.5pt; margin-top: 9px; margin-bottom: 5px; }
body.door-opener table { font-size: 7.3pt; }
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
                f'<div class="figure-caption">{alt}</div>'
                f'</div>'
            )
        return m.group(0)

    # markdown-it outputs <p><img src="..." alt="..."></p>
    html = re.sub(r'<p><img\s+src="([^"]+)"\s+alt="([^"]*)"\s*/?></p>', repl, html)
    return html


def style_github_alerts(html: str, lang: str = "de") -> str:
    def repl(m: re.Match) -> str:
        kind = m.group(1).lower()
        label_map = (
            {"important": "Important", "warning": "Warning", "note": "Note", "tip": "Tip"}
            if lang == "en"
            else {"important": "Wichtiger Hinweis", "warning": "Warnhinweis", "note": "Hinweis", "tip": "Praxishinweis"}
        )
        lbl = label_map.get(kind, kind.upper())
        return f'<blockquote class="alert-{kind}">\n<p><strong>{lbl}:</strong> '

    html = re.sub(
        r'<blockquote>\s*<p>\[!(IMPORTANT|WARNING|NOTE|TIP)\]\s*(?:<br\s*/?>|\n)?\s*',
        repl,
        html,
        flags=re.IGNORECASE,
    )
    return html


def wrap_wide_tables_with_headings(html: str) -> str:
    """Wrap wide tables (>= 7 columns) together with an immediately preceding <h3>/<h4> (+ at most one intro <p>) so no heading is orphaned."""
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


def render_md_to_pdf(md_path: Path, pdf_path: Path, body_class: str = "", landscape_wide: bool = True, lang: str = "de") -> int:
    md_text = md_path.read_text(encoding="utf-8")
    md = MarkdownIt("commonmark", {"html": True, "typographer": True}).enable(["table", "strikethrough"])
    html_body = md.render(md_text)
    html_body = style_github_alerts(html_body, lang=lang)
    html_body = embed_images_as_data_uri(html_body, md_path.parent)
    if landscape_wide:
        html_body = wrap_wide_tables_with_headings(html_body)

    css = CSS_COMMON
    if lang == "en":
        css = css.replace('content: "Seite " counter(page) " / " counter(pages);', 'content: "Page " counter(page) " / " counter(pages);')
        css = css.replace("Praeklinische Hypothesenanalyse", "Preclinical Hypothesis Audit (v3)")
        css = css.replace("Querformat-Datentabelle", "Landscape Data Table")
        css = css.replace("Charite-Fassung v3", "v3")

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

    html_file = TMP_HTML / f"{md_path.stem}.html"
    html_file.write_text(full_html, encoding="utf-8")

    cmd = [
        CHROME,
        "--headless=new",
        "--disable-gpu",
        "--no-sandbox",
        "--run-all-compositor-stages-before-draw",
        "--virtual-time-budget=5000",
        "--no-pdf-header-footer",
        f"--print-to-pdf={pdf_path}",
        html_file.as_uri(),
    ]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0 or not pdf_path.exists():
        raise RuntimeError(f"Chrome PDF failed for {md_path.name}: {p.stderr}")

    # Clean old previews for this stem
    stem = pdf_path.stem
    for old in PREVIEW_DIR.glob(f"{stem}_p*.png"):
        old.unlink()

    doc = pdfium.PdfDocument(str(pdf_path))
    n_pages = len(doc)
    sample_pages = list(range(n_pages)) if n_pages <= 4 else sorted(set([0, 4, 7, 8, 9, 13, 14, n_pages - 1]))
    for idx in sample_pages:
        if 0 <= idx < n_pages:
            page = doc[idx]
            bm = page.render(scale=1.5)
            bm.to_pil().save(PREVIEW_DIR / f"{stem}_p{idx+1:02d}.png")
    doc.close()
    print(f"RENDERED: {pdf_path.name} ({n_pages} pages, {pdf_path.stat().st_size:,} bytes)")
    return n_pages


if __name__ == "__main__":
    n1 = render_md_to_pdf(
        BASE / "Charite_DoorOpener_ExecutiveSummary_DE.md",
        BASE / "Charite_DoorOpener_ExecutiveSummary_DE.pdf",
        body_class="door-opener",
        landscape_wide=False,
    )
    n2 = render_md_to_pdf(
        BASE / "Charite_MECFS_AlphaFold_Kinome_Whitepaper_v3_DE.md",
        BASE / "Charite_MECFS_AlphaFold_Kinome_Whitepaper_v3_DE.pdf",
        body_class="whitepaper",
        landscape_wide=True,
    )
    n3 = render_md_to_pdf(
        BASE / "MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_EN.md",
        BASE / "MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_EN.pdf",
        body_class="door-opener",
        landscape_wide=False,
        lang="en",
    )
    print(f"DONE: DoorOpener={n1} pages, Whitepaper={n2} pages, EnglishSummary={n3} pages")
