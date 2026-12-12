"""
Render ME/CFS v6.0 Technical Monographs & Updated Plain-Language Guides (DE & EN) to Publication PDFs.

Uses markdown-it-py + headless Chrome (@page CSS with neutral DE/EN footers and automatic
landscape orientation for wide data tables >= 7 columns) + pypdfium2 PNG preview generation
for mandatory visual inspection.

License: MIT (script). Generated documents licensed under CC BY-NC 4.0 (+ upstream terms).
"""

from __future__ import annotations

import argparse
import base64
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pypdfium2 as pdfium
from markdown_it import MarkdownIt

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_BUILD_DIR = REPO_ROOT / "pdf_build_v6"


def find_chrome_binary(override: str | None = None) -> str:
    """Locate Chrome/Chromium across Windows, macOS, and Linux."""
    candidates = [
        override,
        os.environ.get("CHROME_PATH"),
        "google-chrome",
        "chromium",
        "chromium-browser",
        "chrome",
        r"C:\Program Files\Google\Chrome\Application\chrome.exe",
        r"C:\Program Files (x86)\Google\Chrome\Application\chrome.exe",
        "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    ]
    for raw in candidates:
        cand = (raw or "").strip()
        if not cand:
            continue
        p = Path(cand)
        if p.is_file():
            return str(p)
        found = shutil.which(cand)
        if found and Path(found).is_file():
            return found
    raise FileNotFoundError(
        "Chrome/Chromium binary not found. Pass --chrome /path/to/chrome or set CHROME_PATH."
    )


CSS_TEMPLATE = """
@page {
    size: A4 portrait;
    margin: 13.5mm 13.5mm 16mm 13.5mm;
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
    margin: 10mm 11mm 13mm 11mm;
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
    font-size: 8.65pt;
    line-height: 1.40;
    color: #1e293b;
    margin: 0;
    padding: 0;
}
body.plain-guide { font-size: 9.15pt; line-height: 1.43; }
h1 {
    font-size: 15.8pt;
    line-height: 1.22;
    color: #0f172a;
    border-bottom: 2.5px solid #0b4f6c;
    padding-bottom: 7px;
    margin-top: 0;
    margin-bottom: 10px;
}
body.plain-guide h1 { font-size: 16.8pt; border-bottom-color: #0f766e; }
h2 {
    font-size: 11.9pt;
    color: #0b4f6c;
    border-bottom: 1px solid #cbd5e1;
    padding-bottom: 3px;
    margin-top: 14px;
    margin-bottom: 7px;
    page-break-after: avoid;
    break-after: avoid;
}
body.plain-guide h2 { font-size: 12.4pt; color: #0f766e; border-bottom-color: #99f6e4; }
h3 {
    font-size: 10.0pt;
    color: #1e3a5f;
    margin-top: 10px;
    margin-bottom: 5px;
    page-break-after: avoid;
    break-after: avoid;
}
p { margin: 0 0 6.5px 0; text-align: left; }
ul, ol { margin: 2px 0 8px 0; padding-left: 19px; }
li { margin-bottom: 3.5px; }
hr { border: none; border-top: 1px solid #cbd5e1; margin: 8px 0; }
a { color: #0369a1; text-decoration: underline; word-break: break-word; }
code {
    font-family: Consolas, "Courier New", monospace;
    font-size: 7.75pt;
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
    font-size: 8.55pt;
    page-break-inside: avoid;
    break-inside: avoid;
}
body.plain-guide blockquote { font-size: 9.0pt; border-left-color: #0f766e; background: #f0fdfa; }
blockquote.alert-important, body.plain-guide blockquote.alert-important { border-left-color: #b91c1c; background: #fef2f2; }
blockquote.alert-warning, body.plain-guide blockquote.alert-warning { border-left-color: #b45309; background: #fffbeb; }
blockquote.alert-tip, body.plain-guide blockquote.alert-tip { border-left-color: #0f766e; background: #f0fdfa; }
blockquote p:last-child { margin-bottom: 0; }

table {
    width: 100%;
    border-collapse: collapse;
    margin: 7px 0 11px 0;
    font-size: 7.4pt;
    line-height: 1.30;
    table-layout: auto;
}
body.plain-guide table { font-size: 7.95pt; line-height: 1.32; }
thead { display: table-header-group; }
tr { page-break-inside: avoid; break-inside: avoid; }
th, td {
    border: 0.6px solid #cbd5e1;
    padding: 3.8px 5px;
    vertical-align: top;
    overflow-wrap: break-word;
    word-break: normal;
}
th { background: #0b4f6c; color: #ffffff; font-weight: 600; text-align: left; }
body.plain-guide th { background: #0f766e; }
th code { background: rgba(255, 255, 255, 0.18); color: #ffffff; font-size: 7.0pt; }
tbody tr:nth-child(even) { background: #f8fafc; }

.wide-section { page: wide; }
.wide-section + .wide-section { break-before: page; page-break-before: always; }
.wide-section h2, .wide-section h3 { margin-top: 0; margin-bottom: 4px; }
.wide-section p { margin-bottom: 4px; font-size: 8.2pt; line-height: 1.32; }
.wide-section table { font-size: 6.35pt; line-height: 1.18; margin: 4px 0 6px 0; }
.wide-section th, .wide-section td { padding: 2.2px 3.6px; }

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
    max-height: 106mm;
    height: auto;
    display: block;
    margin: 0 auto;
}
.figure-block.figure-large img {
    max-width: 99%;
    max-height: 165mm;
}
.section-break { break-before: page; page-break-before: always; }
body.plain-guide .figure-block img { max-height: 108mm; }
.figure-caption { font-size: 7.85pt; color: #475569; margin-top: 5px; text-align: left; }
"""


def embed_images_as_data_uri(html: str, base_dir: Path) -> str:
    def repl(m: re.Match) -> str:
        src = m.group(1)
        alt = m.group(2)
        p = (base_dir / src).resolve()
        if p.exists() and p.suffix.lower() in (".png", ".jpg", ".jpeg"):
            b64 = base64.b64encode(p.read_bytes()).decode("ascii")
            mime = "image/png" if p.suffix.lower() == ".png" else "image/jpeg"
            cls = "figure-block figure-large" if "Fig14_" in src else "figure-block"
            return (
                f'<div class="{cls}">'
                f'<img src="data:{mime};base64,{b64}" alt="{alt}" />'
                f'<div class="figure-caption"><strong>{alt}</strong></div>'
                f"</div>"
            )
        return m.group(0)

    return re.sub(r'<p><img\s+src="([^"]+)"\s+alt="([^"]*)"\s*/?></p>', repl, html)


def style_github_alerts(html: str, lang: str = "en") -> str:
    def repl(m: re.Match) -> str:
        kind = m.group(1).lower()
        tail = m.group(2)
        if tail.lstrip().startswith("<strong>"):
            return f'<blockquote class="alert-{kind}">\n<p>{tail}'
        label_map = (
            {"important": "Important", "warning": "Warning", "note": "Note", "tip": "Takeaway"}
            if lang == "en"
            else {"important": "Wichtiger Hinweis", "warning": "Warnhinweis", "note": "Hinweis", "tip": "Kurz zusammengefasst"}
        )
        lbl = label_map.get(kind, kind.upper())
        return f'<blockquote class="alert-{kind}">\n<p><strong>{lbl}:</strong> {tail}'

    return re.sub(
        r"<blockquote>\s*<p>\[!(IMPORTANT|WARNING|NOTE|TIP)\]\s*(?:<br\s*/?>|\n)?\s*(<strong>|[^<])",
        repl,
        html,
        flags=re.IGNORECASE | re.DOTALL,
    )


def wrap_wide_tables_with_headings(html: str) -> str:
    pattern = re.compile(
        r'((?:<h2[^>]*>(?:(?!</h2>).)*</h2>\s*(?:<p>(?:(?!</p>).)*</p>\s*)?)?(?:<h[34][^>]*>(?:(?!</h[34]>).)*</h[34]>\s*)?(?:<p>(?:(?!</p>).)*</p>\s*)?)(<table>(?:(?!</table>).)*</table>)',
        flags=re.DOTALL,
    )

    def repl(m: re.Match) -> str:
        lead = m.group(1)
        tbl = m.group(2)
        thead_m = re.search(r"<thead>(.*?)</thead>", tbl, flags=re.DOTALL)
        if thead_m:
            ncols = len(re.findall(r"<th\b", thead_m.group(1)))
            if ncols >= 7:
                return f'<div class="wide-section">\n{lead}{tbl}\n</div>'
        return m.group(0)

    wrapped = pattern.sub(repl, html)
    # Remove solitary <hr> directly preceding a landscape wide-section (avoids blank portrait hr-only pages)
    wrapped = re.sub(r"<hr\s*/?>\s*(<div class=\"wide-section\">)", r"\1", wrapped)
    # Keep Section 3 (Boltz-2) cleanly starting at the top of a portrait page (prevents orphan intro on p5)
    wrapped = re.sub(r"<hr\s*/?>\s*(<h2>3\.)", r'<div class="section-break"></div>\n\1', wrapped)
    return wrapped


def render_md_to_pdf(
    md_path: Path,
    pdf_path: Path,
    *,
    chrome_bin: str,
    build_dir: Path,
    lang: str,
    body_class: str,
    footer_left: str,
    footer_wide: str,
    landscape_wide: bool = True,
) -> int:
    preview_dir = build_dir / "previews"
    build_dir.mkdir(parents=True, exist_ok=True)
    preview_dir.mkdir(parents=True, exist_ok=True)
    pdf_path.parent.mkdir(parents=True, exist_ok=True)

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

    html_file = build_dir / f"{md_path.stem}.html"
    html_file.write_text(full_html, encoding="utf-8")

    cmd = [
        chrome_bin,
        "--headless=new",
        "--disable-gpu",
        "--no-sandbox",
        "--run-all-compositor-stages-before-draw",
        "--virtual-time-budget=6000",
        "--no-pdf-header-footer",
        f"--print-to-pdf={pdf_path}",
        html_file.as_uri(),
    ]
    res = subprocess.run(cmd, check=False, capture_output=True, text=True)
    if res.returncode != 0 or not pdf_path.exists():
        raise RuntimeError(f"Chrome PDF failed for {md_path.name}: {res.stderr}")

    stem = pdf_path.stem
    for old in preview_dir.glob(f"{stem}_p*.png"):
        old.unlink()

    doc = pdfium.PdfDocument(str(pdf_path))
    n_pages = len(doc)
    for idx in range(n_pages):
        bm = doc[idx].render(scale=1.35)
        bm.to_pil().save(preview_dir / f"{stem}_p{idx + 1:02d}.png")
    doc.close()
    print(f"RENDERED: {pdf_path.name} ({n_pages} pages, {pdf_path.stat().st_size:,} bytes; previews={n_pages})")
    return n_pages


def main() -> int:
    parser = argparse.ArgumentParser(description="Render v6.0 ME/CFS Markdown docs to PDF via headless Chrome")
    parser.add_argument("--chrome", type=str, default=None, help="Path to Chrome/Chromium binary")
    parser.add_argument("--build-dir", type=Path, default=DEFAULT_BUILD_DIR, help="Intermediate HTML/preview dir")
    args = parser.parse_args()
    chrome_bin = find_chrome_binary(args.chrome)

    jobs = [
        (
            REPO_ROOT / "docs" / "MECFS_v6_GPU_FoundationModels_CellGemma_Boltz2_ADMET_EN.md",
            REPO_ROOT / "docs" / "MECFS_v6_GPU_FoundationModels_CellGemma_Boltz2_ADMET_EN.pdf",
            "en",
            "whitepaper",
            "mecfs-open-discovery v6.0 — Preclinical Research Only (Not Medical Advice)",
            "mecfs-open-discovery v6.0 — Landscape Data Table",
            True,
        ),
        (
            REPO_ROOT / "docs" / "MECFS_v6_GPU_FoundationModels_CellGemma_Boltz2_ADMET_DE.md",
            REPO_ROOT / "docs" / "MECFS_v6_GPU_FoundationModels_CellGemma_Boltz2_ADMET_DE.pdf",
            "de",
            "whitepaper",
            "mecfs-open-discovery v6.0 — Nur präklinische Forschung (keine medizinische Beratung)",
            "mecfs-open-discovery v6.0 — Querformat-Datentabelle",
            True,
        ),
        (
            REPO_ROOT / "docs" / "plain-language" / "MECFS_Forschung_Einfach_Erklaert_DE.md",
            REPO_ROOT / "docs" / "plain-language" / "MECFS_Forschung_Einfach_Erklaert_DE.pdf",
            "de",
            "plain-guide",
            "ME/CFS-Forschung einfach erklärt (v6.0) — Freie nicht-kommerzielle Wissenschaftsinformation (CC BY-NC 4.0), keine Arztberatung",
            "ME/CFS-Forschung einfach erklärt (v6.0) — Übersichtstabelle",
            False,
        ),
        (
            REPO_ROOT / "docs" / "plain-language" / "MECFS_Research_Plain_Language_Guide_EN.md",
            REPO_ROOT / "docs" / "plain-language" / "MECFS_Research_Plain_Language_Guide_EN.pdf",
            "en",
            "plain-guide",
            "ME/CFS Research Explained in Plain Language (v6.0) — Non-Commercial Open-Science Summary (CC BY-NC 4.0), Not Medical Advice",
            "ME/CFS Research Explained in Plain Language (v6.0) — Summary Table",
            False,
        ),
    ]
    for md_p, pdf_p, lang, cls, fl, fw, lw in jobs:
        if not md_p.exists():
            print(f"SKIP (not found): {md_p}")
            continue
        render_md_to_pdf(
            md_p,
            pdf_p,
            chrome_bin=chrome_bin,
            build_dir=args.build_dir,
            lang=lang,
            body_class=cls,
            footer_left=fl,
            footer_wide=fw,
            landscape_wide=lw,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
