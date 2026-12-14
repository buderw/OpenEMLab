"""Headless print of a locally generated, self-contained study report."""
from pathlib import Path
import json


def export(out):
    try:
        from playwright.sync_api import sync_playwright, Error
    except ImportError as exc:
        raise ValueError("PDF needs playwright. Install requirements-pdf.txt and run python -m playwright install chromium.") from exc
    out=Path(out)
    html=out/"report.html"
    if not html.exists():
        raise ValueError("This study has no HTML report to print.")
    manifest=json.loads((out/"manifest.json").read_text(encoding="utf8"))
    stamp=f'OpenEMLab {manifest["version"]}   /   {manifest["options"]["study"]}   /   Input SHA-256 {manifest["sha256"][:16]}'
    try:
        with sync_playwright() as pw:
            try:
                browser=pw.chromium.launch(headless=True)
            except Error:
                browser=pw.chromium.launch(channel="msedge",headless=True)
            with browser:
                page=browser.new_page(viewport={"width":1024,"height":1250},device_scale_factor=2)
                errors=[]
                page.on("pageerror",lambda err:errors.append(str(err)))
                page.route("**/*",lambda route:route.abort())
                page.set_content(html.read_text(encoding="utf8"))
                page.emulate_media(media="print")
                if manifest["options"]["study"]=="osfp":
                    page.evaluate("""() => {
                      const detail=document.querySelector('details');
                      if(detail)detail.replaceWith('See summary.json for matrices, assumptions and mesh data.');
                    }""")
                page.add_style_tag(content="""
                body{margin:auto!important;padding:10px!important;max-width:970px!important}
                section,canvas,svg,tr,article>div{break-inside:avoid}
                pre{white-space:pre-wrap;overflow-wrap:anywhere;font-size:11px}
                h1,h2,h3{break-after:avoid}table{font-size:12px}td,th{padding:4px!important}
                *{print-color-adjust:exact}#scene{height:500px}#map{height:420px}
                """)
                page.evaluate("""async () => {
                  await document.fonts.ready;
                  window.dispatchEvent(new Event("resize"));
                  await new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(r)));
                }""")
                data=page.pdf(format="A4",scale=.73,print_background=True,
                              display_header_footer=True,header_template="<span></span>",
                              footer_template='<div style="width:100%;margin:0 12mm;font:9px Arial;color:#315469">'+
                              stamp+'<span style="float:right"><span class="pageNumber"></span> / <span class="totalPages"></span></span></div>',
                              margin={"left":"9mm","right":"9mm","top":"10mm","bottom":"15mm"})
                if errors:
                    raise ValueError("Report script failed: "+errors[0])
    except Error as exc:
        raise ValueError("Headless PDF failed. Run python -m playwright install chromium. "+str(exc).splitlines()[0]) from exc
    (out/"report.pdf").write_bytes(data)
