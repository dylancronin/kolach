"""Build output/side_by_side.html: anvi'o's drawings next to kolach's viewer.

For each selected map, three images: anvi'o with kolach's accepted KOs
(green), anvi'o with accepted + alternative KOs (green), and the kolach viewer
(accepted green, alternative-only orange). Boxes orange in kolach should be
exactly those green only in the second anvi'o drawing.

anvi'o PDFs are rasterised with pdftoppm; kolach maps are screenshotted with
headless Chrome. The images contain KEGG map artwork (anvi'o draws on KEGG's
PNGs), so they stay in output/, which is not committed.

Usage: python side_by_side.py [MAP ...]   (default: a fixed selection)
"""

from html import escape
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
OUT = HERE / "output"
DEFAULT_MAPS = ["ko00010", "ko00020", "ko00190", "ko00680", "ko00910", "ko00250", "ko02020", "ko01200"]


def rasterise(pdf: Path, png: Path) -> bool:
    if not pdf.is_file():
        return False
    subprocess.run(["pdftoppm", "-png", "-r", "60", "-singlefile", str(pdf), str(png.with_suffix(""))], check=True)
    return True


def screenshot(map_id: str, png: Path, profile: str) -> None:
    # Bare map, boxes labelled with their first KO as anvi'o's drawings are.
    url = f"file://{OUT / 'kolach_pathways.html'}#map={map_id}&bare=1&labels=ko"
    subprocess.run(["google-chrome", "--headless=new", "--no-sandbox", "--disable-gpu", "--hide-scrollbars",
                    "--window-size=1100,1300", "--virtual-time-budget=8000", f"--user-data-dir={profile}",
                    f"--screenshot={png}", url], check=True, capture_output=True, timeout=120)


def main():
    maps = sys.argv[1:] or DEFAULT_MAPS
    comparison = json.loads((OUT / "comparison.json").read_text())
    images = OUT / "side_by_side"
    images.mkdir(exist_ok=True)
    profile = tempfile.mkdtemp()
    rows = []
    try:
        for map_id in maps:
            number = map_id[2:]
            cells = []
            for label, pdf in (("anvi'o: accepted_ko", OUT / f"anvio_accepted/kos_{number}.pdf"),
                               ("anvi'o: accepted_ko + alternative_kos",
                                OUT / f"anvio_accepted_alternative/kos_{number}.pdf")):
                png = images / f"{pdf.parent.name}_{number}.png"
                cells.append((label, png.name if rasterise(pdf, png) else None))
            png = images / f"kolach_{number}.png"
            screenshot(map_id, png, profile)
            cells.append(("kolach viewer (green accepted, orange alternative only)", png.name))
            rows.append((map_id, cells))
    finally:
        shutil.rmtree(profile, ignore_errors=True)

    counts = comparison["counts"]
    body = "".join(
        f"<h2>{escape(map_id)}</h2><div class='row'>" + "".join(
            f"<figure><figcaption>{escape(label)}</figcaption>"
            + (f"<a href='side_by_side/{name}'><img src='side_by_side/{name}' alt='{escape(label)}'></a>"
               if name else "<p>not drawn (no KO of this set on the map)</p>") + "</figure>"
            for label, name in cells) + "</div>"
        for map_id, cells in rows)
    (OUT / "side_by_side.html").write_text(f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><title>kolach vs anvi'o maps</title>
<style>
body {{ font: 14px/1.4 system-ui, sans-serif; margin: 16px; background: #fff; color: #1d232b; }}
.row {{ display: grid; grid-template-columns: repeat(3, minmax(0, 1fr)); gap: 12px; }}
figure {{ margin: 0; }} img {{ width: 100%; border: 1px solid #d9dde3; }}
figcaption {{ font-size: 12px; color: #5d6773; margin-bottom: 4px; }}
</style></head><body>
<h1>kolach pathway viewer vs anvi'o anvi-draw-kegg-pathways</h1>
<p>Same genome, same KGML (anvi'o-9's bundled KEGG snapshot), same KO calls. Entry-by-entry comparison over
{counts['maps_kolach']} maps and {counts['entries']:,} KO entries: <b>{comparison['mismatches']} mismatches</b>
({counts['accepted']:,} accepted, {counts['alternative']:,} alternative only, {counts['absent']:,} not called).</p>
{body}
</body></html>
""", encoding="utf-8")
    print(f"[validation] wrote {OUT / 'side_by_side.html'}")


if __name__ == "__main__":
    main()
