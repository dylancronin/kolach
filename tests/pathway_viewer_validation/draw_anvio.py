"""Run anvi'o's `anvi-draw-kegg-pathways --ko` and record what it colours.

Run in the anvio-9 environment:

    python draw_anvio.py CONTIGS_DB OUTPUT_DIR COLOURS_JSON [extra CLI arguments]

This is the real CLI (`anvio.cli.draw_kegg_pathways.main`), with one addition:
`Mapper._draw_map` is wrapped so that, just before anvi'o draws each PDF, the
fill (boxes) or stroke (reaction lines) of every ortholog entry is recorded.
anvi'o's own selection logic therefore decides which entries are coloured.
"""

import json
import sys

# Same import order as the anvi-draw-kegg-pathways script (the reverse order loads the
# system libstdc++ before conda's and numba then fails to import).
from anvio.cli import draw_kegg_pathways
from anvio import keggmapping

HIGHLIGHT = "#2ca02c"  # anvi'o's default --set-color for KO presence


def main():
    contigs_db, output_dir, colours_json, *extra = sys.argv[1:]
    record = {}
    original = keggmapping.Mapper._draw_map

    def recording_draw_map(self, pathway, out_dir):
        entries = {}
        for entry in pathway.get_entries(entry_type="ortholog"):
            paints = []
            for uuid in entry.children["graphics"]:
                graphics = pathway.uuid_element_lookup[uuid]
                paint = graphics.fgcolor if graphics.type == "line" else graphics.bgcolor
                paints.append(paint)
            entries[entry.id] = {
                "kos": [name[3:] for name in entry.name.split() if name.startswith("ko:")],
                "coloured": any((paint or "").lower() == HIGHLIGHT for paint in paints),
                "paints": paints,
            }
        record[f"ko{pathway.number}"] = entries
        return original(self, pathway, out_dir)

    keggmapping.Mapper._draw_map = recording_draw_map
    sys.argv = ["anvi-draw-kegg-pathways", "--contigs-dbs", contigs_db, "--ko", "-o", output_dir, "-W", *extra]
    try:
        draw_kegg_pathways.main()
    finally:
        with open(colours_json, "w", encoding="utf-8") as handle:
            json.dump(record, handle, indent=1, sort_keys=True)
    print(f"[validation] recorded {len(record)} anvi'o maps in {colours_json}")


if __name__ == "__main__":
    main()
