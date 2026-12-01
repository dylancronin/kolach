"""Compare the kolach pathway viewer's colours with anvi'o's, entry by entry.

Inputs (all under output/):
  kolach_audit.json               what kolach_pathways.html draws (audit.sh)
  anvio_accepted.json             anvi'o colours for accepted_ko (run_anvio.sh)
  anvio_accepted_alternative.json anvi'o colours for accepted_ko + alternative_kos
and db/kegg_maps.json (the kolach cache built from anvi'o's 1x KGML).

For every map and ortholog entry, the expected relation is
  anvi'o(accepted) coloured                 <=> kolach accepted
  anvi'o(accepted + alternative) coloured   <=> kolach accepted or alternative
so kolach's alternative-only boxes are exactly those anvi'o colours only in the
second run. anvi'o draws standard and overview maps from its 2x KGML and global
maps from 1x; the KO list of every entry is also checked against kolach's cache.

Writes output/comparison.json and prints a summary; exits 1 on any mismatch.
"""

import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE / "output"
ACCEPTED, ALTERNATIVE = "var(--accepted)", "var(--alternative)"


def kolach_status(paints):
    if ACCEPTED in paints:
        return "accepted"
    if ALTERNATIVE in paints:
        return "alternative"
    return "absent"


def main():
    audit = json.loads((OUT / "kolach_audit.json").read_text())["maps"]
    anvio_a = json.loads((OUT / "anvio_accepted.json").read_text())
    anvio_b = json.loads((OUT / "anvio_accepted_alternative.json").read_text())
    cache = json.loads((HERE / "db/kegg_maps.json").read_text())["maps"]

    kolach = {map_id: {str(entry): kolach_status(paints) for entry, paints in entries.items()}
              for map_id, entries in audit.items()}
    problems = []
    counts = {"maps_kolach": len(kolach), "maps_anvio_accepted": len(anvio_a),
              "maps_anvio_accepted_alternative": len(anvio_b), "entries": 0,
              "accepted": 0, "alternative": 0, "absent": 0, "ko_list_checked": 0}

    # Which maps each tool draws.
    kolach_accepted_maps = {m for m, entries in kolach.items() if "accepted" in entries.values()}
    for label, expected, drawn in (("accepted", kolach_accepted_maps, set(anvio_a)),
                                   ("accepted+alternative", set(kolach), set(anvio_b))):
        for map_id in sorted(expected - drawn):
            problems.append(f"{map_id}: kolach has {label} calls but anvi'o did not draw it")
        for map_id in sorted(drawn - expected):
            problems.append(f"{map_id}: anvi'o drew it for {label} but kolach has no such call")

    for map_id in sorted(set(kolach) | set(anvio_b)):
        ours = kolach.get(map_id, {})
        a, b = anvio_a.get(map_id, {}), anvio_b.get(map_id, {})
        cached = {str(entry["id"]): entry.get("kos", []) for entry in cache.get(map_id, {}).get("entries", [])
                  if entry["type"] == "ortholog"}
        for entry in sorted(set(ours) | set(b), key=int):
            if entry in b and entry in cached:
                counts["ko_list_checked"] += 1
                if sorted(b[entry]["kos"]) != sorted(cached[entry]):
                    problems.append(f"{map_id} entry {entry}: anvi'o KOs {b[entry]['kos']} != kolach cache "
                                    f"{cached[entry]}")
            if entry not in ours:
                if b.get(entry, {}).get("kos"):
                    problems.append(f"{map_id} entry {entry}: anvi'o has it, kolach did not draw it")
                continue
            if entry not in b:
                problems.append(f"{map_id} entry {entry}: kolach drew it, anvi'o has no such ortholog entry")
                continue
            status = ours[entry]
            counts["entries"] += 1
            counts[status] += 1
            in_a = a.get(entry, {}).get("coloured", False)
            in_b = b[entry]["coloured"]
            if in_a != (status == "accepted"):
                problems.append(f"{map_id} entry {entry} {b[entry]['kos']}: kolach {status}, anvi'o accepted "
                                f"run {'coloured' if in_a else 'not coloured'}")
            if in_b != (status in ("accepted", "alternative")):
                problems.append(f"{map_id} entry {entry} {b[entry]['kos']}: kolach {status}, anvi'o "
                                f"accepted+alternative run {'coloured' if in_b else 'not coloured'}")

    result = {"counts": counts, "mismatches": len(problems), "problems": problems}
    (OUT / "comparison.json").write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps(counts, indent=1))
    print(f"{len(problems)} mismatch(es)")
    for line in problems[:40]:
        print("  " + line)
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
