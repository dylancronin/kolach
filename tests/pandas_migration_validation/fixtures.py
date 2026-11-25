"""Deterministic inputs for the parity and benchmark runners (written under work/, ignored).

The real SynComm run (six genomes, 29,327 genes) is used when it is present;
otherwise an equivalent synthetic community is generated so the runners still
work in a fresh checkout. Scaled fixtures repeat the community with renamed
genes and genome copies, so group sizes grow with the row count.

Only the standard library is used, so fixtures never depend on either
implementation under test.
"""

import csv
import json
import random

from common import SYNCOMM, SYNCOMM_OUT, WORK

SCALES = (100_000, 1_000_000)


def _read(path):
    with open(path, newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    return rows[0], rows[1:]


def _write(path, header, rows, lineterminator="\n"):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator=lineterminator)
        writer.writerow(header)
        writer.writerows(rows)


def _synthetic_community(directory):
    """A small stand-in for the SynComm tables, with the same columns."""
    rng = random.Random(20261124)
    header = ["gene_id", "accepted_ko", "alternative_kos", "definition", "consensus_level", "dbcan_id",
              "dbcan_family_ec"]
    genomes = [f"genome_{index}" for index in range(6)]
    rows, mapping = [], []
    for number in range(30_000):
        genome = genomes[number % 6]
        gene = f"{genome}_{number:06d}"
        ko = f"K{rng.randint(1, 3000):05d}" if rng.random() < 0.6 else "-"
        alternatives = ",".join(sorted({f"K{rng.randint(1, 3000):05d}" for _ in range(rng.randint(0, 2))})) or "-"
        definition = f"enzyme {ko}" if ko != "-" and rng.random() < 0.9 else "-"
        dbcan = rng.choice(["-", "-", "-", "GH13", "GH13;CBM48", "GT2"])
        family_ec = "GH13;EC:3.2.1.1" if dbcan.startswith("GH13") else "-"
        rows.append([gene, ko, alternatives, definition, "single_tool", dbcan, family_ec])
        mapping.append([gene, genome])
    _write(directory / "annotations.tsv", header, rows)
    _write(directory / "gene_genome_map.tsv", ["gene_id", "genome"], mapping)
    pathway_rows = [[genome, f"pathway_{index}", rng.choice(["True", "False"])]
                    for genome in genomes for index in range(20)]
    _write(directory / "metabolic_pathways.tsv", ["genome", "pathway", "called"], pathway_rows)
    return directory / "annotations.tsv", directory / "gene_genome_map.tsv", directory / "metabolic_pathways.tsv"


def prepare() -> dict:
    """Write every fixture once (existing ones are reused) and return their paths."""
    WORK.mkdir(exist_ok=True)
    manifest_path = WORK / "fixtures.json"
    if manifest_path.is_file():
        return json.loads(manifest_path.read_text())
    if (SYNCOMM_OUT / "kolach_annotations.tsv").is_file():
        annotations = SYNCOMM_OUT / "kolach_annotations.tsv"
        gene_map = SYNCOMM / "gene_genome_map.tsv"
        pathways = SYNCOMM_OUT / "kolach_metabolic_pathways.tsv"
        source = "syncomm"
    else:
        annotations, gene_map, pathways = _synthetic_community(WORK)
        source = "synthetic"

    header, rows = _read(annotations)
    _, map_rows = _read(gene_map)
    genome_of = dict(map_rows)
    genomes = list(dict.fromkeys(genome_of[row[0]] for row in rows))
    # Three groups and one ungrouped genome, so ungrouped handling is exercised.
    group_of = {genome: f"group_{'ABC'[index % 3]}" for index, genome in enumerate(genomes[:-1])}
    _write(WORK / "groups.tsv", ["genome", "group"], sorted(group_of.items()))

    with_genome = WORK / "annotations_syncomm.tsv"
    _write(with_genome, header + ["genome"], [row + [genome_of[row[0]]] for row in rows])
    datasets = {"syncomm": {"annotations": str(with_genome), "rows": len(rows), "groups": str(WORK / "groups.tsv"),
                            "metabolic_pathways": str(pathways)}}

    pathway_header, pathway_rows = _read(pathways)
    genome_index = pathway_header.index("genome")
    for count in SCALES:
        copies = -(-count // len(rows))
        path = WORK / f"annotations_{count}.tsv"
        with open(path, "w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(header + ["genome"])
            for index in range(count):
                row = rows[index % len(rows)]
                copy = index // len(rows)
                writer.writerow([f"synthetic_{index:09d}", *row[1:], f"{genome_of[row[0]]}_copy{copy:04d}"])
        # The last copy may be partial: list only the genome copies that have rows.
        present = {f"{genome_of[rows[index % len(rows)][0]]}_copy{index // len(rows):04d}" for index in range(count)}
        groups = [(f"{genome}_copy{copy:04d}", group) for copy in range(copies) for genome, group in group_of.items()
                  if f"{genome}_copy{copy:04d}" in present]
        _write(WORK / f"groups_{count}.tsv", ["genome", "group"], groups)
        scaled_pathways = [row[:genome_index] + [f"{row[genome_index]}_copy{copy:04d}"] + row[genome_index + 1:]
                           for copy in range(copies) for row in pathway_rows]
        _write(WORK / f"metabolic_pathways_{count}.tsv", pathway_header, scaled_pathways)
        datasets[str(count)] = {"annotations": str(path), "rows": count, "groups": str(WORK / f"groups_{count}.tsv"),
                                "metabolic_pathways": str(WORK / f"metabolic_pathways_{count}.tsv")}
    manifest = {"source": source, "gene_genome_map": str(gene_map), "datasets": datasets}
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


if __name__ == "__main__":
    print(json.dumps(prepare(), indent=2))
