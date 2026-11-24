"""KOfam search with pyhmmer, fed through kolach's own assign_hits.

Hit values are rounded exactly as hmmsearch --tblout prints them (E-values %.2g,
scores %.1f) and parsed back, because kolach's thresholds compare the tblout
values; full precision could flip a hit sitting on a threshold.

usage: bench.py PROTEINS KOFAM_DIR OUT_TSV CPUS {text,pressed} [PRESSED_HMM]
"""
import csv
import sys
import time

import pyhmmer
from pyhmmer.easel import SequenceFile
from pyhmmer.plan7 import HMMFile

from kolach.methods import kofam


def name(value):
    return value.decode() if isinstance(value, bytes) else value


def tbl(value, fmt):
    return float(format(value, fmt))


def main(proteins, kofam_dir, out_tsv, cpus, mode, pressed=None):
    start = time.time()
    count = kofam.count_proteins(proteins)
    profiles = kofam.read_profiles(f"{kofam_dir}/ko_list")
    with SequenceFile(proteins, digital=True) as handle:
        sequences = handle.read_block()
    hmm_path = pressed if mode == "pressed" else f"{kofam_dir}/profiles.hmm"
    rows = []
    with HMMFile(hmm_path) as hmm_file:
        queries = hmm_file.optimized_profiles() if mode == "pressed" else hmm_file
        for hits in pyhmmer.hmmsearch(queries, sequences, cpus=int(cpus), Z=count, domZ=count):
            ko = name(hits.query.name)
            for hit in hits.reported:
                best = hit.best_domain
                rows.append({"gene_id": name(hit.name), "ko": ko,
                             "e_value": tbl(hit.evalue, ".2g"), "bit_score": tbl(hit.score, ".1f"),
                             # tblout's best-domain E-value is the domain P-value times Z.
                             "domain_e_value": tbl(best.pvalue * count, ".2g"),
                             "domain_bit_score": tbl(best.score, ".1f")})
    search = time.time() - start
    accepted = kofam.assign_hits(iter(rows), profiles)
    with open(out_tsv, "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=kofam.FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(accepted)
    print(f"{mode} cpus={cpus}: {len(rows)} hits, {len(accepted)} rows, search {search:.0f} s", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
