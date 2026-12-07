import argparse
from kolach.methods.dbcan import ASSETS, RAW_OUTPUTS, annotate as annotate_dbcan

DBCAN_KEEP_RAW = str(config.get("dbcan_keep_raw", "false")).lower() in ("true", "1", "yes")
DBCAN_RAW_OUTPUTS = [run_output(name) for name in RAW_OUTPUTS] if DBCAN_KEEP_RAW else []

rule annotate_dbcan:
    input:
        fasta=PROTEIN_FASTA,
        assets=[f"{DBCAN_DIR}/{name}" for name in ASSETS]
    output:
        tsv=tool_output(run_output("dbcan_overview.tsv")),
        evidence=temp(run_output(".dbcan_evidence.tsv")),
        raw=DBCAN_RAW_OUTPUTS
    threads:
        int(config.get("threads", 1))
    run:
        args = argparse.Namespace(database_dir=str(DB_DIR), protein_fasta=input.fasta, threads=threads,
                                  dbcan_keep_raw=DBCAN_KEEP_RAW)
        annotate_dbcan(args, output.tsv)
