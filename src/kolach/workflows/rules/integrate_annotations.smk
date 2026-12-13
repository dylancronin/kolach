from kolach.analysis.integrate import SUMMARY_COLUMNS, _ko_list, integrate_annotations

KO_DEFINITIONS = _ko_list(config.get("database_dir"))

# Light step: runs in the controller job under --executor slurm.
localrules: integrate_annotations

rule integrate_annotations:
    input:
        fasta=PROTEIN_FASTA,
        definitions=[str(KO_DEFINITIONS)] if KO_DEFINITIONS else [],
        kofam=[run_output("kofam_annotations.tsv")] if "kofam" in SELECTED_DBS else [],
        deepkoala=[run_output("deepkoala_annotations.tsv")] if "deepkoala" in SELECTED_DBS else [],
        eggnog=[run_output("eggnog_annotations.tsv")] if "eggnog" in SELECTED_DBS else [],
        dbcan=[run_output("dbcan_overview.tsv")] if "dbcan" in SELECTED_DBS else [],
        dbcan_evidence=[run_output(".dbcan_evidence.tsv")] if "dbcan" in SELECTED_DBS else []
    output:
        tsv=temp(run_output(".kolach_annotations_raw.tsv")) if ADD_PATHWAYS else stage_output(run_output("kolach_annotations.tsv")),
        evidence=stage_output(run_output("kolach_evidence.tsv"))
    params:
        summary_columns=tuple(SUMMARY_COLUMNS),
        database_dir=config.get("database_dir"),
        eggnog_min_bitscore=float(config.get("eggnog_min_bitscore", 60.0)),
        eggnog_max_evalue=float(config.get("eggnog_max_evalue", 1e-5)),
        eggnog_filter_multi=config.get("eggnog_filter_multi", "disambiguate"),
        conflict_strategy=config.get("conflict_strategy", "multiple"),
        heuristic_bitscore_fraction=float(config.get("heuristic_bitscore_fraction", 0.75)),
        heuristic_e_value=float(config.get("heuristic_e_value", 1e-5))
    run:
        integrate_annotations(
            protein_fasta=input.fasta,
            kofam_tsv=input.kofam[0] if input.kofam else None,
            deepkoala_tsv=input.deepkoala[0] if input.deepkoala else None,
            eggnog_tsv=input.eggnog[0] if input.eggnog else None,
            dbcan_tsv=input.dbcan[0] if input.dbcan else None,
            dbcan_evidence_tsv=input.dbcan_evidence[0] if input.dbcan_evidence else None,
            output_tsv=output.tsv,
            evidence_tsv=output.evidence,
            database_dir=params.database_dir,
            eggnog_min_bitscore=params.eggnog_min_bitscore,
            eggnog_max_evalue=params.eggnog_max_evalue,
            eggnog_filter_multi=params.eggnog_filter_multi,
            conflict_strategy=params.conflict_strategy,
            heuristic_bitscore_fraction=params.heuristic_bitscore_fraction,
            heuristic_e_value=params.heuristic_e_value,
        )
