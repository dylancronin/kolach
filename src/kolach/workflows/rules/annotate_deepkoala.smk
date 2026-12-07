import argparse
from kolach.run.manifest import deepkoala_release
from kolach.methods.deepkoala import annotate as annotate_deepkoala


def deepkoala_models(wildcards):
    release = deepkoala_release(DEEPKOALA_DIR, config.get("deepkoala_release", "latest"))
    return [f"{DEEPKOALA_DIR}/{release}/manifest.json"] if release else []

rule annotate_deepkoala:
    input:
        fasta=PROTEIN_FASTA,
        # "latest" is the newest local release, as deepkoala.annotate resolves it, so
        # downloading a newer release reruns DeepKOALA (and kolach_run.json names
        # the release that produced the table).
        models=deepkoala_models
    output:
        tsv=tool_output(run_output("deepkoala_annotations.tsv"))
    threads:
        int(config.get("threads", 1))
    resources:
        # GPU request ({"gpu": 1, "slurm_partition": ...}) set by the CLI for
        # --executor slurm --device cuda; set here rather than with --set-resources,
        # which would replace the Slurm profile's per-rule resources.
        **config.get("deepkoala_resources", {})
    params:
        deepkoala_model=config.get("deepkoala_model", "full"),
        deepkoala_release=str(config.get("deepkoala_release", "latest")),
        device=config.get("device", "auto"),
        batch_size=int(config.get("batch_size", 64)),
        detail=str(config.get("detail", True)).lower() in ("true", "1")
    run:
        args = argparse.Namespace(
            database_dir=config["database_dir"],
            protein_fasta=input.fasta,
            threads=threads,
            deepkoala_model=params.deepkoala_model,
            deepkoala_release=params.deepkoala_release,
            device=params.device,
            batch_size=params.batch_size,
            detail=params.detail,
        )
        annotate_deepkoala(args, output.tsv)