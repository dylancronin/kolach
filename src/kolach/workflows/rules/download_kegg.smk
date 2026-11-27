import sys

from kolach.pathways import download_kegg_hierarchy

# Light step: runs in the controller job under --executor slurm.
localrules: download_kegg_hierarchy, download_kegg_modules

rule download_kegg_hierarchy:
    output:
        KEGG_HIERARCHY
    params:
        data_dir=str(DB_DIR)
    run:
        download_kegg_hierarchy(params.data_dir, force_download=True)

rule download_kegg_modules:
    output:
        # Keep the previous cache available while the replacement is downloaded and validated.
        update(KEGG_MODULES)
    params:
        data_dir=str(DB_DIR),
        python=sys.executable,
        downloader=("import sys\n"
                    "from kolach.metabolism.modules import download_kegg_modules\n"
                    "download_kegg_modules(sys.argv[1], force_download=True)")
    # A run directive adds a Snakemake worker that can restore the backup
    # before the controller attempts its own rollback. Use one rule lifecycle.
    shell:
        "{params.python:q} -c {params.downloader:q} {params.data_dir:q}"
