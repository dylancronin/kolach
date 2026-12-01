import sys

# Light step: runs in the controller job under --executor slurm.
localrules: download_kegg_hierarchy, download_kegg_modules, download_kegg_maps

rule download_kegg_hierarchy:
    output:
        # Keep the previous file while a refresh (--refresh-kegg) downloads its replacement.
        update(KEGG_HIERARCHY)
    params:
        data_dir=str(DB_DIR),
        python=sys.executable,
        downloader=("import sys\n"
                    "from kolach.kegg.pathways import download_kegg_hierarchy\n"
                    "download_kegg_hierarchy(sys.argv[1], force_download=True)")
    # Shell, not run: see download_kegg_modules.
    shell:
        "{params.python:q} -c {params.downloader:q} {params.data_dir:q}"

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

rule download_kegg_maps:
    input:
        # The map list and names come from the KEGG hierarchy.
        KEGG_HIERARCHY
    output:
        # Keep the previous cache available while the replacement is downloaded and validated.
        update(KEGG_MAPS)
    params:
        data_dir=str(DB_DIR),
        python=sys.executable,
        downloader=("import sys\n"
                    "from kolach.kegg.maps import download_kegg_maps\n"
                    "download_kegg_maps(sys.argv[1], force_download=True)")
    # Shell, not run: see download_kegg_modules.
    shell:
        "{params.python:q} -c {params.downloader:q} {params.data_dir:q}"
