import os
from pathlib import Path
from kolach.databases.discovery import inspect_eggnog
from kolach.methods.eggnog import download_mmseqs_database, ensure_package_data_dir
from kolach.utils.exec import run_command

rule download_eggnog:
    output:
        f"{EGGNOG_DIR}/.download_complete"
    params:
        data_dir=EGGNOG_DIR
    run:
        # Create the site-packages/data dir at job runtime (not workflow parse time)
        ensure_package_data_dir()
        Path(params.data_dir).mkdir(parents=True, exist_ok=True)
        os.environ["EGGNOG_DATA_DIR"] = params.data_dir
        run_command(
            [
                "download_eggnog_data.py",
                "-y",
                "--release", "3.0",
                "--data_dir", params.data_dir,
            ],
            check=True,
        )
        inspect_eggnog(Path(params.data_dir)).inputs("diamond")
        Path(output[0]).touch()


rule download_eggnog_mmseqs:
    input:
        f"{EGGNOG_DIR}/.download_complete"
    output:
        f"{EGGNOG_DIR}/{MMSEQS_COMPLETE}"
    params:
        data_dir=EGGNOG_DIR
    run:
        download_mmseqs_database(Path(params.data_dir))
        Path(output[0]).touch()
