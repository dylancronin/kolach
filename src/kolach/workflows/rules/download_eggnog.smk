import os
from pathlib import Path
import subprocess
from kolach.methods.eggnog import ensure_package_data_dir, mmseqs_database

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
        subprocess.run(
            [
                "download_eggnog_data.py",
                "-y",
                "--release", "3.0",
                "--data_dir", params.data_dir,
            ],
            check=True,
        )
        Path(output[0]).touch()


rule download_eggnog_mmseqs:
    input:
        f"{EGGNOG_DIR}/.download_complete"
    output:
        f"{EGGNOG_DIR}/.mmseqs_download_complete"
    params:
        data_dir=EGGNOG_DIR
    run:
        # Create the site-packages/data dir at job runtime (not workflow parse time)
        ensure_package_data_dir()
        Path(params.data_dir).mkdir(parents=True, exist_ok=True)
        os.environ["EGGNOG_DATA_DIR"] = params.data_dir
        subprocess.run(
            [
                "download_eggnog_data.py",
                "-y",
                "-D",
                "-M",
                "--release", "3.0",
                "--data_dir", params.data_dir,
            ],
            check=True,
        )
        if mmseqs_database(Path(params.data_dir)) is None:
            raise RuntimeError(
                f"eggNOG MMseqs2 database was not found in {params.data_dir} after "
                "running download_eggnog_data.py -M (upstream may not publish an MMseqs2 "
                "database for this release or the download was skipped)."
            )
        Path(output[0]).touch()
