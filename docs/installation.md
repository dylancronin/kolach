# Installation

## Conda / Mamba (recommended)

Create the full environment from `environment.yaml`:

```bash
conda env create -f environment.yaml
conda activate kolach
```

The environment includes dbCAN 5.2.9, GraftM 0.15.1 with its placement tools (`pplacer`, `guppy`, `mafft`, `FastTree`), Snakemake with the Slurm executor plugin, and the external search tools (`hmmer`, `diamond`, `mmseqs2`, `emapper.py`, `deepkoala`). GraftM is installed with pip because its bioconda recipe pins HMMER 3.2.1; the environment keeps HMMER 3.4.

To update an existing environment from a git checkout:

```bash
conda env update -n kolach -f environment.yaml
conda activate kolach
python -m pip install -e .
```

## Pixi

The Linux x86-64 environment in `pixi.lock` includes the same tools as `environment.yaml`. Run these commands from the repository root.

```bash
pixi install --locked
pixi run check
pixi run kolach --help
```

You can also open an interactive shell with all tools on `PATH`:

```bash
pixi shell
```

## Pip (Python package only)

```bash
python -m pip install .
# or editable install for development:
python -m pip install -e .
```

Installing with `pip` also installs `dbcan==5.2.9` and its Python dependencies (`polars`, `pyhmmer`, `pyrodigal`, `scipy`, `numpy`, `tqdm`). Pip does **not** install Snakemake, HMMER, DIAMOND, MMseqs2, eggNOG-mapper, DeepKOALA, `pplacer`, `guppy`, `mafft`, or `FastTree`; use `environment.yaml` or `pixi.toml` for the complete tool environment.

Git checkouts derive the package version from Kolach release tags. Source snapshots without Git history or distribution metadata use `0+unknown`.

Optional Python extras:

```bash
python -m pip install "kolach[deepkoala]"  # PyTorch for DeepKOALA inference
python -m pip install "kolach[graftm]"     # GraftM for --add-specialisations
```

## Databases & `KOLACH_DB`

Download annotation databases separately with `kolach download` (see [Usage — Download Databases](usage.md#1-download-databases)); specialisation requires `--databases dbcan graftm`.

To avoid passing `--database-dir` on every command, you can set the `KOLACH_DB` environment variable:

```bash
export KOLACH_DB=/path/to/databases
```

## Verifying the environment (`kolach check`)

Check a new installation (tools, GPU availability, databases, and Slurm profile):

```bash
kolach check
kolach check --database-dir /path/to/databases
kolach check --database-dir /path/to/databases --json
```

`kolach check` inspects:

- Python and package versions (`snakemake`, `polars`, `pyhmmer`, `pyrodigal`, `torch`/CUDA, `dbcan`, `graftm`).
- External executables (`hmmsearch`, `diamond`, `mmseqs`, `emapper.py`, `pplacer`, etc.).
- Database completeness and KEGG cache validity (with `-D/--database-dir` or `KOLACH_DB`).
- The Slurm profile (with `-y/--slurm-profile`).

Exit codes: `0` (all checks passed), `1` (warnings), `2` (failures). `-J/--json` prints machine-readable JSON.
