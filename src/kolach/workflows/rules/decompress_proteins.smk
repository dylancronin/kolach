import gzip
import shutil

# Light step: runs in the controller job under --executor slurm.
localrules: decompress_proteins

# The annotation tools read plain FASTA (DeepKOALA and the KOfam protein count
# open the file as text), so a gzipped protein input is decompressed once into
# the run directory, the same way for a genome run alone or with others, and
# deleted again when the tools are done.
rule decompress_proteins:
    input:
        fasta=SOURCE_PROTEINS
    output:
        # Removed once every step that reads the proteins has finished.
        fasta=temp(run_output(DECOMPRESSED_PROTEINS))
    run:
        Path(output.fasta).parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(input.fasta, "rb") as source, open(output.fasta, "wb") as target:
            shutil.copyfileobj(source, target)
