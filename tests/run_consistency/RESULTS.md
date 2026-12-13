# Run consistency validation

On December 13, 2026, the branch passed three comparisons. Each count covers files in one comparison. The two annotation comparisons share inputs and must be interpreted separately.

| Comparison | Byte-identical | Only run metadata changed | Other differences |
| --- | ---: | ---: | ---: |
| Fresh annotation vs saved reference | 18 | 4 | 0 |
| Final workflow replay vs main at `9bb050f` | 18 | 4 | 0 |
| Standalone commands vs main at `9bb050f` | 24 | 4 | 0 |

## Fresh annotation

OSC job `58366239` ran all 13 workflow steps on 20 CPUs using Python 3.11 and Snakemake 9.26.1. The input genome had SHA-256 `b6b0a43aa920bd7b9d3ff98c5f6fd41c7ea4101a24709138e8337c6361a94783`. The annotation used the same databases, arguments, and genome as the saved annotation from job `58314478` at `a0814aa`. That earlier job completed annotation before failing during a separate export command. The new job exited successfully after both annotation and standalone commands.

```bash
kolach --debug annotate -g ../anvio_validation/genome.fna -i e2e_genome -D "$DB" \
    -d kofam eggnog deepkoala dbcan -o out -t 20 --eggnog-sensmode fast --device cpu \
    -S -P -R -L -K
```

The workflow reported 3,096 genes, 1,909 accepted annotations, 64 called KEGG modules, 11 called EMERGE pathways, and 5 called CAZy substrates. Every gene file, tool table, annotation table, evidence row, genome summary and metabolism TSV matched byte for byte.

## Final workflow and standalone checks

The fresh job started before the adversarial review finished. Job `58366448` replayed the remaining eight steps from the same saved predictions, four tool tables and dbCAN evidence using both the archived main source and the revised branch. Both workflows finished. The first comparison flagged two HTML files because the archived source used a different absolute pathway rules path. The verifier now compares the SHA-256 of the bundled rules at those two locations. Both digests were `dff37b2e7fb7cd28742e5a0d3997d2fa5ea5f81bf8f35adced2aabf2dcdd2073`. Rechecking the saved outputs gave the second row above.

The standalone replay covered specialisation, the pathway report, genome plot, GFF3, GenBank, KEGG Mapper, protein FASTA and quiet export. A six-genome comparison using saved SynComm tables with embedded genome names covered KO, pathway, CAZy family, substrate, specialisation and module enrichment. All 12 occurrence and enrichment tables matched byte for byte.

## Rechecking the outputs

From the repository root, with the local validation artifacts present, run the following commands. Large inputs, job logs and generated outputs stay outside Git.

```bash
v=tests/run_consistency
python "$v/verify.py" tests/e2e_cli_packaging/out "$v/out"
python "$v/verify.py" "$v/baseline/dag/out" "$v/current/dag/out" --reference-src "$v/baseline/src"
python "$v/verify.py" "$v/baseline" "$v/current" --reference-src "$v/baseline/src" --post
```

The verifier checks each manifest output against its recorded size and SHA-256 before comparing runs. The two HTML templates and their embedded data matched after accounting for creation time, package version, input directory and bundled rule location. JSON comparison accounts for absolute locations, timestamps, versions and the corresponding hashes and sizes of separately checked JSON and HTML outputs. No TSV or sequence normalization is applied.

The full unit suite passed 465 tests in job `58366411`. An additional regression test for truncated optional metadata passed in a 207-test focused run. The installed-wheel smoke test and Ruff checks passed. MMseqs layout checks used fixtures. The genome job used DIAMOND.
