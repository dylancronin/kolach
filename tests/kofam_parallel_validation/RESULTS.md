# KOfam split-protein parallel search: parity and timing

Superseded: this approach was never committed. kolach's KOfam search uses pyhmmer instead
(`tests/kofam_pyhmmer_benchmark/`), which is faster because it reads each profile once.

Change: `kofam.annotate` splits the protein FASTA into one part per thread and runs one
`hmmsearch --cpu 1` per part concurrently (anvi'o's HMMer-driver approach), with
`-Z`/`--domZ` set to the total protein count. Before, it ran one `hmmsearch --cpu N`.

Slurm job 57828023 (`run.sh`, 8 CPUs, OSC Pitzer), 2026-11-24. Each output was compared
byte for byte (`cmp`) with the table the previous single-process code produced.

| Input | Database | Proteins | Rows | New (8 CPUs) | Old | Result |
|---|---|---|---|---|---|---|
| incubation genome `prodigal_proteins.faa` | shared `kolach-db` | 5,883 | 3,897 | 659 s | 19 min 41 s (job 57813185, 8 CPUs) | identical |
| anvi'o validation `proteins.faa` | `matched_db` (anvi'o KOfam) | 3,096 | 1,577 | 394 s | (old run used 4 CPUs) | identical |

The matched table is the one that reproduced all 1,577 anvi'o gene-KO pairs, so the
split search still matches anvi'o exactly.

Speed-up is about 1.8x, not 8x. Every process reads and prepares all ~26,000 profiles of
the 7.3 GB `profiles.hmm` (the job read 202 GB in total), and for one genome that
per-profile cost dominates. Splitting by profile instead would avoid repeating it.
