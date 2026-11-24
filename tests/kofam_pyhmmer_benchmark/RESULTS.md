# KOfam search with pyhmmer: parity and timing

`bench.py` runs the KOfam search with `pyhmmer.hmmsearch` (pyhmmer 0.11.0, HMMER 3.4; the
version dbCAN already installs), rounds each hit the way `hmmsearch --tblout` prints it,
and passes the hits to kolach's unchanged `kofam.assign_hits`. pyhmmer loads the proteins
once and gives profiles to worker threads as it reads them, so each profile is read and
prepared once in total.

Slurm job 57830954 (`run.sh`, 8 CPUs, OSC Pitzer), 2026-11-24. Each output was compared
byte for byte (`cmp`) with the existing kolach KOfam table.

| Input | Database | Proteins | Rows | Wall time | Peak memory | Output |
|---|---|---|---|---|---|---|
| incubation genome | shared `kolach-db` (text `profiles.hmm`) | 5,883 | 3,897 | 432 s | 3.1 GB | identical |
| anvi'o validation `proteins.faa` | `matched_db` (anvi'o KOfam) | 3,096 | 1,577 | 216 s | 1.7 GB | identical |
| incubation genome | shared `kolach-db`, pressed (`hmmpress`) | 5,883 | 3,897 | 399 s | 3.3 GB | identical |

Same genome and database, 8 CPUs:

| Approach | Wall time |
|---|---|
| one `hmmsearch --cpu 8` (previous code, job 57813185) | 19 min 41 s |
| proteins split across 8 `hmmsearch --cpu 1` (anvi'o style, job 57828023) | 11 min 0 s |
| pyhmmer, text profiles | 7 min 12 s |
| pyhmmer, pressed profiles | 6 min 39 s |

pyhmmer used 8 x 432 s, about 58 CPU-minutes. That matches the CPU time of the original
single `hmmsearch --cpu 8` run, so pyhmmer repeats no work and is limited only by cores. The whole job
read 25 GB from disk, against 202 GB for the split-protein job.

Pressing took 156 s and 7.4 GB extra disk (`.h3m` 2.9 GB, `.h3p` 3.4 GB, `.h3f` 1.1 GB)
for a 33 s (8%) saving, so it is not worth it.

## kolach's own implementation

`kofam.annotate` now searches with pyhmmer (`search_hits`). `verify_kolach.sh` (Slurm job
57832179, 8 CPUs) ran it on both inputs:

| Input | Wall time | Peak memory | Output |
|---|---|---|---|
| incubation genome, shared `kolach-db` | 393 s | 3.2 GB | identical |
| anvi'o validation `proteins.faa`, `matched_db` | 206 s | 1.6 GB | identical |
