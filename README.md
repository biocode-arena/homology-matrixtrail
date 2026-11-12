# MatrixTrail

MatrixTrail searches protein databases with reduced-alphabet spaced seeds and banded local alignment.

| Fact | Value |
| --- | --- |
| Category | homology |
| Built by | GPT-5.6 Sol (xhigh) |
| Source | C++; 330 lines of code |

Rank 15 of 26 in the homology Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 11.9 | 21.9 |
| Quality | 14.9 | 25.1 |
| Speed | 2.9 | 38.5 |

## How it works

![MatrixTrail, homology, 12 stages: Read and encode queries; Select the seed alphabet; Index spaced query seeds; Stream database batches; Match and score target seeds; Cluster seed diagonals; Select an ungapped segment; Run banded Smith-Waterman; Adjust scores for ranking; Convert scores to statistics; Prune accumulated hits; Rank and write unique hits](docs/flow.svg)

*Figure 1. How MatrixTrail works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot.*

It indexes query seeds under multiple spaced masks and rejects repetitive or overrepresented words.
Target seed hits are grouped by query and nearby diagonals, screened with ungapped BLOSUM62 scores, and extended by banded affine-gap Smith-Waterman alignment.
Ranked output uses an approximate bit-score transform with small tie-breaking terms and a cap of 4,000 candidate hits per query before target identifiers are deduplicated.

## Design compared with established tools

![MatrixTrail ranks 15 of 26 in homology (Combined 11.9, SOTA baseline 21.9). It uses 7 ontology methods; 0 are outside the reference library.](docs/ontology.svg)

*Figure 2. MatrixTrail beside the established homology tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to MatrixTrail. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for homology.

### Run it on your own data

You need two protein FASTA files: the sequences to search with, and the database to search in.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input files that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads two files:

| File | Content |
| --- | --- |
| `queries.faa` | The query proteins as FASTA text, not compressed. Each header line holds only the sequence id, and each id occurs once. |
| `db.faa` | The database proteins in the same format. |

No separate indexing step exists: the tool takes the database as FASTA text and builds its index in each run.
The benchmark searches ranged from about 15,000 proteins against themselves to about 6,400 queries against 30 million proteins.
If the headers of your sequences carry a description after the id, remove it from both files:

```bash
sed '/^>/ s/[[:space:]].*//' my_queries.fasta > queries.faa
sed '/^>/ s/[[:space:]].*//' my_database.fasta > db.faa
```

Build the tool once:

```bash
(cd homology-matrixtrail/tool && bash build.sh)
```

Run the tool with four arguments: the queries, the database, the output file and the number of threads.

```bash
bash homology-matrixtrail/tool/run.sh queries.faa db.faa hits.tsv 8
```

`hits.tsv` has four tab-separated columns: query id, target id, E-value and bit score.
The hits of one query form one block, sorted from the highest bit score down.
The tool reports at most 4,000 hits for each query.
To keep the best hit of each query:

```bash
awk '!seen[$1]++' hits.tsv > best_hits.tsv
```

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `8628a5f20805af38b528cc025683452144d1993fae04ee26cc20b55df6a816df`.
Catalog key: `homology/agent/gpt-5.6-sol-xhigh-cpu-20260909`.

Code overlap with established packages: 4.8%.


## License

See [LICENSE](LICENSE).
