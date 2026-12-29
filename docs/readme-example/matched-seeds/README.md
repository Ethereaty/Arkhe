# Does one extra alignment column always change the tree?

No. In this five-taxon example, the two alignments gave different unrooted trees for **8 of 30 matched seeds** with one IQ-TREE build and **0 of 30** with another. Even in the second build, changing the seed on either fixed alignment produced two different trees.

## Start with the single comparison

The [README example](../README.md#compare-the-two-runs) uses 20 [public sequence records](../../../examples/public_4gene/frozen_inputs/DATA_PROVENANCE.md) across 16S, 18S, 28S and COI. Two runs of Arkhe 0.7.1 used MAFFT 7.526 and ClipKIT in `kpic-gappy` mode. ClipKIT 2.7.0 removed a column that 2.17.0 retained. The five calls were T, T, T, T and K, where K means G or T in *Echinoplana*.

| Matrix | Files | 28S sites | Total sites |
| --- | --- | ---: | ---: |
| A | [FASTA](../../../examples/public_4gene/reference_outputs/combined_multigene.fasta) · [partitions](../../../examples/public_4gene/reference_outputs/partitions.txt) | 1,075 | 3,516 |
| B | [FASTA](3517.fa) · [partitions](3517.txt) | 1,076 | 3,517 |

The extra column is position 306 in the untrimmed 28S alignment, 282 in the trimmed 28S alignment of B and 2,306 in B after concatenation. All positions start at 1. Deleting that column from B reproduces all five sequences in A exactly. The COI partition moves by one position.

At seed 24680 with IQ-TREE 3.1.2 single-core, A gave T1 and B gave T2. Both trees contain a split with *Amemiyaia* and *Discocelis* on one side. Only the other internal split changes.

| Tree | Two-tip side of the changing split | Ultrafast bootstrap support at this seed |
| --- | --- | ---: |
| T1 on A | *Ceratoplana* and *Echinoplana* | 54% |
| T2 on B | *Ceratoplana* and *Cestoplana* | 44% |

For each alignment the workflow and the direct IQ-TREE call gave identical unrooted tree files. Both workflows completed with warnings. See the [file hashes](../runs.tsv) and [workflow commands](../README.md#reproduce-the-check).

## Repeat with matched seeds

One pair consists of two direct IQ-TREE searches, one on A and one on B, using the same executable and numerical seed. The five pilot seeds were 24680, 30047, 55763, 83003 and 91711. Seed 24680 above is part of that pilot. The follow-up used 30 different seeds, 101 through 130. Each table below counts pairs within a build.

| Pilot build | T1 on A | T1 on B | Different trees within a pair |
| --- | ---: | ---: | ---: |
| 3.1.2 single-core | 1/5 | 0/5 | 1/5 |
| 3.1.4 with one thread | 1/5 | 1/5 | 0/5 |

| Follow-up build | T1 on A | T1 on B | Different trees within a pair |
| --- | ---: | ---: | ---: |
| 3.1.2 single-core | 8/30 | 0/30 | 8/30 |
| 3.1.4 with one thread | 8/30 | 8/30 | 0/30 |

The eight changed pairs used seeds **101, 102, 104, 108, 123, 124, 126 and 130**. On A the two builds gave the same unrooted splits at every follow-up seed. On B the builds differed at those eight seeds. The executable version and build configuration changed together, so this comparison cannot identify the mechanism.

All 140 searches reported model parameters at a boundary, which can cause numerical instability. In 113 searches IQ-TREE also flagged an unusually high number of NNI steps. The seed counts describe searches on one dataset. They do not estimate clade support or decide which trimming rule, build or biological tree is correct.

## Check the evidence offline

From the root of this checkout, run the following with Python 3.9 or later.

```sh
python3 -B docs/readme-example/matched-seeds/check.py
```

The [checker](check.py) uses only the standard library. It verifies both input pairs against the workflow hashes, finds the unique column, checks the seed grid, and reads the splits directly from [140 saved Newick trees](searches.tsv). The parser supports the five-tip layout in this table only. The tree digest covers the ASCII Newick string followed by one LF. The warning columns count occurrences in each search. Original logs are omitted because they contain machine paths. The offline check cannot authenticate those logs.

## Repeat the searches locally

The two macOS ARM64 executables used proportional DNA partitions, GTR+G and 1,000 ultrafast bootstrap replicates. The command below shows the 3.1.4 settings for one search. Use a fresh directory for each run. The 3.1.2 single-core command omits `-T 1`.

```sh
iqtree3 -s /path/to/3517.fa -st DNA -p /path/to/3517.txt -m GTR+G -B 1000 -T 1 --seed 101 --prefix fit
```

For an exact replay, supply one trusted local binary at a time. The checker verifies its SHA-256 against the recorded build, runs 70 searches in separate temporary directories and compares each unrooted tree file byte for byte. It stops at the first mismatch. The original inputs and table are read-only. A fresh replay with both recorded binaries reproduced all 140 tree files. Other builds or environments can yield different outputs.

```sh
case_dir=docs/readme-example/matched-seeds
python3 -B "$case_dir/check.py" --replay 3.1.2-single --executable /path/to/iqtree-3.1.2-single
python3 -B "$case_dir/check.py" --replay 3.1.4 --executable /path/to/iqtree-3.1.4
```

[Back to the single-run comparison](../README.md) · [Public data and workflow](../../../examples/public_4gene/README.md)
