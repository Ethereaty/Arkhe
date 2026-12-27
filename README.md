# ARKHE Studio · From FASTA files to a reviewed tree

[**Download the English tutorial**](https://raw.githubusercontent.com/Ethereaty/arkhe/c3fc1ca4e4f29a80e05d13ff3c4c3217fbdb5cb0/Arkhe-Studio-Tutorial.mp4) · [English captions](https://raw.githubusercontent.com/Ethereaty/arkhe/c3fc1ca4e4f29a80e05d13ff3c4c3217fbdb5cb0/Arkhe-Studio-Tutorial.en.srt) · [Project home](https://github.com/Ethereaty/arkhe/tree/main)

[![ARKHE Studio tutorial covering four markers, five samples and twenty sequence records](Cover.jpg)](https://raw.githubusercontent.com/Ethereaty/arkhe/c3fc1ca4e4f29a80e05d13ff3c4c3217fbdb5cb0/Arkhe-Studio-Tutorial.mp4)

**Development preview · 0.8.0.dev3**

This recording shows the Studio interface under development. The [v0.7.1 release](https://github.com/Ethereaty/arkhe/releases/tag/v0.7.1) provides the command-line workflow. This branch contains the tutorial only.

Follow five marine flatworm samples from four FASTA files to a tree you can inspect, edit and export. If you already have an alignment, skip to **04:39** for a separate example using a published fern dataset.

## Chapters

| Start | Task |
| --- | --- |
| 00:03 | Create a local project and import sequences and a sample table |
| 00:27 | Match sample IDs, check marker coverage and review warnings |
| 00:52 | Set up IQ-TREE and a short MrBayes test |
| 01:23 | Read the convergence warning and inspect branch labels |
| 01:41 | Rotate a node, fold a clade and save a separate tree version |
| 02:02 | Trace a pair of samples from the distance matrix to the tree and alignment |
| 02:33 | Compare individual marker trees with the combined tree |
| 02:55 | Test seven analysis settings across three random seeds |
| 03:37 | Check the sequences against archived records |
| 04:10 | Verify a saved run and open the exported HTML report offline |
| 04:39 | Match tip labels and compare a new search with a published tree |

## Reading the examples

The **1,000-generation MrBayes run did not converge**. It demonstrates how to check the pipeline and find a warning. Do not draw biological conclusions from that run. The counts in the sensitivity table show how often a split appeared across searches. Bootstrap support is a separate measure.

The four-marker example uses 20 public [European Nucleotide Archive](https://www.ebi.ac.uk/ena/browser/home) records for 16S, 18S, 28S and COI. The source check found 15 full matches and five exact fragments.

The fern alignment and reference tree come from [Pham, Li and Dong (2022)](https://doi.org/10.3897/phytokeys.194.80129) and their [archived data](https://zenodo.org/records/7644184) ([CC0](https://creativecommons.org/publicdomain/zero/1.0/)). After one label mismatch was reviewed, the search recovered 57 of 58 reference splits across 61 shared tips. The tutorial uses its own search settings.

## Recording

The MP4 runs for 5 minutes 34 seconds and includes chapter markers, synthetic English narration and on-screen instructions. The optional SRT follows the narration. Save it beside the MP4 and select it in your player. The recording omits system file dialogs, shortens the fern search and displays file controls in English. Local paths are hidden.

SHA-256 for the MP4

`7aef542c1779455ef330b0e0d53004091330fe147877bfb048fb5a39bbd8b805`
