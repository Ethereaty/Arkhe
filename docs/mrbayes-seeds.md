# Replaying a fresh MrBayes analysis

In ARKHE 0.7.1, an explicit analysis seed reached IQ-TREE but did not set the MrBayes seeds. To see the problem, run the example below on v0.7.1 and look for a seed command in the checked NEXUS. The workflow records 24680, but the file contains no such command.

New analysis-first runs with an explicit random_seed and a Bayesian goal (bayesian_inference or ml_bi) now freeze a seed and a deterministic swap seed in workflow.resolved.json. The checked NEXUS sets both before the data block and again before mcmcp. ARKHE checks the commands and compares the native startup messages with the frozen pair. Inspect the MrBayes command's seed_evidence in manifest.json. Missing or conflicting confirmation fails the step. Existing unseeded workflows and new analyses without an explicit seed retain their previous behaviour.

## Minimal check with the public four-gene example

Use the [example setup](../examples/public_4gene/README.md) and a validated MrBayes installation. From the repository root, choose a fresh project directory for each repeat.

```bash
cat > seeds.json <<'JSON'
{"random_seed":24680,"iqtree":{"model":"GTR+G","ufboot":1000},"mrbayes":{"ngen":1000,"samplefreq":20,"diagnfreq":100,"nruns":2,"nchains":4,"burninfrac":0.25}}
JSON
E=examples/public_4gene/frozen_inputs/inputs
arkhe analysis new --type multilocus_phylogeny --goal ml_bi --create-project \
    --project-root demo-seeds --analysis-id demo --parameters seeds.json \
    --input COI=$E/COI.fasta --input 16S=$E/16S.fasta \
    --input 18S=$E/18S.fasta --input 28S=$E/28S.fasta \
    --genetic-code 9 --outgroup Cestoplana_rubrocincta --resource-preset CUSTOM_1
arkhe analysis resume demo --project-root demo-seeds --non-interactive
cd demo-seeds/runs/demo
grep -i seed 08_mrbayes/*_checked.nex
grep -i seed 08_mrbayes/parallel.stdout.log
```

The example requests seed 24680 and swap seed 1495833309. On the tested MrBayes 3.2.7a ARM parallel build with one process, the first model setup reported 24680 and sampling reported 24681 and 1495833309. The manifest distinguishes requested and reported values. Use seeds between 1 and 2147483646 minus the total number of chains across runs to leave room for process offsets.

## What the replay checks

We held the five-taxon, 3,517-site matrix, model, chain settings and executable fixed. Each of three fresh starts per condition produced two parameter and two tree files. We compared all 51 generation rows per file (0 through 1,000 in steps of 20), excluding timestamps and run identifiers.

| Input to the same executable | Distinct parameter traces per run | Distinct tree traces per run |
| --- | --- | --- |
| Original unseeded NEXUS from 0.7.1 | 3, 3 | 3, 3 |
| Experimental control with both seeds set only before mcmcp | 3, 3 | 3, 3 |
| Both seeds set before data and again before mcmcp | 1, 1 | 1, 1 |

The middle row is a manual control. To reproduce it, remove only the first seed block from a copy of the fixed NEXUS. Run each input with mb in separate empty directories and allow at least a second between launches. Unseeded results may vary. Three independent workflow launches with the fix also matched the last row, with warnings retained.

These short runs check execution only. They do not establish convergence, the correct biological tree, exact checkpoint continuation or reproducibility across builds and process counts. Repeating a seed does not provide independent statistical replicates.
