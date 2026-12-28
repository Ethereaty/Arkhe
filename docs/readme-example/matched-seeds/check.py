"""Recount this five-tip example using Python 3.9+. Native searches are opt-in."""

import argparse
import csv
import hashlib
import itertools
import re
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REFERENCE = HERE.parents[2] / "examples/public_4gene/reference_outputs"
INPUTS = {
    3516: (REFERENCE / "combined_multigene.fasta", REFERENCE / "partitions.txt"),
    3517: (HERE / "3517.fa", HERE / "3517.txt"),
}
BUILDS = {
    "3.1.2-single": "1da4a25116e45ac85564efe1723d749f2a5b5d48b30e2c41675db31d0a6f1cd8",
    "3.1.4": "c5bc5423664cde56253cf58c8c07dfce86fec8177daf55c50d799e275d0b7a9f",
}
PILOT = (24680, 30047, 55763, 83003, 91711)
FOLLOWUP = tuple(range(101, 131))
CHANGED = [101, 102, 104, 108, 123, 124, 126, 130]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def read_inputs():
    runs = table(HERE.parent / "runs.tsv")
    require([int(r["sites"]) for r in runs] == list(INPUTS), "Unexpected workflow rows")
    matrices = []
    for run in runs:
        n = int(run["sites"])
        fasta, partitions = INPUTS[n]
        for path, field in (
            (fasta, "alignment_sha256"),
            (partitions, "partition_sha256"),
        ):
            require(
                digest(path.read_bytes()) == run[field], f"Changed input: {path.name}"
            )
        records = {}
        for block in fasta.read_text(encoding="ascii").split(">")[1:]:
            name, *chunks = block.splitlines()
            seq = "".join(chunks)
            require(name not in records and len(seq) == n, f"Invalid row: {name}")
            records[name] = seq
        require(len(records) == 5, "Expected five taxa")
        matrices.append(records)
        require(
            partitions.read_text(encoding="ascii").splitlines()
            == [
                "DNA, 16S = 1-319",
                "DNA, 18S = 320-2024",
                f"DNA, 28S = 2025-{n - 417}",
                f"DNA, COI = {n - 416}-{n}",
            ],
            "Unexpected marker coordinates",
        )
    a, b = matrices
    require(list(a) == list(b), "Taxon order differs")
    positions = [
        i + 1 for i in range(3517) if all(b[k][:i] + b[k][i + 1 :] == a[k] for k in a)
    ]
    require(positions == [2306], "Expected a unique extra column at 2306")
    require([b[k][2305] for k in b] == ["T", "T", "T", "T", "K"], "Site calls differ")
    print("One extra column: 2306 in B, position 282 within trimmed 28S (T T T T K).")
    return runs, set(a)


def split(tree, taxa):
    # Only the recorded five-tip layout is supported. The two-tip sides
    # of the unrooted splits are {a,e} and {b,c}, regardless of rooting.
    simple = re.sub(r":[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?", "", tree)
    match = re.fullmatch(
        r"\((\w+),\(\((\w+),(\w+)\)(\d+),(\w+)\)(\d+),(\w+)\);", simple
    )
    require(match, "Unexpected Newick layout")
    a, b, c, support, d, _, e = match.groups()
    require({a, b, c, d, e} == taxa, "Tree tip set differs from FASTA")
    require(
        {a, e} == {"Amemiyaia_pacifica", "Discocelis_sp_YO_2019"},
        "Shared split changed",
    )
    partners = {b, c} - {"Ceratoplana_sp_n_JR_2020"}
    labels = {"Echinoplana_celerrima": "T1", "Cestoplana_rubrocincta": "T2"}
    require(len(partners) == 1 and partners <= labels.keys(), "Unknown second split")
    return labels[partners.pop()], int(support)


def recount():
    runs, taxa = read_inputs()
    trees, results = {}, {}
    unusual = 0
    for row in table(HERE / "searches.tsv"):
        key = row["build"], int(row["sites"]), int(row["seed"])
        require(key not in trees, f"Repeated search: {key}")
        raw = (row["newick"] + "\n").encode("ascii")
        require(digest(raw) == row["tree_sha256"], f"Tree hash mismatch: {key}")
        require(int(row["boundary_warnings"]) > 0, f"Missing boundary warning: {key}")
        unusual += int(row["nni_warnings"]) > 0
        trees[key] = raw
        results[key] = split(row["newick"], taxa)
    grid = set(itertools.product(BUILDS, INPUTS, PILOT + FOLLOWUP))
    require(trees.keys() == grid, "Incomplete or unexpected seed grid")
    require(unusual == 113, "NNI warning total differs")
    for run, expected in zip(runs, [("T1", 54), ("T2", 44)]):
        key = "3.1.2-single", int(run["sites"]), 24680
        require(results[key] == expected, f"README split or support differs: {key}")
        require(
            digest(trees[key])
            == run["pipeline_tree_sha256"]
            == run["direct_tree_sha256"],
            f"README tree hash differs: {key}",
        )
    for build in BUILDS:
        for label, seeds in (("pilot", PILOT), ("follow-up", FOLLOWUP)):
            counts = [
                sum(results[build, n, s][0] == "T1" for s in seeds) for n in INPUTS
            ]
            changes = [
                s
                for s in seeds
                if results[build, 3516, s][0] != results[build, 3517, s][0]
            ]
            expected = [24680] if label == "pilot" else CHANGED
            single = build == "3.1.2-single"
            require(
                changes == (expected if single else []), f"Unexpected changes: {build}"
            )
            require(
                counts == [len(expected), 0 if single else len(expected)],
                "T1 count differs",
            )
            print(
                f"{build} {label}: T1 counts A/B {counts}, changed {len(changes)}/{len(seeds)} {changes}"
            )
    for seeds, expected in ((PILOT, [24680]), (FOLLOWUP, CHANGED)):
        for n in INPUTS:
            different = [
                seed
                for seed in seeds
                if results["3.1.2-single", n, seed][0] != results["3.1.4", n, seed][0]
            ]
            require(
                different == ([] if n == 3516 else expected),
                f"Unexpected cross-build differences for {n} sites",
            )
            print(
                f"{n} sites, changed across builds: {len(different)}/{len(seeds)} {different}"
            )
    print(
        "Verified 140 trees. Boundary warnings in 140 searches, unusual NNI counts in 113."
    )
    return trees


def replay(build, executable, trees):
    binary = Path(executable).resolve(strict=True)
    require(
        digest(binary.read_bytes()) == BUILDS[build],
        "Executable differs from the recorded build",
    )
    threads = ["-T", "1"] if build == "3.1.4" else []
    for n, seed in itertools.product(INPUTS, PILOT + FOLLOWUP):
        fasta, parts = INPUTS[n]
        args = [
            str(binary),
            "-s",
            str(fasta),
            "-st",
            "DNA",
            "-p",
            str(parts),
            "-m",
            "GTR+G",
            "-B",
            "1000",
            *threads,
            "--seed",
            str(seed),
            "--prefix",
            "fit",
        ]
        with tempfile.TemporaryDirectory() as work:
            subprocess.run(args, cwd=work, check=True, stdout=subprocess.DEVNULL)
            observed = (Path(work) / "fit.treefile").read_bytes()
            require(
                observed == trees[build, n, seed],
                f"Tree bytes differ: {build}, {n}, {seed}",
            )
    print(f"{build}: all 70 native tree files match the recorded bytes.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--replay", choices=BUILDS, help="Run 70 searches for this exact build"
    )
    parser.add_argument("--executable", help="Path to a trusted local IQ-TREE binary")
    args = parser.parse_args()
    if bool(args.replay) != bool(args.executable):
        parser.error("Supply --replay and --executable together")
    archived = recount()
    if args.replay:
        replay(args.replay, args.executable, archived)
