"""Frozen initial MrBayes seed pairs and native log evidence."""
from __future__ import annotations

import hashlib
import re
from pathlib import Path
from typing import Mapping

_MAX_SEED = 2_147_483_646
EARLY_MRBAYES_SEED_POLICY = "before_data_and_mcmc_v1"
_SEED_COMMAND = r"set\s+seed\s*=\s*(\d+)\s+swapseed\s*=\s*(\d+)\s*;"
_BLOCK = re.compile(r"(?is)\bbegin\s+mrbayes\s*;(.*?)\bend\s*;")
_DATA = re.compile(r"(?is)\bbegin\s+(?:data|characters)\s*;")


def initial_seed_pair(random_seed: int) -> dict[str, int]:
    """Map the explicit analysis seed to a distinct, stable swap seed."""
    if type(random_seed) is not int or not 1 <= random_seed <= _MAX_SEED:
        raise ValueError("MrBayes random_seed must be between 1 and 2147483646")
    digest = hashlib.sha256(f"ARKHE:MrBayes:swapseed:v1:{random_seed}".encode("ascii")).digest()
    swap_seed = int.from_bytes(digest[:8], "big") % _MAX_SEED + 1
    if swap_seed == random_seed:
        swap_seed = swap_seed % _MAX_SEED + 1
    return {"seed": random_seed, "swapseed": swap_seed}


def validate_rank_seed_headroom(seed: int, maximum_ranks: int) -> None:
    # The MPI build adds the one-based process index to the configured seed.
    limit = _MAX_SEED - maximum_ranks
    if seed > limit:
        raise ValueError(f"MrBayes random_seed must be at most {limit} for up to {maximum_ranks} ranks")


def frozen_seed_pair(settings: Mapping[str, object]) -> dict[str, int] | None:
    """Return a validated pair only when it exists in the frozen settings."""
    pair = {name: settings.get(name) for name in ("seed", "swapseed")}
    if all(value is None for value in pair.values()):
        return None
    if any(type(value) is not int or not 1 <= value <= _MAX_SEED for value in pair.values()):
        raise ValueError("MrBayes requires both frozen seeds within [1, 2147483646]")
    if pair["seed"] == pair["swapseed"]:
        raise ValueError("MrBayes seed and swapseed must differ")
    return pair


def mrbayes_seed_policy(settings: Mapping[str, object]) -> str | None:
    policy = settings.get("seed_initialization")
    if policy is None:
        return None
    if policy != EARLY_MRBAYES_SEED_POLICY or frozen_seed_pair(settings) is None:
        raise ValueError("Invalid frozen MrBayes seed initialization policy")
    return EARLY_MRBAYES_SEED_POLICY


def setup_seeded_nexus(data: str, requested: Mapping[str, int]) -> str:
    """Place a seed-only MrBayes block before the primary character data."""
    header, newline, body = data.partition("\n")
    if not newline or header.casefold() != "#nexus" or not _DATA.match(body):
        raise ValueError("Expected a NEXUS data header for MrBayes seed initialization")
    return (f"{header}\nbegin mrbayes;\n"
            f"    set seed={requested['seed']} swapseed={requested['swapseed']};\nend;\n{body}")


def mrbayes_analysis_block(text: str) -> str:
    """Recognize the analysis block, with an optional pre-data seed-only block."""
    blocks = list(_BLOCK.finditer(text))
    if len(blocks) == 1:
        return blocks[0][1]
    data = _DATA.search(text)
    if (len(blocks) == 2 and data is not None and blocks[0].end() < data.start() < blocks[1].start()
            and re.fullmatch(_SEED_COMMAND, blocks[0][1].strip(), re.I)):
        return blocks[1][1]
    raise ValueError("Expected one MrBayes analysis block and at most one pre-data seed block")


def validate_seeded_nexus(path: Path, requested: Mapping[str, int]) -> None:
    text = path.read_text(encoding="utf-8")
    analysis = mrbayes_analysis_block(text)
    blocks = list(_BLOCK.finditer(text))
    expected = (requested["seed"], requested["swapseed"])
    early = re.fullmatch(_SEED_COMMAND, blocks[0][1].strip(), re.I) if len(blocks) == 2 else None
    if not early or tuple(map(int, early.groups())) != expected:
        raise ValueError("Checked NEXUS lacks the frozen seed pair before data initialization")
    mcmc_settings = re.search(r"(?i)\bmcmcp\b", analysis)
    late = list(re.finditer(_SEED_COMMAND, analysis, re.I))
    if (len(late) != 1 or mcmc_settings is None or late[0].start() >= mcmc_settings.start()
            or tuple(map(int, late[0].groups())) != expected):
        raise ValueError("Checked NEXUS lacks the frozen seed pair before MCMC")


def native_seed_evidence(
    log_path: Path, requested: Mapping[str, int], *, policy: str | None = None,
) -> dict[str, object]:
    """Read seed acknowledgements, setup seeds and effective MCMC startup seeds."""
    accepted: dict[str, int] = {}
    accepted_before_setup: dict[str, int] = {}
    accepted_after_setup: dict[str, int] = {}
    effective: dict[str, int] = {}
    defaults_seeds: list[int] = []
    conflicting = False
    setup = re.compile(r"^\s*Setting (seed|swapseed) to (\d+)\s*$", re.IGNORECASE)
    default = re.compile(r"^\s*Seed \(for generating default start values\)\s*=\s*(\d+)\s*$", re.IGNORECASE)
    startup = re.compile(r"^\s*(seed|swapseed)\s*=\s*(\d+)\s*$", re.IGNORECASE)
    if log_path.is_file():
        with log_path.open(encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if match := setup.match(line):
                    key, value = match[1].lower(), int(match[2])
                    conflicting |= value != requested.get(key)
                    accepted[key] = value
                    if not defaults_seeds:
                        accepted_before_setup[key] = value
                    else:
                        accepted_after_setup[key] = value
                if match := default.match(line):
                    defaults_seeds.append(int(match[1]))
                if match := startup.match(line):
                    key, value = match[1].lower(), int(match[2])
                    conflicting |= key in effective and effective[key] != value
                    effective[key] = value
    state = "confirmed" if accepted == requested else "incomplete"
    if conflicting:
        state = "mismatched"
    if policy is not None:
        observed = [accepted_before_setup, accepted_after_setup]
        if defaults_seeds and defaults_seeds[0] != requested["seed"]:
            state = "mismatched"
        elif (any(stage != requested for stage in observed) or not defaults_seeds
              or not {"seed", "swapseed"} <= effective.keys()):
            state = "incomplete" if state == "confirmed" else state
        elif (effective["swapseed"] != requested["swapseed"]
              or effective["seed"] not in {requested["seed"], requested["seed"] + 1}):
            state = "mismatched"
    evidence = {
        "requested": dict(requested),
        "accepted": accepted,
        "reported_mcmc_seeds": effective,
        "state": state,
        "log_path": str(log_path),
    }
    if policy is not None:
        evidence.update(
            seed_initialization=policy,
            accepted_before_setup=accepted_before_setup,
            accepted_after_setup=accepted_after_setup,
            default_start_seeds=defaults_seeds,
        )
    return evidence
