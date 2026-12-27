from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from arkhe import application
from arkhe.analysis_service import AnalysisCreationError, create_multilocus_analysis
from arkhe.bayes_seeds import (
    EARLY_MRBAYES_SEED_POLICY, initial_seed_pair, native_seed_evidence, validate_seeded_nexus,
)
from arkhe.project import ProjectGeneConfig, ProjectStore
from arkhe.workflow_schema import load_run_workflow


class NativeBayesSeedTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.store = ProjectStore(self.root / "project")
        self.store.create("Seed test", genes=(ProjectGeneConfig("16S", "input/16S.fasta", "rDNA"),))
        path = self.store.project_root / "input" / "16S.fasta"
        path.write_text(">A\nACGTACGT\n>B\nACGTTCGT\n", encoding="utf-8")

    def create_bi(self, analysis_id, seed=None):
        return create_multilocus_analysis(
            self.store, analysis_goal="bayesian_inference", analysis_id=analysis_id,
            parameters={"random_seed": seed} if seed is not None else None,
        )

    def test_explicit_seed_frozen_and_runtime_preserves_legacy_unseeded(self):
        run = self.create_bi("seeded", 24680).project_run
        frozen = load_run_workflow(run.run_dir)
        brief = frozen.resolved_parameters["mrbayes"]
        pair = initial_seed_pair(24680)
        self.assertEqual(pair, {key: brief[key] for key in pair})
        self.assertEqual(EARLY_MRBAYES_SEED_POLICY, brief["seed_initialization"])
        self.assertEqual({"seed": 24680, "swapseed": 1495833309}, pair)
        config = json.loads((run.run_dir / "run_config.json").read_text())
        self.assertEqual(brief, config["overrides"]["resolved_parameters"]["mrbayes"])
        legacy = replace(
            frozen, resolved_parameters={
                **frozen.resolved_parameters, "mrbayes": {key: value for key, value in brief.items() if key not in {*pair, "seed_initialization"}},
            }
        )
        defaults = application._phase5_runtime_defaults(frozen, self.store)["mrbayes"]
        self.assertEqual(pair, {key: defaults[key] for key in pair})
        self.assertNotIn("seed", application._phase5_runtime_defaults(legacy, self.store)["mrbayes"])
        implicit = self.create_bi("implicit").resolved_workflow
        self.assertNotIn("seed", implicit.resolved_parameters["mrbayes"])
        self.assertNotIn("seed_initialization", implicit.resolved_parameters["mrbayes"])

    def test_engine_rank_offset_is_bounded_without_changing_ml_seed_contract(self):
        for seed in (2147483647, 2147483646, 2147483639):
            with self.assertRaisesRegex(AnalysisCreationError, "MrBayes random_seed"):
                self.create_bi(f"unsupported-{seed}", seed)
        valid = self.create_bi("upper-safe", 2147483638)
        self.assertEqual(2147483638, valid.resolved_workflow.resolved_parameters["mrbayes"]["seed"])
        ml = create_multilocus_analysis(
            self.store, analysis_goal="maximum_likelihood", analysis_id="ml-upper",
            parameters={"random_seed": 2147483647},
        )
        self.assertEqual(2147483647, ml.resolved_workflow.resolved_parameters["random_seed"])

    def test_nexus_seed_pair_is_optional_and_requires_both(self):
        pair = initial_seed_pair(42)
        old = application.AnalysisConfig(
            (), ("nst=2 rates=gamma",), 1000, 20, 4, 2, 12, "fixture", "BI_log.txt",
        )
        partition = application.Partition("16S", Path("16S.fasta"), 8, 1, 8)
        unseeded = application.format_mrbayes_block([partition], old)
        seeded = application.format_mrbayes_block([partition], replace(old, **pair))
        command = f"    set seed=42 swapseed={pair['swapseed']};\n"
        self.assertIn(command, seeded)
        self.assertEqual(unseeded, seeded.replace(command, ""))
        self.assertLess(seeded.index(command), seeded.index("    mcmc;"))
        with self.assertRaisesRegex(ValueError, "both frozen seeds"):
            application.format_mrbayes_block([partition], replace(old, seed=42))

    def test_seeded_checked_nexus_places_seed_before_data_and_before_mcmc(self):

        matrix, partition = self.root / "matrix.fasta", self.root / "partitions.txt"
        matrix.write_text(">A\nACGTACGT\n>B\nACGTTCGT\n>C\nTCGTACGT\n>D\nACGAACGT\n")
        partition.write_text("DNA, 16S = 1-8\n")
        (self.root / "info.txt").write_text("Fixture metadata\n")
        pair = initial_seed_pair(42)
        settings = application.AnalysisConfig(
            (), ("nst=2 rates=gamma",), 1000, 20, 4, 2, 12, "fixture", "BI_log.txt",
            seed_initialization=EARLY_MRBAYES_SEED_POLICY, **pair,
        )
        result = application.generate_mrbayes_nexus_files(
            settings, input_matrix=matrix, partition_file=partition,
            info_file=self.root / "info.txt", output_dir=self.root / "output",
        )
        checked = result["checked_nexus"]
        original = checked.read_text()
        validate_seeded_nexus(checked, pair)
        self.assertEqual(2, original.count("set seed=42"))
        self.assertLess(original.index("set seed=42"), original.index("begin data;"))
        self.assertLess(original.rindex("set seed=42"), original.index("mcmcp "))
        checked.write_text(original.replace("set seed=42", "set seed=43", 1))
        with self.assertRaisesRegex(ValueError, "before data"):
            validate_seeded_nexus(checked, pair)
        checked.write_text(original[:original.rindex("set seed=42")] +
                           original[original.rindex("set seed=42"):].replace("set seed=42", "set seed=43", 1))
        with self.assertRaisesRegex(ValueError, "before MCMC"):
            validate_seeded_nexus(checked, pair)

    def test_native_early_evidence_needs_setup_and_late_seed_commands(self):
        log = self.root / "seeded-native.log"
        pair = {"seed": 42, "swapseed": 123}
        command = "Setting seed to 42\nSetting swapseed to 123\n"
        setup = "Seed (for generating default start values) = 42\n"
        startup = "Seed = 43\nSwapseed = 123\n"
        log.write_text(command + setup + command + startup)
        evidence = native_seed_evidence(log, pair, policy=EARLY_MRBAYES_SEED_POLICY)
        self.assertEqual("confirmed", evidence["state"])
        self.assertEqual([42], evidence["default_start_seeds"])
        self.assertEqual(pair, evidence["accepted_before_setup"])
        self.assertEqual(pair, evidence["accepted_after_setup"])
        for text, state in ((setup + command + startup, "incomplete"),
                            (command + setup + startup, "incomplete"),
                            (command + setup.replace("42", "21") + command + startup, "mismatched")):
            log.write_text(text)
            self.assertEqual(state, native_seed_evidence(log, pair, policy=EARLY_MRBAYES_SEED_POLICY)["state"])

    def test_native_conflicting_or_missing_seed_evidence_fails_closed(self):
        pair = initial_seed_pair(42)
        policy = EARLY_MRBAYES_SEED_POLICY
        command = f"Setting seed to 42\nSetting swapseed to {pair['swapseed']}\n"
        setup = "Seed (for generating default start values) = 42\n"
        startup = f"Seed = 43\nSwapseed = {pair['swapseed']}\n"
        log = self.root / "wrong.log"
        for text in (
            "Setting seed to 88\n" + command + setup + command + startup,
            command + setup + command + "Seed = 77\n" + startup,
            command + setup + command + startup.replace("43", "44", 1),
            command + setup + command + "Seed = 43\nSwapseed = 1\n",
            command + setup + command,
        ):
            with self.subTest(log=text):
                log.write_text(text)
                evidence = native_seed_evidence(log, pair, policy=policy)
                self.assertIsNotNone(application._mrbayes_setup_seed_error(evidence))

    def test_manifest_keeps_requested_and_engine_reported_seed_separate(self):
        log = self.root / "native.log"
        requested = {"seed": 42, "swapseed": 123}
        log.write_text("Seed (for generating default start values) = 400\n"
                       "Setting seed to 42\nSetting swapseed to 123\nSeed = 43\nSwapseed = 123\n")
        evidence = native_seed_evidence(log, requested)
        self.assertEqual("confirmed", evidence["state"])
        self.assertEqual({"seed": 43, "swapseed": 123}, evidence["reported_mcmc_seeds"])
        with patch.object(application, "load_manifest", return_value={}), patch.object(
            application, "record_manifest_files"
        ), patch.object(application, "write_manifest"):
            manifest = application.record_manifest_command(
                "MrBayes", ["mb", "file.nex"], "a", "b", 0, seed_evidence=evidence,
            )
        self.assertEqual(["42", "123"], manifest["random_seeds"]["MrBayes"])
        self.assertEqual(evidence, manifest["commands"][0]["seed_evidence"])
        log.write_text("Setting seed to 8\n")
        self.assertEqual("mismatched", native_seed_evidence(log, requested)["state"])
        self.assertEqual("incomplete", native_seed_evidence(self.root / "missing.log", requested)["state"])
