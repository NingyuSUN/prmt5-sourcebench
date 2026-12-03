"""Automated zero-leakage, SHA-256 seal-chain, replay, and report-consistency contract tests for PRMT5 v2."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from build_cohorts_m0 import paired_cooperativity_labels
from chemistry_v2 import standardize_structure
from evaluate_locked import evaluate_all, verify_full_seal_chain
from featurize_3d import _conformer_mmff_summary
from metrics_v2 import censor_aware_concordance_index, paired_scaffold_bootstrap


def sha256_str(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_csv(rel: str) -> list[dict[str, str]]:
    with (ROOT / rel).open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


class TestZeroLeakageAndQuarantine:
    @pytest.mark.parametrize("track_rel", [
        "data/processed/track_a_structures.csv",
        "data/processed/track_b_structures.csv",
    ])
    def test_zero_cross_split_leakage_on_all_four_axes(self, track_rel: str) -> None:
        rows = load_csv(track_rel)
        by_split: dict[str, list[dict[str, str]]] = {"train": [], "validation": [], "test": []}
        for r in rows:
            by_split[r["split"]].append(r)
        assert all(len(v) > 0 for v in by_split.values())

        for s1, s2 in [("train", "validation"), ("train", "test"), ("validation", "test")]:
            for col in ("canonical_smiles", "nonisomeric_smiles", "scaffold_group", "source_family"):
                v1 = {r[col] for r in by_split[s1]}
                v2 = {r[col] for r in by_split[s2]}
                assert len(v1 & v2) == 0, f"Leakage in {track_rel} ({s1} vs {s2}) on {col}: {v1 & v2}"

    @pytest.mark.parametrize("track_rel", [
        "data/processed/track_a_structures.csv",
        "data/processed/track_b_structures.csv",
    ])
    def test_zero_overlap_with_sealed_v1_sk_246_test_set(self, track_rel: str) -> None:
        sk = json.loads((ROOT / "manifests/v1_sk_quarantine.json").read_text(encoding="utf-8"))
        assert sk["count"] == 246
        sk_iso = set(sk["iso_sha256"])
        sk_non = set(sk["noniso_sha256"])
        sk_sc = set(sk["scaffold_sha256"])

        for r in load_csv(track_rel):
            assert sha256_str(r["canonical_smiles"]) not in sk_iso
            assert sha256_str(r["nonisomeric_smiles"]) not in sk_non
            assert sha256_str(r["scaffold_group"]) not in sk_sc
            assert r["source_family"] != sk["source_family"]

    def test_test_labels_physically_excluded_from_structures_and_dev_labels(self) -> None:
        ta_s = load_csv("data/processed/track_a_structures.csv")
        tb_s = load_csv("data/processed/track_b_structures.csv")
        assert "y_coop_3x" not in ta_s[0] and "delta_p_activity" not in ta_s[0]
        assert "binary_y_le100nM" not in tb_s[0] and "p_activity" not in tb_s[0]

        ta_dev = load_csv("data/processed/track_a_dev_labels.csv")
        tb_dev = load_csv("data/processed/track_b_dev_labels.csv")
        assert {r["split"] for r in ta_dev} == {"train", "validation"}
        assert {r["split"] for r in tb_dev} == {"train", "validation"}

        ta_te = load_csv("data/processed/sealed_test_labels/track_a_test_labels.csv")
        tb_te = load_csv("data/processed/sealed_test_labels/track_b_test_labels.csv")
        assert {r["split"] for r in ta_te} == {"test"}
        assert {r["split"] for r in tb_te} == {"test"}

    def test_post2023_crystals_strictly_quarantined_from_vina_receptors(self) -> None:
        pdb_m = json.loads((ROOT / "manifests/pdb_receptors.json").read_text(encoding="utf-8"))
        for rec in pdb_m["receptors"]:
            year = int(rec["release_date"][:4])
            if year >= 2023:
                assert rec["quarantined_post2023_diagnostic_only"] is True
                assert "receptor_pdbqt" not in rec
            else:
                assert rec["quarantined_post2023_diagnostic_only"] is False

    def test_chemistry_standardization_idempotence(self) -> None:
        sample = load_csv("data/processed/track_a_structures.csv")[:25] + load_csv("data/processed/track_b_structures.csv")[:25]
        for r in sample:
            st = standardize_structure(r["canonical_smiles"])
            assert st["canonical_smiles"] == r["canonical_smiles"]
            assert st["nonisomeric_smiles"] == r["nonisomeric_smiles"]
            assert st["scaffold_group"] == r["scaffold_group"]


class TestSealChainAndTamperRejection:
    def test_live_seal_chain_passes(self) -> None:
        freeze, seal, lock = verify_full_seal_chain(ROOT)
        assert freeze["models_fitted"] is False
        assert seal["test_labels_accessed"] is False
        assert lock["test_metrics_computed"] is False

    def _copy_minimal_tree(self, tmp_path: Path) -> Path:
        sandbox = tmp_path / "repo"
        for rel_dir in ("configs", "manifests", "receipts", "scripts", "data/processed", "data/raw_curated", "data/predictions"):
            shutil.copytree(ROOT / rel_dir, sandbox / rel_dir)
        return sandbox

    def test_altered_prediction_score_rejected(self, tmp_path: Path) -> None:
        sb = self._copy_minimal_tree(tmp_path)
        p = sb / "data/predictions/sealed_predictions.csv"
        txt = p.read_text(encoding="utf-8")
        lines = txt.splitlines()
        parts = lines[1].split(",")
        parts[-1] = "0.99999999" if parts[-1] != "0.99999999" else "0.11111111"
        lines[1] = ",".join(parts)
        p.write_text("\n".join(lines) + "\n", encoding="utf-8")
        with pytest.raises(ValueError, match="Tampered sealed_predictions.csv"):
            verify_full_seal_chain(sb)

    def test_altered_protocol_yaml_rejected(self, tmp_path: Path) -> None:
        sb = self._copy_minimal_tree(tmp_path)
        p = sb / "configs/protocol_v2.yaml"
        p.write_text(p.read_text(encoding="utf-8") + "\n# unauthorized edit\n", encoding="utf-8")
        with pytest.raises(ValueError, match="Tampered frozen artifact configs/protocol_v2.yaml"):
            verify_full_seal_chain(sb)

    def test_prediction_seal_leak_flag_violation_rejected(self, tmp_path: Path) -> None:
        sb = self._copy_minimal_tree(tmp_path)
        sp = sb / "receipts/prediction_seal.json"
        d = json.loads(sp.read_text(encoding="utf-8"))
        d["test_labels_accessed"] = True
        sp.write_text(json.dumps(d, indent=2) + "\n", encoding="utf-8")
        with pytest.raises(ValueError, match="test_labels_accessed=False"):
            verify_full_seal_chain(sb)

    def test_deterministic_replay_matches_published_json_and_refuses_overwrite(self, tmp_path: Path) -> None:
        replay_dir = tmp_path / "replay_out"
        cmd = [sys.executable, str(ROOT / "scripts/evaluate_locked.py"), "--root", str(ROOT), "--output-dir", str(replay_dir)]
        res = subprocess.run(cmd, capture_output=True, text=True, check=True)
        assert "STAGE 3 LOCKED TEST EVALUATION COMPLETE" in res.stdout

        pub_metrics = json.loads((ROOT / "reports/results/final_metrics_v2.json").read_text(encoding="utf-8"))
        rep_metrics = json.loads((replay_dir / "final_metrics_v2.json").read_text(encoding="utf-8"))
        assert pub_metrics == rep_metrics

        # Second invocation to same non-empty directory must fail rather than overwrite!
        res_dup = subprocess.run(cmd, capture_output=True, text=True)
        assert res_dup.returncode != 0
        assert "refusing to overwrite" in res_dup.stderr


class TestMarkdownReportExactConsistency:
    def test_saved_metrics_and_cohort_counts_appear_accurately_in_reports(self) -> None:
        m0 = json.loads((ROOT / "manifests/m0_source_audit.json").read_text(encoding="utf-8"))
        fm = json.loads((ROOT / "reports/results/final_metrics_v2.json").read_text(encoding="utf-8"))

        ta_m2_ap3 = f"{fm['track_a']['metrics']['M2']['primary_y_coop_3x']['average_precision']:.4f}"
        ta_b1_ap3 = f"{fm['track_a']['metrics']['B1']['primary_y_coop_3x']['average_precision']:.4f}"
        ta_p0_ap3 = f"{fm['track_a']['metrics']['P0']['primary_y_coop_3x']['average_precision']:.4f}"
        tb_m2_ap = f"{fm['track_b']['metrics']['M2']['pooled_ranking']['average_precision']:.4f}"
        tb_b1_ap = f"{fm['track_b']['metrics']['B1']['pooled_ranking']['average_precision']:.4f}"
        tb_m2_ci = f"{fm['track_b']['metrics']['M2']['within_assay_concordance']['weighted_c_index']:.4f}"

        for doc_rel in ("README.md", "README.zh-CN.md", "reports/RESULTS.md", "reports/RESULTS.zh-CN.md"):
            doc_path = ROOT / doc_rel
            assert doc_path.exists(), f"Missing required report: {doc_rel}"
            txt = doc_path.read_text(encoding="utf-8")
            assert str(m0["track_a"]["splits"]["test"]["rows"]) in txt
            assert str(m0["track_b"]["splits"]["test"]["rows"]) in txt
            for metric_str in (ta_m2_ap3, ta_b1_ap3, ta_p0_ap3, tb_m2_ap, tb_b1_ap, tb_m2_ci):
                assert metric_str in txt, f"Exact metric {metric_str} missing from {doc_rel}"

        p_ap_m2_b1 = f"p = {fm['track_a']['bootstrap_2000']['ap_y_coop_3x']['paired_differences']['M2_minus_B1']['bootstrap_two_sided_p']:.3f}"
        p_auc_m2_b1 = f"p = {fm['track_a']['bootstrap_2000']['roc_auc_y_coop_3x']['paired_differences']['M2_minus_B1']['bootstrap_two_sided_p']:.3f}"
        for p_doc in (ROOT / "README.md", ROOT / "README.zh-CN.md", ROOT.parent / "README.zh-CN.md"):
            p_txt = p_doc.read_text(encoding="utf-8")
            assert p_auc_m2_b1 in p_txt, f"Expected {p_auc_m2_b1} in {p_doc}"
            assert "p = 0.033" not in p_txt and "p = 0.052" not in p_txt, f"Stale pre-fix p-value in {p_doc}"
        assert p_ap_m2_b1 in (ROOT.parent / "README.zh-CN.md").read_text(encoding="utf-8")

        rho_p0 = fm["track_a"]["metrics"]["P0"]["continuous_delta_p"]["spearman_rho_pooled"]
        fig1_svg = (ROOT / "reports/figures/fig1_cofactor_steric_switch.svg").read_text(encoding="utf-8")
        assert f"ρ={rho_p0:+.2f}" in fig1_svg


PRIVATE_MARKERS = [
    b"/" + seg + b"/" for seg in (b"home", b"mnt", b"Users")
] + [
    b"C:\\" + b"Users",
    b"seed" + b"na",
    b"ning" + b"yu",
    b"/" + b"tmp/prmt5",
]


class TestHygieneAndStatisticalContracts:
    def test_no_private_workstation_paths_in_repository(self) -> None:
        repo_root = ROOT.parent
        text_exts = {".yaml", ".yml", ".json", ".csv", ".md", ".txt", ".py", ".toml", ".svg", ".html"}
        checked = 0
        for p in sorted(repo_root.rglob("*")):
            if not p.is_file() or p.is_symlink():
                continue
            if any(part in {".git", "__pycache__", "outputs"} or part.startswith(".venv") for part in p.parts):
                continue
            if p.suffix.lower() not in text_exts:
                continue
            data = p.read_bytes()
            checked += 1
            for marker in PRIVATE_MARKERS:
                assert marker not in data, f"Leaked private path marker {marker!r} in {p.relative_to(repo_root)}"
        assert checked >= 50

    def test_paired_cooperativity_labels_respects_censored_bounds(self) -> None:
        # Left-censored SAM (< 1000 nM) vs exact MTA (= 100 nM): true SAM could be 1 nM -> straddles, must be quarantined
        y3, y10, _ = paired_cooperativity_labels("<", 100.0, "<", 1000.0)
        assert y3 is None and y10 is None

        # Left-censored SAM (< 1000 nM) vs exact MTA (= 100 nM): true ratio < 10x (y10 == 0), straddles 3.16x (y3 is None)
        y3_sam_lt, y10_sam_lt, _ = paired_cooperativity_labels("=", 100.0, "<", 1000.0)
        assert y3_sam_lt is None and y10_sam_lt == 0

        y3_sam_lt2, y10_sam_lt2, _ = paired_cooperativity_labels("=", 100.0, "<", 2000.0)
        assert y3_sam_lt2 is None and y10_sam_lt2 is None

        # Straddling left-censored MTA (< 35 nM) vs SAM = 90 nM (true ratio > 2.57x straddles 3.16x)
        y3_s1, y10_s1, _ = paired_cooperativity_labels("<", 35.0, "=", 90.0)
        assert y3_s1 is None and y10_s1 is None

        # MTA < 35 nM vs SAM = 220 nM (true ratio > 6.29x): guaranteed >= 3.16x, straddles 10x
        y3_s2, y10_s2, _ = paired_cooperativity_labels("<", 35.0, "=", 220.0)
        assert y3_s2 == 1 and y10_s2 is None

        # Doubly right-censored dead compound (MTA > 19000 nM, SAM > 95000 nM): unambiguously inactive in MTA
        y3_dead, y10_dead, _ = paired_cooperativity_labels(">", 19000.0, ">", 95000.0)
        assert y3_dead == 0 and y10_dead == 0

        # Confirmed cooperative inhibitor (MTA = 20 nM, SAM > 500 nM -> >= 25x)
        y3_pos, y10_pos, _ = paired_cooperativity_labels("=", 20.0, ">", 500.0)
        assert y3_pos == 1 and y10_pos == 1

    def test_censor_aware_concordance_excludes_coarse_interval_bins(self) -> None:
        import numpy as np

        p = np.array([7.5, 7.0, 6.2])
        s = np.array([0.9, 0.5, 0.1])
        ci_int, npairs_int = censor_aware_concordance_index(p, ["interval", "interval", "interval"], s)
        assert ci_int is None and npairs_int == 0

        ci_mix, npairs_mix = censor_aware_concordance_index(p, ["=", "interval", "="], s)
        assert ci_mix == 1.0 and npairs_mix == 1

    def test_conformer_mmff_summary_handles_empty_opt_and_failed_flag(self) -> None:
        import math
        from rdkit import Chem
        from rdkit.Chem import AllChem

        mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1B(O)O"))
        ps = AllChem.ETKDGv3()
        ps.randomSeed = 20261120
        conf_ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=3, params=ps))
        assert len(conf_ids) >= 1

        # Empty MMFF94s result list must fall back cleanly without ValueError on np.argmin([])
        energies_empty, e_min_empty, e_spread_empty, best_idx_empty = _conformer_mmff_summary(mol, conf_ids, opt_res=[])
        assert len(energies_empty) == len(conf_ids)
        assert math.isfinite(e_min_empty) and math.isfinite(e_spread_empty)
        assert 0 <= best_idx_empty < len(conf_ids)

        # Failed conformer (flag == -1) must be masked to +inf rather than 0.0 when converged conformers are > 0 kcal/mol
        energies_pos, e_min_pos, e_spread_pos, best_idx_pos = _conformer_mmff_summary(
            mol, [0, 1, 2], opt_res=[(0, 28.5), (-1, -50.0), (0, 41.0)]
        )
        assert math.isinf(energies_pos[1])
        assert best_idx_pos == 0
        assert e_min_pos == pytest.approx(28.5)
        assert e_spread_pos == pytest.approx(12.5)

    def test_paired_scaffold_bootstrap_guards_none_ties_and_zero_p(self) -> None:
        import numpy as np

        scaffolds = ["s1", "s2", "s3", "s4"]
        scores_tie = {"A": np.array([0.2, 0.4, 0.6, 0.8]), "B": np.array([0.2, 0.4, 0.6, 0.8])}
        res_tie = paired_scaffold_bootstrap(
            scaffolds, scores_tie, lambda idx, sub: float(np.mean(sub)), [("A", "B")], n_draws=50, seed=7
        )
        assert res_tie["paired_differences"]["A_minus_B"]["bootstrap_two_sided_p"] == 1.0

        scores_sep = {"A": np.array([0.9, 0.9, 0.9, 0.9]), "B": np.array([0.1, 0.1, 0.1, 0.1])}
        res_sep = paired_scaffold_bootstrap(
            scaffolds, scores_sep, lambda idx, sub: float(np.mean(sub)), [("A", "B")], n_draws=99, seed=7
        )
        p_sep = res_sep["paired_differences"]["A_minus_B"]["bootstrap_two_sided_p"]
        assert p_sep == pytest.approx(2.0 / 100.0)
        assert 0.0 < p_sep <= 1.0

        res_none = paired_scaffold_bootstrap(
            scaffolds, scores_sep, lambda idx, sub: None, [("A", "B")], n_draws=10, seed=7
        )
        assert res_none["paired_differences"]["A_minus_B"]["point_diff"] is None
        assert res_none["paired_differences"]["A_minus_B"]["bootstrap_two_sided_p"] is None

    def test_evaluate_locked_spearman_uses_exact_uncensored_pairs_only(self) -> None:
        import numpy as np
        from scipy.stats import spearmanr

        fm = json.loads((ROOT / "reports/results/final_metrics_v2.json").read_text(encoding="utf-8"))
        ta_struct = [r for r in load_csv("data/processed/track_a_structures.csv") if r["split"] == "test"]
        ta_lbl = {r["row_id"]: r for r in load_csv("data/processed/sealed_test_labels/track_a_test_labels.csv")}
        preds = [r for r in load_csv("data/predictions/sealed_predictions.csv") if r["track"] == "track_a" and r["model"] == "M2"]
        score_map = {r["row_id"]: float(r["score"]) for r in preds}

        exact_rids = [r["row_id"] for r in ta_struct if ta_lbl[r["row_id"]]["mta_rel"] == "=" and ta_lbl[r["row_id"]]["sam_rel"] == "="]
        assert len(exact_rids) == 62
        dp_exact = np.array([float(ta_lbl[rid]["delta_p_activity"]) for rid in exact_rids])
        s_exact = np.array([score_map[rid] for rid in exact_rids])
        expected_rho = float(spearmanr(dp_exact, s_exact).statistic)
        assert fm["track_a"]["metrics"]["M2"]["continuous_delta_p"]["spearman_rho_pooled"] == pytest.approx(expected_rho)

    def test_public_sanitization_addendum_matches_live_hashes(self) -> None:
        repo_root = ROOT.parent
        addendum = json.loads((ROOT / "receipts/public_sanitization_addendum.json").read_text(encoding="utf-8"))
        assert addendum["scientific_cohort_feature_and_prediction_bytes_changed"] is False
        for rel, expected_sha in addendum["immutable_scientific_artifacts_sha256"].items():
            assert sha256_file(repo_root / rel) == expected_sha, f"Immutable artifact modified: {rel}"
        for rel, entry in addendum["refreshed_bindings"].items():
            assert entry["original_pre_sanitization_sha256"] != entry["refreshed_post_sanitization_sha256"], rel
            assert sha256_file(repo_root / rel) == entry["refreshed_post_sanitization_sha256"], f"Stale addendum hash: {rel}"
