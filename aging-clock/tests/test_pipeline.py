"""Tests on made-up data, so they run in a second with no network.

  python3 -m unittest discover tests
Add AGING_CLOCK_NETWORK=1 to also check the public databases answer.
"""
import os
import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
import clock, databases, signature  # noqa: E402


def fake(n_samples=200, n_genes=300, n_age_genes=10, seed=1):
    """Expression where only the first few genes really change with age."""
    rng = np.random.default_rng(seed)
    age = rng.uniform(25, 75, n_samples)
    x = rng.normal(8, 1, (n_genes, n_samples))
    x[:n_age_genes] += 0.02 * age          # about 15% more per decade
    x[n_age_genes:n_age_genes + 5] += 3.0 * rng.integers(0, 2, n_samples)  # batch, not age
    s = pd.DataFrame({"age": age, "female": rng.integers(0, 2, n_samples), "hardy": 0,
                      "SMTSISCH": rng.uniform(100, 1200, n_samples), "SMRIN": rng.uniform(6, 9, n_samples),
                      "donor": [f"D{i}" for i in range(n_samples)]}, index=[f"S{i}" for i in range(n_samples)])
    expr = pd.DataFrame(x, index=[f"G{i}" for i in range(n_genes)], columns=s.index)
    return expr, s


class Signature(unittest.TestCase):
    def setUp(self):
        self.expr, self.s = fake()
        self.t = signature.age_genes(self.expr, self.s)

    def test_finds_the_real_age_genes(self):
        # 200 samples and a 15%-per-decade effect: expect most of the ten, not all of them.
        hits = set(self.t[self.t["fdr"] < 0.05].index)
        self.assertGreaterEqual(len({f"G{i}" for i in range(10)} & hits), 8)

    def test_few_false_positives(self):
        false = [g for g in self.t[self.t["fdr"] < 0.05].index if int(g[1:]) >= 10]
        self.assertLessEqual(len(false), 5)

    def test_change_per_decade_matches_the_slope(self):
        row = self.t.loc["G0"]
        self.assertAlmostEqual(row["change_per_decade_pct"], (2 ** (row["slope_per_year"] * 10) - 1) * 100)
        self.assertAlmostEqual(row["slope_per_year"], 0.02, places=2)

    def test_fdr_is_never_below_the_p_value(self):
        self.assertTrue((self.t["fdr"] >= self.t["p"] - 1e-12).all())

    def test_a_gene_found_twice_appears_in_the_shared_table(self):
        other, s2 = fake(seed=2)
        shared = signature.shared({"a": self.t, "b": signature.age_genes(other, s2)})
        self.assertGreaterEqual(len({f"G{i}" for i in range(10)} & set(shared.index)), 7)
        self.assertTrue(shared.loc["G0", "same_direction"])
        self.assertEqual(shared.loc["G0", "tissues"], 2)

    def test_components_drop_the_ones_that_track_age(self):
        pcs = signature.expression_pcs(self.expr, 5, age=self.s["age"].to_numpy())
        self.assertLessEqual(pcs.shape[1], 5)
        for c in pcs:
            self.assertLess(abs(np.corrcoef(pcs[c], self.s["age"])[0, 1]), 0.3)


class Clock(unittest.TestCase):
    def setUp(self):
        self.expr, self.s = fake(n_samples=300, n_age_genes=40)
        self.trained = clock.fit(self.expr, self.s, n_genes=200)

    def test_beats_guessing_the_average_age(self):
        self.assertLess(self.trained["mae"], self.trained["baseline_mae"])

    def test_donors_are_not_in_both_halves(self):
        train = set(self.s["donor"][clock.split_donors(self.s)])
        test = set(self.s["donor"][~clock.split_donors(self.s)])
        self.assertEqual(train & test, set())

    def test_test_half_is_never_used_to_choose_the_penalty(self):
        self.assertEqual(len(self.trained["cv_mae"]), 4)
        self.assertEqual(self.trained["alpha"], min(self.trained["cv_mae"], key=self.trained["cv_mae"].get))

    def test_shuffled_ages_lose_the_signal(self):
        s = self.s.copy()
        s["age"] = np.random.default_rng(0).permutation(s["age"].to_numpy())
        shuffled = clock.fit(self.expr, s, n_genes=200)
        self.assertGreater(shuffled["mae"], self.trained["mae"])

    def test_applying_it_elsewhere_reports_missing_genes(self):
        other, s2 = fake(n_samples=120, n_age_genes=40, seed=3)
        out = clock.apply_to(self.trained, other.iloc[:150], s2)
        self.assertGreater(out["missing_genes"], 0)
        self.assertEqual(len(out["predicted"]), 120)


@unittest.skipUnless(os.environ.get("AGING_CLOCK_NETWORK"), "set AGING_CLOCK_NETWORK=1 to call the public databases")
class Databases(unittest.TestCase):
    def setUp(self):
        import databases
        self.db = databases

    def test_gene_identifiers(self):
        self.assertEqual(self.db.gene_info("CDKN2A")["entrezgene"], "1029")

    def test_open_targets_knows_the_gene(self):
        self.assertEqual(self.db.target("CDKN2A")["symbol"], "CDKN2A")

    def test_pathways_name_senescence(self):
        names = " ".join(self.db.pathways(["CDKN2A", "TP53", "CDKN1A", "LMNB1", "GLB1"])["name"]).lower()
        self.assertIn("senescence", names)


class ConnectorShapes(unittest.TestCase):
    """The parsing helpers, which are where a database's answer actually gets misread."""

    def test_labels_handles_every_shape_gwas_returns(self):
        self.assertEqual(databases._labels(None), "")
        self.assertEqual(databases._labels("Alzheimer disease"), "Alzheimer disease")
        self.assertEqual(databases._labels([{"key": "rs7412", "label": "rs7412-T"}]), "rs7412-T")
        self.assertEqual(databases._labels([{"key": "rs7412"}]), "rs7412")
        self.assertEqual(databases._labels(["a", "b"]), "a, b")


@unittest.skipUnless(os.environ.get("AGING_CLOCK_NETWORK"), "set AGING_CLOCK_NETWORK=1 to call live APIs")
class LiveConnectors(unittest.TestCase):
    """One call per database. Slow, and skipped unless asked for."""

    def test_gwas_catalog(self):
        self.assertFalse(databases.gwas_associations("APOE", size=3).empty)

    def test_clinvar(self):
        frame, total = databases.clinvar_variants("APOE", size=3)
        self.assertGreater(total, 0)
        self.assertFalse(frame.empty)

    def test_monarch(self):
        self.assertFalse(databases.monarch_associations("APOE", size=3).empty)

    def test_phenotypes(self):
        self.assertFalse(databases.phenotypes("APOE").empty)

    def test_drugs_for_gene(self):
        self.assertFalse(databases.drugs_for_gene("EGFR").empty)

    def test_chembl_target_matches_the_right_protein(self):
        record, mechanisms = databases.chembl_target("EGFR")
        self.assertEqual(record["uniprot"], "P00533")
        self.assertFalse(mechanisms.empty)

    def test_supplements(self):
        frame, _ = databases.supplements("nicotinamide riboside", size=3)
        self.assertFalse(frame.empty)

    def test_adverse_events(self):
        self.assertFalse(databases.adverse_events("metformin", size=3).empty)

    def test_aging_evidence(self):
        self.assertEqual(databases.aging_evidence("APOE")["symbol"], "APOE")

    def test_reactome(self):
        self.assertFalse(databases.reactome_pathways("APOE", size=3).empty)

    def test_physical_interactions(self):
        self.assertFalse(databases.physical_interactions("APOE", size=2).empty)
