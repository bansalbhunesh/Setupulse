from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

import numpy as np


ENGINE = Path(__file__).resolve().parents[1]
ROOT = ENGINE.parent
sys.path.insert(0, str(ENGINE))

import setupulse_engine as engine


class DetectorTests(unittest.TestCase):
    def test_published_monitoring_thresholds(self) -> None:
        self.assertEqual(engine.paper_monitoring_score(0.10, 2), 0.2)
        self.assertEqual(engine.paper_monitoring_score(0.35, 11), 0.6)
        self.assertEqual(engine.paper_monitoring_score(0.85, 6), 1.0)

    def test_known_injection_is_detected_but_flat_profile_is_not(self) -> None:
        chainage = np.arange(0.0, 500.0, 20.0)
        profiles = [
            engine.Profile(
                label=f"pair-{index}",
                orbit="Descending",
                chainage_m=chainage,
                residual_local_mm=np.zeros_like(chainage),
                coherence=np.full_like(chainage, 0.5),
                control_sigma_mm=4.0,
            )
            for index in range(2)
        ]
        parameters = engine.DetectorParameters(0.35, 2.0, 10.0, 4)
        self.assertFalse(engine.evaluate_center(profiles, 250.0, parameters)["detected"])
        self.assertTrue(
            engine.evaluate_center(
                profiles,
                250.0,
                parameters,
                injection_center=250.0,
                injection_amplitude=20.0,
            )["detected"]
        )

    def test_split_is_stable(self) -> None:
        self.assertEqual(engine.stable_split("osm-123"), engine.stable_split("osm-123"))


class GeneratedArtifactTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.payload = json.loads(
            (ROOT / "SetuPulse_validation_results.json").read_text(encoding="utf-8")
        )

    def test_population_and_real_cases_are_present(self) -> None:
        self.assertEqual(self.payload["inventory_summary"]["osm_bridge_ways"], 2988)
        self.assertEqual(
            self.payload["operational_validation"]["requested_units"], 24
        )

    def test_catalog_and_weather_provenance(self) -> None:
        self.assertEqual(
            self.payload["nisar_catalog_completeness"]["status"],
            "COMPLETE_ALL_CATALOGUED_PRODUCTS_USED",
        )
        self.assertEqual(self.payload["weather_context"]["status"], "available")

    def test_held_out_false_alert_rate_is_reported(self) -> None:
        row = next(
            item
            for item in self.payload["detector_validation"]["held_out_recovery_curve"]
            if item["injection_amplitude_mm"] == 20.0
        )
        self.assertGreater(row["negative_controls"], 20)
        self.assertLessEqual(row["false_positive_rate"], 0.05)
        self.assertGreater(row["injected_trials"], 20)

    def test_no_safety_claim(self) -> None:
        self.assertIn("not a bridge safety assessment", self.payload["claim_boundary"])


if __name__ == "__main__":
    unittest.main()
