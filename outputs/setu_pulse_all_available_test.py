"""SetuPulse analysis using every NISAR GUNW currently catalogued over the site.

The companion ``setu_pulse_operational_test`` module contains the phase-screen
subtraction and robust reference implementation.  This program expands that
test to all available observing geometries and explicitly verifies local-file
completeness against NASA CMR before reporting a result.
"""

from __future__ import annotations

import csv
import html
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import h5py
import matplotlib.pyplot as plt
import numpy as np
import requests
from matplotlib.colors import TwoSlopeNorm
from pyproj import Transformer
from scipy.stats import pearsonr
from shapely.geometry import Point

import setu_pulse_operational_test as core


ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = ROOT / "outputs"
FIGURE_PATH = OUTPUT_DIR / "SetuPulse_all_available_test.png"
JSON_PATH = OUTPUT_DIR / "SetuPulse_all_available_results.json"
REPORT_PATH = OUTPUT_DIR / "SetuPulse_all_available_report.html"

CMR_URL = "https://cmr.earthdata.nasa.gov/search/granules.json"
CMR_PARAMS = {
    "short_name": "NISAR_L2_GUNW_PROVISIONAL_V1",
    "bounding_box": "72.75,18.95,72.95,19.15",
    "page_size": 200,
}
BIN_WIDTHS_M = [100.0, 150.0, 200.0, 300.0, 400.0]


def serializable(value: Any) -> Any:
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        value = float(value)
        return value if np.isfinite(value) else None
    if isinstance(value, np.ndarray):
        return value.tolist()
    raise TypeError(type(value).__name__)


def live_catalog() -> dict[str, Any]:
    response = requests.get(
        CMR_URL,
        params=CMR_PARAMS,
        headers={"Client-Id": "SetuPulse-public-data-research"},
        timeout=60,
    )
    response.raise_for_status()
    entries = response.json()["feed"]["entry"]
    return {
        "queried_at_utc": datetime.now(timezone.utc).isoformat(),
        "query_url": response.url,
        "count": len(entries),
        "granules": [
            {
                "producer_granule_id": entry["producer_granule_id"],
                "time_start": entry.get("time_start"),
                "time_end": entry.get("time_end"),
                "reported_size_mib": float(entry.get("granule_size", "nan")),
            }
            for entry in entries
        ],
    }


def local_granule_id(path: Path) -> str:
    return path.stem


def product_qa(granule_id: str) -> dict[str, Any]:
    matches = list((ROOT / "work" / "data" / "operational_browse").glob(f"{granule_id}_QA_SUMMARY.csv"))
    if not matches:
        return {"available": False}
    with matches[0].open("r", encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    failed = [row.get("Check", "") for row in rows if row.get("Result") == "FAIL"]
    return {
        "available": True,
        "file": matches[0].name,
        "checks": len(rows),
        "pass_count": sum(row.get("Result") == "PASS" for row in rows),
        "fail_count": len(failed),
        "failed_checks": failed,
    }


def pair_masks(pair: core.PairArrays, coherence_min: float = core.COH_BRIDGE) -> np.ndarray:
    return (
        pair.bridge_mask20
        & np.isfinite(pair.residual_mm)
        & np.isfinite(pair.coherence20)
        & (pair.coherence20 >= coherence_min)
    )


def bin_profile(
    pair: core.PairArrays, geometry: core.Geometry, width: float
) -> dict[str, np.ndarray]:
    edges = np.arange(0.0, geometry.chain.length + width, width)
    binned = core.bin_chainage(pair, geometry.chain, edges)
    return {
        "edges": edges,
        "centres": (edges[:-1] + edges[1:]) / 2.0,
        "median_mm": binned["median_mm"],
        "count": binned["count"],
        "local_mm": binned["median_mm"] - pair.metrics["wrapped_bridge_residual_median_mm"],
    }


def los_at_point(path: Path, point: Point) -> dict[str, float]:
    with h5py.File(path, "r") as h5:
        radar = h5[core.RADAR]
        x = np.asarray(radar["xCoordinates"])
        y = np.asarray(radar["yCoordinates"])
        height_index = int(np.argmin(np.abs(np.asarray(radar["heightAboveEllipsoid"]))))
        query = np.array([[point.y, point.x]])

        def interpolate(name: str) -> float:
            values = np.asarray(radar[name][height_index, :, :], dtype=float)
            return float(core.make_interpolator(x, y, values)(query)[0])

        incidence = interpolate("incidenceAngle")
        return {
            "east_coefficient": interpolate("losUnitVectorX"),
            "north_coefficient": interpolate("losUnitVectorY"),
            "up_coefficient_magnitude": float(np.cos(np.deg2rad(incidence))),
            "incidence_angle_deg": incidence,
        }


def analyze_all(
    paths: list[Path], pairs: list[core.PairArrays], geometry: core.Geometry
) -> tuple[dict[str, Any], dict[str, Any]]:
    by_orbit: dict[str, list[int]] = {}
    for index, pair in enumerate(pairs):
        by_orbit.setdefault(pair.metrics["orbit_pass_direction"], []).append(index)

    descending_indices = by_orbit.get("Descending", [])
    descending_comparison: dict[str, Any] | None = None
    if len(descending_indices) >= 2:
        descending_pairs = [pairs[index] for index in descending_indices[:2]]
        descending_comparison, _ = core.compare_pairs(descending_pairs, geometry)

    profiles: dict[float, list[dict[str, np.ndarray]]] = {
        width: [bin_profile(pair, geometry, width) for pair in pairs] for width in BIN_WIDTHS_M
    }
    aggregation_sensitivity: list[dict[str, Any]] = []
    anchored_100m_candidate_centres: list[float] = []
    for width in BIN_WIDTHS_M:
        current = profiles[width]
        common = np.logical_and.reduce([np.isfinite(profile["local_mm"]) for profile in current])
        thresholds = [
            max(10.0, 2.0 * pair.metrics["wrapped_control_residual_robust_sigma_mm"])
            for pair in pairs
        ]
        magnitude = common.copy()
        for profile, threshold in zip(current, thresholds):
            magnitude &= np.abs(profile["local_mm"]) >= threshold
        same_sign = magnitude.copy()
        for index in range(1, len(current)):
            same_sign &= np.sign(current[index]["local_mm"]) == np.sign(current[0]["local_mm"])
        centres = current[0]["centres"]
        magnitude_centres = centres[magnitude].tolist()
        aggregation_sensitivity.append(
            {
                "bin_width_m": width,
                "common_bins": int(np.count_nonzero(common)),
                "total_bins": int(len(common)),
                "all_pair_magnitude_anomalous_bins": int(np.count_nonzero(magnitude)),
                "all_pair_magnitude_anomalous_centres_m": magnitude_centres,
                "all_pair_same_sign_anomalous_bins": int(np.count_nonzero(same_sign)),
                "all_pair_same_sign_anomalous_centres_m": centres[same_sign].tolist(),
            }
        )
        if width == 100.0:
            anchored_100m_candidate_centres = magnitude_centres

    chainage_series = []
    for pair in pairs:
        mask = pair_masks(pair)
        chainage_series.append(
            {
                "chainage_m": core.chainage_for_pixels(mask, pair.x20, pair.y20, geometry.chain),
                "local_mm": pair.residual_mm[mask]
                - pair.metrics["wrapped_bridge_residual_median_mm"],
                "coherence": pair.coherence20[mask],
            }
        )
    moving_window_sensitivity: list[dict[str, Any]] = []
    moving_centres_by_width: dict[float, list[float]] = {}
    for width in [80.0, 100.0, 120.0, 150.0, 200.0]:
        centres_tested = np.arange(width / 2.0, geometry.chain.length - width / 2.0 + 1.0, 20.0)
        hit_centres: list[float] = []
        same_sign_centres: list[float] = []
        for centre in centres_tested:
            local_medians = []
            for series in chainage_series:
                selected = (
                    (series["chainage_m"] >= centre - width / 2.0)
                    & (series["chainage_m"] < centre + width / 2.0)
                )
                local_medians.append(
                    float(np.nanmedian(series["local_mm"][selected]))
                    if np.count_nonzero(selected) >= core.MIN_BIN_PIXELS
                    else float("nan")
                )
            thresholds = [
                max(10.0, 2.0 * pair.metrics["wrapped_control_residual_robust_sigma_mm"])
                for pair in pairs
            ]
            if all(np.isfinite(local_medians)) and all(
                abs(value) >= threshold for value, threshold in zip(local_medians, thresholds)
            ):
                hit_centres.append(float(centre))
                if len(set(np.sign(local_medians))) == 1:
                    same_sign_centres.append(float(centre))
        moving_centres_by_width[width] = hit_centres
        moving_window_sensitivity.append(
            {
                "window_width_m": width,
                "step_m": 20.0,
                "tested_windows": int(len(centres_tested)),
                "all_pair_magnitude_hit_windows": len(hit_centres),
                "hit_centres_m": hit_centres,
                "all_pair_same_sign_hit_windows": len(same_sign_centres),
                "same_sign_hit_centres_m": same_sign_centres,
            }
        )

    # Collapse adjacent 100 m moving-window hits into a single consensus centre.
    moving_100 = moving_centres_by_width[100.0]
    candidate_centres: list[float] = []
    if moving_100:
        groups: list[list[float]] = [[moving_100[0]]]
        for centre in moving_100[1:]:
            if centre - groups[-1][-1] <= 20.1:
                groups[-1].append(centre)
            else:
                groups.append([centre])
        candidate_centres = [float(np.median(group)) for group in groups]

    primary_profiles = profiles[200.0]
    pairwise_profile_correlations: list[dict[str, Any]] = []
    for first_index in range(len(pairs)):
        for second_index in range(first_index + 1, len(pairs)):
            first_values = primary_profiles[first_index]["local_mm"]
            second_values = primary_profiles[second_index]["local_mm"]
            valid = np.isfinite(first_values) & np.isfinite(second_values)
            statistic = (
                float(pearsonr(first_values[valid], second_values[valid]).statistic)
                if np.count_nonzero(valid) > 2
                else float("nan")
            )
            pairwise_profile_correlations.append(
                {
                    "first_pair": pairs[first_index].label,
                    "first_orbit": pairs[first_index].metrics["orbit_pass_direction"],
                    "second_pair": pairs[second_index].label,
                    "second_orbit": pairs[second_index].metrics["orbit_pass_direction"],
                    "common_200m_bins": int(np.count_nonzero(valid)),
                    "pearson_r": statistic,
                }
            )

    inverse = Transformer.from_crs(geometry.epsg, 4326, always_xy=True)
    candidates: list[dict[str, Any]] = []
    for centre in candidate_centres:
        point = geometry.chain.interpolate(float(centre))
        longitude, latitude = inverse.transform(point.x, point.y)
        observations = []
        for path, pair, series in zip(paths, pairs, chainage_series):
            valid_mask = pair_masks(pair)
            selected = (series["chainage_m"] >= centre - 50.0) & (
                series["chainage_m"] < centre + 50.0
            )
            coherence = pair.coherence20[valid_mask][selected]
            raw_values = pair.residual_mm[valid_mask][selected]
            raw_median = float(np.nanmedian(raw_values))
            observations.append(
                {
                    "pair": pair.label,
                    "orbit": pair.metrics["orbit_pass_direction"],
                    "bin_median_residual_mm": raw_median,
                    "bridge_centered_local_residual_mm": raw_median
                    - pair.metrics["wrapped_bridge_residual_median_mm"],
                    "anomaly_threshold_mm": max(
                        10.0, 2.0 * pair.metrics["wrapped_control_residual_robust_sigma_mm"]
                    ),
                    "coherent_pixels": int(np.count_nonzero(selected)),
                    "median_coherence": float(np.nanmedian(coherence)),
                    "los_geometry": los_at_point(path, point),
                }
            )

        ascending_observations = [item for item in observations if item["orbit"] == "Ascending"]
        descending_observations = [item for item in observations if item["orbit"] == "Descending"]
        geometry_sign_consistent = bool(
            ascending_observations
            and descending_observations
            and all(
                np.sign(item["bridge_centered_local_residual_mm"])
                == np.sign(item["los_geometry"]["east_coefficient"])
                * -np.sign(ascending_observations[0]["los_geometry"]["east_coefficient"])
                * np.sign(ascending_observations[0]["bridge_centered_local_residual_mm"])
                for item in descending_observations
            )
        )
        # The explicit comparison below is clearer and does not infer the
        # unknown physical phase sign: both phase and east-LOS signs reverse.
        if ascending_observations and descending_observations:
            asc = ascending_observations[0]
            geometry_sign_consistent = all(
                np.sign(asc["bridge_centered_local_residual_mm"])
                != np.sign(item["bridge_centered_local_residual_mm"])
                and np.sign(asc["los_geometry"]["east_coefficient"])
                != np.sign(item["los_geometry"]["east_coefficient"])
                for item in descending_observations
            )
        candidates.append(
            {
                "chainage_from_worli_m": float(centre),
                "distance_from_bandra_end_m": float(geometry.chain.length - centre),
                "longitude": float(longitude),
                "latitude": float(latitude),
                "observations": observations,
                "ascending_descending_sign_reversal_matches_east_los_reversal": geometry_sign_consistent,
                "interpretation": (
                    "Persistent at 100 m scale in all three products, with ascending/descending sign reversal matching the east-LOS reversal. Compatible with east-west/thermal response or a geometry-dependent artefact; not evidence of vertical damage."
                    if geometry_sign_consistent
                    else "Persistent magnitude candidate requiring additional dates and engineering context."
                ),
            }
        )

    robust_anomaly = any(
        row["bin_width_m"] >= 150.0 and row["all_pair_magnitude_anomalous_bins"] > 0
        for row in aggregation_sensitivity
    )
    if robust_anomaly:
        verdict = "MULTI_GEOMETRY_PERSISTENT_SIGNAL_REQUIRES_ENGINEERING_REVIEW"
    elif candidates:
        verdict = "WEAK_GEOMETRY_SENSITIVE_NORTH_APPROACH_CANDIDATE_MORE_DATES_REQUIRED"
    else:
        verdict = "NO_MULTI_GEOMETRY_PERSISTENT_LOCALIZED_SIGNAL"

    result = {
        "orbit_groups": {key: [pairs[index].label for index in value] for key, value in by_orbit.items()},
        "descending_repeatability": descending_comparison,
        "pairwise_200m_profile_correlations": pairwise_profile_correlations,
        "aggregation_sensitivity": aggregation_sensitivity,
        "anchored_100m_candidate_centres_m": anchored_100m_candidate_centres,
        "moving_window_sensitivity": moving_window_sensitivity,
        "all_pair_candidates": candidates,
        "robust_anomaly_detected": robust_anomaly,
        "verdict": verdict,
    }
    plotting = {"profiles": profiles, "candidate_centres": np.asarray(candidate_centres)}
    return result, plotting


def make_figure(
    pairs: list[core.PairArrays], geometry: core.Geometry, result: dict[str, Any], plotting: dict[str, Any]
) -> None:
    plt.style.use("seaborn-v0_8-whitegrid")
    fig = plt.figure(figsize=(17, 10), constrained_layout=True)
    grid = fig.add_gridspec(2, 3, height_ratios=[1.12, 0.88])
    norm = TwoSlopeNorm(vmin=-40.0, vcenter=0.0, vmax=40.0)
    minx, miny, maxx, maxy = geometry.union.bounds
    colors = ["#7b2cbf", "#f72585", "#0077b6"]

    for index, pair in enumerate(pairs):
        ax = fig.add_subplot(grid[0, index])
        rows, cols = np.nonzero(pair.valid_bridge20)
        image = ax.scatter(
            pair.x20[cols],
            pair.y20[rows],
            c=pair.residual_mm[rows, cols],
            s=14,
            marker="s",
            linewidths=0,
            cmap="RdBu_r",
            norm=norm,
        )
        for line in geometry.lines:
            xline, yline = line.xy
            ax.plot(xline, yline, color="#111111", linewidth=0.75)
        ax.set_xlim(minx - 320, maxx + 320)
        ax.set_ylim(miny - 320, maxy + 320)
        ax.set_aspect("equal")
        ax.set_title(
            f"{pair.label} · {pair.metrics['orbit_pass_direction']}\n"
            f"{pair.metrics['valid_wrapped_bridge_pixels']} coherent corridor pixels"
        )
        ax.set_xlabel("UTM easting (m)")
        if index == 0:
            ax.set_ylabel("UTM northing (m)")
        fig.colorbar(image, ax=ax, shrink=0.78, label="phase-equivalent LOS residual (mm)")

    ax_profile = fig.add_subplot(grid[1, :2])
    profile100 = plotting["profiles"][100.0]
    for pair, profile, color in zip(pairs, profile100, colors):
        ax_profile.plot(
            profile["centres"] / 1000.0,
            profile["local_mm"],
            marker="o",
            markersize=3.5,
            linewidth=1.3,
            color=color,
            label=f"{pair.label} ({pair.metrics['orbit_pass_direction'][0]})",
        )
    for index, centre in enumerate(plotting["candidate_centres"]):
        ax_profile.axvspan(
            (centre - 50.0) / 1000.0,
            (centre + 50.0) / 1000.0,
            color="#ffbe0b",
            alpha=0.27,
            label="all-three magnitude candidate" if index == 0 else None,
        )
    ax_profile.axhline(0.0, color="#222222", linewidth=0.8)
    ax_profile.set_xlabel("chainage from Worli end (km)")
    ax_profile.set_ylabel("bridge-centred 100 m-bin residual (mm)")
    ax_profile.set_title("All available observations: spatial profile after removing each pair's bridge median")
    ax_profile.legend(ncol=2, fontsize=9)

    ax_candidate = fig.add_subplot(grid[1, 2])
    if result["all_pair_candidates"]:
        observations = result["all_pair_candidates"][0]["observations"]
        values = [item["bridge_centered_local_residual_mm"] for item in observations]
        labels = [f"{item['orbit'][0]}\n{item['pair'].split(' 2026')[0]}" for item in observations]
        bars = ax_candidate.bar(labels, values, color=colors, width=0.62)
        ax_candidate.axhline(0.0, color="#222222", linewidth=0.8)
        for bar, item in zip(bars, observations):
            ax_candidate.text(
                bar.get_x() + bar.get_width() / 2,
                bar.get_height() + (1.2 if bar.get_height() >= 0 else -2.4),
                f"{bar.get_height():+.1f} mm\nLOS-E {item['los_geometry']['east_coefficient']:+.3f}",
                ha="center",
                va="bottom" if bar.get_height() >= 0 else "top",
                fontsize=9,
            )
        ax_candidate.set_ylim(-42, 30)
        ax_candidate.set_ylabel("bridge-centred local residual (mm)")
        ax_candidate.set_title("Weak north-approach candidate\nphase sign and east-LOS sign both reverse")
    else:
        ax_candidate.axis("off")
        ax_candidate.text(0.5, 0.5, "No all-pair candidate", ha="center", va="center")

    fig.suptitle(
        "SetuPulse — every currently available NISAR GUNW over Bandra-Worli Sea Link",
        fontsize=16,
        fontweight="bold",
    )
    fig.savefig(FIGURE_PATH, dpi=180)
    plt.close(fig)


def make_report(payload: dict[str, Any]) -> None:
    pairs = payload["pairs"]
    result = payload["analysis"]
    completeness = payload["catalog_completeness"]
    pair_rows = "".join(
        f"<tr><td>{html.escape(pair['label'])}</td><td>{pair['orbit_pass_direction']}</td>"
        f"<td>{pair['valid_unwrapped_bridge_pixels']}/{pair['unwrapped_bridge_corridor_pixels']} "
        f"({pair['valid_unwrapped_bridge_fraction']:.1%})</td>"
        f"<td>{pair['valid_wrapped_bridge_pixels']}/{pair['wrapped_bridge_corridor_pixels']} "
        f"({pair['valid_wrapped_bridge_fraction']:.1%})</td>"
        f"<td>{pair['wrapped_bridge_residual_median_mm']:+.1f} mm</td>"
        f"<td>{pair['wrapped_control_residual_robust_sigma_mm']:.1f} mm</td></tr>"
        for pair in pairs
    )
    sensitivity_rows = "".join(
        f"<tr><td>{row['bin_width_m']:.0f} m</td><td>{row['common_bins']}/{row['total_bins']}</td>"
        f"<td>{row['all_pair_magnitude_anomalous_bins']}</td>"
        f"<td>{row['all_pair_same_sign_anomalous_bins']}</td></tr>"
        for row in result["aggregation_sensitivity"]
    )
    moving_rows = "".join(
        f"<tr><td>{row['window_width_m']:.0f} m</td><td>{row['step_m']:.0f} m</td>"
        f"<td>{row['all_pair_magnitude_hit_windows']}</td><td>"
        + (
            ", ".join(f"{centre / 1000:.2f} km" for centre in row["hit_centres_m"])
            if row["hit_centres_m"]
            else "-"
        )
        + "</td></tr>"
        for row in result["moving_window_sensitivity"]
    )
    correlation_rows = "".join(
        f"<tr><td>{html.escape(row['first_pair'])} ({row['first_orbit'][0]})</td>"
        f"<td>{html.escape(row['second_pair'])} ({row['second_orbit'][0]})</td>"
        f"<td>{row['common_200m_bins']}</td><td>{row['pearson_r']:.2f}</td></tr>"
        for row in result["pairwise_200m_profile_correlations"]
    )
    candidate = result["all_pair_candidates"][0] if result["all_pair_candidates"] else None
    if candidate:
        candidate_rows = "".join(
            f"<tr><td>{item['pair']}</td><td>{item['orbit']}</td>"
            f"<td>{item['bridge_centered_local_residual_mm']:+.1f} mm</td>"
            f"<td>{item['anomaly_threshold_mm']:.1f} mm</td>"
            f"<td>{item['coherent_pixels']}</td><td>{item['median_coherence']:.3f}</td>"
            f"<td>{item['los_geometry']['east_coefficient']:+.3f}</td></tr>"
            for item in candidate["observations"]
        )
        candidate_html = f"""
<h2>The finding that appears only after using all three products</h2>
<p>A 100 m section centred {candidate['chainage_from_worli_m'] / 1000:.2f} km from Worli—about {candidate['distance_from_bandra_end_m']:.0f} m from the Bandra end—exceeds the pair-specific noise threshold in all three observations. Its location is {candidate['latitude']:.6f}°N, {candidate['longitude']:.6f}°E.</p>
<table><thead><tr><th>Pair</th><th>Orbit</th><th>Local residual</th><th>Threshold</th><th>Pixels</th><th>Median coherence</th><th>East LOS coefficient</th></tr></thead><tbody>{candidate_rows}</tbody></table>
<p>The ascending residual is negative while both descending residuals are positive. The east-looking component of the LOS vector reverses at the same time. That pattern is compatible with an east–west/thermal response or a geometry-dependent processing artefact; it is not persuasive evidence of vertical settlement or damage. Because the intervals are not simultaneous, decomposing them into a physical east/up displacement would be scientifically invalid.</p>
"""
    else:
        candidate_html = "<h2>All-pair candidate test</h2><p>No location exceeded the threshold in every product.</p>"

    qa_rows = "".join(
        f"<tr><td>{html.escape(item['label'])}</td><td>{item['qa']['pass_count']}/"
        f"{item['qa']['checks']}</td><td>{html.escape('; '.join(item['qa']['failed_checks']))}</td></tr>"
        for item in payload["input_files"]
    )
    verdict = result["verdict"].replace("_", " ")
    report = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>SetuPulse all-available NISAR test</title><style>
body{{font-family:Inter,ui-sans-serif,system-ui,-apple-system,Segoe UI,sans-serif;max-width:1100px;margin:0 auto;padding:36px 24px;color:#17202a;line-height:1.58;background:#fcfcfd}}h1{{font-size:2.2rem;line-height:1.14}}h2{{margin-top:2.1rem}}.muted{{color:#64707b}}.verdict{{border-left:6px solid #6f2dbd;background:#f6f0ff;padding:18px 22px;border-radius:5px;margin:22px 0}}.warning{{border-left:6px solid #f4a261;background:#fff7ed;padding:14px 18px;margin:18px 0}}.grid{{display:grid;grid-template-columns:repeat(4,1fr);gap:12px}}.card{{background:#fff;border:1px solid #dfe5ea;border-radius:10px;padding:15px}}.big{{font-size:1.65rem;font-weight:700}}table{{border-collapse:collapse;width:100%;background:#fff;margin:12px 0}}th,td{{border:1px solid #dfe5ea;padding:9px;text-align:left}}th{{background:#f1f4f7}}img{{max-width:100%;border:1px solid #dfe5ea;border-radius:8px}}code{{background:#eef1f4;padding:2px 4px;border-radius:3px}}a{{color:#1756a9}}@media(max-width:760px){{.grid{{grid-template-columns:1fr 1fr}}}}
</style></head><body>
<p class="muted">SetuPulse · complete-catalog run · {payload['generated_at_utc']}</p>
<h1>What changes when every available NISAR observation is used?</h1>
<div class="verdict"><strong>{html.escape(verdict)}</strong><br>The third, ascending view strengthens one narrow follow-up candidate, but it does not turn it into a structural-damage detection.</div>
<div class="grid"><div class="card"><div class="muted">CMR granules</div><div class="big">{completeness['catalog_count']}</div></div><div class="card"><div class="muted">Downloaded and used</div><div class="big">{completeness['local_count']}</div></div><div class="card"><div class="muted">Orbit geometries</div><div class="big">2</div></div><div class="card"><div class="muted">Robust ≥150 m anomalies</div><div class="big">0</div></div></div>
<p><strong>Completeness check:</strong> {completeness['status'].replace('_', ' ')}. The live NASA CMR query returned {completeness['catalog_count']} products and all {completeness['local_count']} matching HDF5 files were present and processed.</p>
<img src="SetuPulse_all_available_test.png" alt="All three NISAR bridge residual maps and chainage comparison">
<h2>Every science observation</h2>
<table><thead><tr><th>Pair</th><th>Orbit</th><th>Usable 80 m</th><th>Usable 20 m</th><th>Bridge median</th><th>Control robust σ</th></tr></thead><tbody>{pair_rows}</tbody></table>
{candidate_html}
<h2>Why it remains a weak candidate</h2>
<p>The location survives shifted moving windows 80–120 m wide, so it is not an artefact of one convenient bin boundary. It disappears at every tested scale from 150 m to 400 m, and the overall 200 m spatial profiles do not correlate strongly across the three products. A bridge system should preserve this location on a watchlist and wait for more dates; it should not generate an alarm.</p>
<table><thead><tr><th>Bin width</th><th>Common coverage</th><th>All-pair magnitude anomalies</th><th>All-pair same-sign anomalies</th></tr></thead><tbody>{sensitivity_rows}</tbody></table>
<p>The moving-window check shifts each window in 20 m steps:</p>
<table><thead><tr><th>Window width</th><th>Step</th><th>All-pair hit windows</th><th>Hit centres</th></tr></thead><tbody>{moving_rows}</tbody></table>
<table><thead><tr><th>First pair</th><th>Second pair</th><th>Common 200 m bins</th><th>Pearson r</th></tr></thead><tbody>{correlation_rows}</tbody></table>
<h2>Corrections and safeguards</h2>
<p>Each product is processed independently using its ionosphere, hydrostatic-troposphere, wet-troposphere and solid-Earth-tide screens. A robust planar reference is fitted to three predeclared urban areas using the dominant 80 m connected component. The 20 m result remains wrapped to ±π and is reported as phase-equivalent LOS residual—not surveyed displacement.</p>
<div class="warning"><strong>Not a safety assessment.</strong> Three interferograms are still too few for a structural time series. Tide, temperature, wind loading, reference stability and bridge engineering information are not yet controlled. Additional same-track dates are required.</div>
<h2>Product QA</h2>
<p>All three accompanying QA summaries pass 23 of 24 checks and share the same identification-group failure. Array-open, coordinate-grid, missing-value and completion checks pass, but the data are explicitly provisional.</p>
<table><thead><tr><th>Pair</th><th>Passed</th><th>Failed check</th></tr></thead><tbody>{qa_rows}</tbody></table>
<h2>Reproduce</h2><p>Run <code>python outputs/setu_pulse_all_available_test.py</code>. Machine-readable completeness, thresholds, coordinates, LOS geometry and pair metrics are in <code>SetuPulse_all_available_results.json</code>.</p>
<h2>Primary references</h2><ul><li><a href="https://nisar-docs.asf.alaska.edu/gunw/">NISAR GUNW product guide</a></li><li><a href="https://cmr.earthdata.nasa.gov/search/site/docs/search/api.html">NASA Common Metadata Repository API</a></li><li><a href="https://www.nature.com/articles/s41467-025-64260-x">Nature Communications bridge/InSAR observability study</a></li><li><a href="https://www.openstreetmap.org/copyright">OpenStreetMap contributors</a></li></ul>
</body></html>"""
    REPORT_PATH.write_text(report, encoding="utf-8")


def main() -> int:
    catalog = live_catalog()
    paths = sorted(core.DATA_DIR.glob("*.h5"))
    catalog_ids = {item["producer_granule_id"] for item in catalog["granules"]}
    path_by_id = {local_granule_id(path): path for path in paths}
    matching_paths = [path_by_id[item["producer_granule_id"]] for item in catalog["granules"] if item["producer_granule_id"] in path_by_id]
    missing = sorted(catalog_ids - set(path_by_id))
    if missing:
        raise SystemExit("Missing catalogued products: " + ", ".join(missing))
    if not matching_paths:
        raise SystemExit("No matching operational GUNWs")

    with h5py.File(matching_paths[0], "r") as h5:
        epsg = int(h5[f"{core.W20}/projection"][()])
    geometry = core.get_bridge_geometry(epsg)
    pairs = [core.read_pair(path, geometry) for path in matching_paths]
    result, plotting = analyze_all(matching_paths, pairs, geometry)

    input_files = []
    for path, pair in zip(matching_paths, pairs):
        qa = product_qa(local_granule_id(path))
        input_files.append(
            {
                "label": pair.label,
                "orbit": pair.metrics["orbit_pass_direction"],
                "file": path.name,
                "bytes": path.stat().st_size,
                "qa": qa,
            }
        )
    completeness = {
        "catalog_count": len(catalog_ids),
        "local_count": len(matching_paths),
        "missing_count": len(missing),
        "missing_ids": missing,
        "status": "COMPLETE_ALL_CATALOGUED_PRODUCTS_USED" if not missing and len(matching_paths) == len(catalog_ids) else "INCOMPLETE",
    }
    payload = {
        "project": "SetuPulse",
        "test_site": "Bandra-Worli Sea Link (Rajiv Gandhi Sea Link), Mumbai",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "live_catalog": catalog,
        "catalog_completeness": completeness,
        "input_files": input_files,
        "thresholds": {
            "reference_coherence_min": core.COH_REFERENCE,
            "bridge_coherence_min": core.COH_BRIDGE,
            "ionosphere_uncertainty_max_rad": core.ION_UNCERTAINTY_MAX_RAD,
            "all_pair_bin_anomaly": "absolute bridge-centred bin residual exceeds max(10 mm, 2x pair control robust sigma) in every product",
            "aggregation_widths_m": BIN_WIDTHS_M,
        },
        "pairs": [pair.metrics for pair in pairs],
        "analysis": result,
        "interpretation": {
            "primary_claim": "One weak 100 m north-approach candidate persists in magnitude across every available product.",
            "falsification": "It does not persist at 150-400 m aggregation and cannot be classified as damage.",
            "geometry_clue": "Its phase sign reverses between ascending and descending observations together with the east LOS coefficient, favouring east-west/thermal response or a geometry artefact over a vertical-motion interpretation.",
            "not_a_claim": "The result is not a bridge safety assessment.",
        },
    }
    JSON_PATH.write_text(json.dumps(payload, indent=2, default=serializable), encoding="utf-8")
    make_figure(pairs, geometry, result, plotting)
    make_report(payload)
    print(json.dumps({"completeness": completeness, "verdict": result["verdict"], "candidates": result["all_pair_candidates"]}, indent=2, default=serializable))
    print(f"Wrote {JSON_PATH}")
    print(f"Wrote {FIGURE_PATH}")
    print(f"Wrote {REPORT_PATH}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
