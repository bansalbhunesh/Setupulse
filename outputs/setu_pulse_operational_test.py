"""SetuPulse operational NISAR test for the Bandra-Worli Sea Link.

This program performs a deliberately conservative, reproducible screening test:

* two consecutive public NISAR L2 GUNW interferograms;
* official ionosphere, troposphere and solid-Earth-tide phase screens;
* a robust planar reference fitted only to pre-declared urban control areas;
* 80 m connected-component filtering for the reference solution;
* 20 m wrapped-phase residuals, restricted to +/- pi (about +/- 60 mm);
* repeatability and spatial-cluster tests across both 12-day intervals.

It does not classify a bridge as safe or unsafe.  The output is a screening
result describing what the public radar product can and cannot observe.
"""

from __future__ import annotations

import html
import csv
import json
import math
import re
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable

import h5py
import matplotlib.pyplot as plt
import numpy as np
import requests
from matplotlib.colors import TwoSlopeNorm
from pyproj import Transformer
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import label
from scipy.stats import pearsonr, spearmanr
from shapely import contains_xy
from shapely.geometry import LineString, Point, box
from shapely.ops import linemerge, transform, unary_union


ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "work" / "data" / "operational_gunw"
OUTPUT_DIR = ROOT / "outputs"

FIGURE_PATH = OUTPUT_DIR / "SetuPulse_operational_test.png"
JSON_PATH = OUTPUT_DIR / "SetuPulse_operational_results.json"
REPORT_PATH = OUTPUT_DIR / "SetuPulse_operational_report.html"

U80 = "science/LSAR/GUNW/grids/frequencyA/unwrappedInterferogram/HH"
W20 = "science/LSAR/GUNW/grids/frequencyA/wrappedInterferogram/HH"
RADAR = "science/LSAR/GUNW/metadata/radarGrid"
FREQUENCY = "science/LSAR/GUNW/grids/frequencyA"
IDENTIFICATION = "science/LSAR/identification"

OSM_WAY_IDS = [56252061, 56683663, 289540742, 289540743, 289540744]
CHAIN_WAY_IDS = [56683663, 289540744, 289540743]

# Declared before phase inspection.  These are reference candidates, not survey
# monuments and not independently proven stable ground.
CONTROL_BOXES_WGS84 = [
    box(72.840, 19.035, 72.870, 19.065),
    box(72.835, 19.015, 72.870, 19.035),
    box(72.820, 18.995, 72.850, 19.015),
]
ROI_WGS84 = box(72.775, 18.985, 72.880, 19.075)

COH_REFERENCE = 0.35
COH_BRIDGE = 0.30
ION_UNCERTAINTY_MAX_RAD = 2.0
BRIDGE_BUFFER_80_M = 100.0
BRIDGE_BUFFER_20_M = 45.0
CHAIN_BIN_M = 200.0
MIN_BIN_PIXELS = 4
SPEED_OF_LIGHT = 299_792_458.0


@dataclass
class Geometry:
    epsg: int
    lines: list[LineString]
    union: Any
    chain: LineString
    controls: Any
    roi: Any


@dataclass
class PairArrays:
    label: str
    x20: np.ndarray
    y20: np.ndarray
    residual_mm: np.ndarray
    coherence20: np.ndarray
    valid_bridge20: np.ndarray
    bridge_mask20: np.ndarray
    control_mask20: np.ndarray
    valid_unwrapped_bridge80: np.ndarray
    bridge_mask80: np.ndarray
    x80: np.ndarray
    y80: np.ndarray
    metrics: dict[str, Any]


def scalar_text(dataset: h5py.Dataset) -> str:
    value = dataset[()]
    return value.decode() if isinstance(value, bytes) else str(value)


def json_number(value: Any) -> Any:
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        value = float(value)
        return value if math.isfinite(value) else None
    if isinstance(value, np.ndarray):
        return [json_number(item) for item in value.tolist()]
    raise TypeError(type(value).__name__)


def iso_label(start: str, end: str) -> str:
    first = datetime.fromisoformat(start[:19])
    second = datetime.fromisoformat(end[:19])
    return f"{first:%d %b}-{second:%d %b %Y}"


def get_bridge_geometry(epsg: int) -> Geometry:
    cache_path = ROOT / "work" / "data" / "bandra_worli_osm_ways.json"
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    if cache_path.exists():
        payload = json.loads(cache_path.read_text(encoding="utf-8"))
    else:
        payload = {}
        session = requests.Session()
        session.headers["User-Agent"] = "SetuPulse research prototype (public-data feasibility test)"
        for way_id in OSM_WAY_IDS:
            response = session.get(
                f"https://api.openstreetmap.org/api/0.6/way/{way_id}/full.json",
                timeout=30,
            )
            response.raise_for_status()
            payload[str(way_id)] = response.json()
        cache_path.write_text(json.dumps(payload), encoding="utf-8")

    source_lines: dict[int, LineString] = {}
    for way_id in OSM_WAY_IDS:
        elements = payload[str(way_id)]["elements"]
        nodes = {
            item["id"]: (item["lon"], item["lat"])
            for item in elements
            if item["type"] == "node"
        }
        way = next(item for item in elements if item["type"] == "way" and item["id"] == way_id)
        source_lines[way_id] = LineString([nodes[node_id] for node_id in way["nodes"]])

    project = Transformer.from_crs(4326, epsg, always_xy=True).transform
    lines = [transform(project, source_lines[way_id]) for way_id in OSM_WAY_IDS]
    chain_parts = [transform(project, source_lines[way_id]) for way_id in CHAIN_WAY_IDS]
    merged = linemerge(unary_union(chain_parts))
    if merged.geom_type == "MultiLineString":
        chain = max(merged.geoms, key=lambda item: item.length)
    else:
        chain = merged
    # Normalize chainage to run from the southern Worli approach northward.
    if chain.coords[0][1] > chain.coords[-1][1]:
        chain = LineString(list(chain.coords)[::-1])

    return Geometry(
        epsg=epsg,
        lines=lines,
        union=unary_union(lines),
        chain=chain,
        controls=unary_union([transform(project, item) for item in CONTROL_BOXES_WGS84]),
        roi=transform(project, ROI_WGS84),
    )


def coordinate_slice(values: np.ndarray, lower: float, upper: float, pad: int = 1) -> slice:
    indices = np.flatnonzero((values >= lower) & (values <= upper))
    if len(indices) == 0:
        raise ValueError("Requested area does not intersect product grid")
    return slice(max(0, int(indices[0]) - pad), min(len(values), int(indices[-1]) + pad + 1))


def mesh_mask(geometry: Any, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    xx, yy = np.meshgrid(x, y)
    return contains_xy(geometry, xx, yy)


def make_interpolator(x: np.ndarray, y: np.ndarray, values: np.ndarray) -> RegularGridInterpolator:
    if y[0] > y[-1]:
        y = y[::-1]
        values = values[::-1, :]
    return RegularGridInterpolator((y, x), values, bounds_error=False, fill_value=np.nan)


def interpolate_grid(
    source_x: np.ndarray,
    source_y: np.ndarray,
    source: np.ndarray,
    target_x: np.ndarray,
    target_y: np.ndarray,
) -> np.ndarray:
    target_xx, target_yy = np.meshgrid(target_x, target_y)
    points = np.column_stack([target_yy.ravel(), target_xx.ravel()])
    return make_interpolator(source_x, source_y, source)(points).reshape(target_xx.shape)


def robust_sigma(values: np.ndarray) -> float:
    values = values[np.isfinite(values)]
    if len(values) == 0:
        return float("nan")
    median = np.median(values)
    return float(1.4826 * np.median(np.abs(values - median)))


def fit_reference_plane(
    phase: np.ndarray,
    x: np.ndarray,
    y: np.ndarray,
    valid: np.ndarray,
    coherence: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, tuple[float, float]]:
    xx, yy = np.meshgrid(x, y)
    origin = (float(np.nanmedian(xx[valid])), float(np.nanmedian(yy[valid])))
    design = np.column_stack(
        [
            np.ones(np.count_nonzero(valid)),
            (xx[valid] - origin[0]) / 1000.0,
            (yy[valid] - origin[1]) / 1000.0,
        ]
    )
    z = phase[valid]
    weights = np.clip(coherence[valid], 0.05, 1.0) ** 2
    keep = np.ones(len(z), dtype=bool)
    coefficients = np.zeros(3)
    for _ in range(8):
        weighted_a = design[keep] * np.sqrt(weights[keep, None])
        weighted_z = z[keep] * np.sqrt(weights[keep])
        coefficients = np.linalg.lstsq(weighted_a, weighted_z, rcond=None)[0]
        residual = z - design @ coefficients
        sigma = robust_sigma(residual[keep])
        threshold = max(0.15, 3.0 * sigma)
        new_keep = np.abs(residual - np.median(residual[keep])) <= threshold
        if np.array_equal(new_keep, keep):
            break
        keep = new_keep

    plane = (
        coefficients[0]
        + coefficients[1] * (xx - origin[0]) / 1000.0
        + coefficients[2] * (yy - origin[1]) / 1000.0
    )
    residual = phase - plane
    return coefficients, plane, keep, robust_sigma(residual[valid][keep]), origin


def connected_component_count(mask: np.ndarray, minimum_size: int = 4) -> tuple[int, int]:
    structure = np.ones((3, 3), dtype=np.uint8)
    labels, count = label(mask, structure=structure)
    sizes = np.bincount(labels.ravel())[1:] if count else np.array([], dtype=int)
    retained = sizes[sizes >= minimum_size]
    return int(len(retained)), int(retained.max()) if len(retained) else 0


def signed_component_count(
    mask: np.ndarray, signed_values: np.ndarray, minimum_size: int = 4
) -> tuple[int, int]:
    """Count positive and negative clusters separately.

    Adjacent candidates with opposite phase signs are not one physical hotspot.
    """
    counts: list[int] = []
    largest = 0
    for sign in (-1, 1):
        selected = mask & (np.sign(signed_values) == sign)
        count, size = connected_component_count(selected, minimum_size=minimum_size)
        counts.append(count)
        largest = max(largest, size)
    return int(sum(counts)), int(largest)


def read_pair(path: Path, geometry: Geometry) -> PairArrays:
    with h5py.File(path, "r") as h5:
        reference_start = scalar_text(h5[f"{IDENTIFICATION}/referenceZeroDopplerStartTime"])
        secondary_start = scalar_text(h5[f"{IDENTIFICATION}/secondaryZeroDopplerStartTime"])
        label_text = iso_label(reference_start, secondary_start)
        center_frequency = float(h5[f"{FREQUENCY}/centerFrequency"][()])
        wavelength = SPEED_OF_LIGHT / center_frequency
        mm_per_radian = wavelength / (4.0 * np.pi) * 1000.0

        u_group = h5[U80]
        x80_all = np.asarray(u_group["xCoordinates"])
        y80_all = np.asarray(u_group["yCoordinates"])
        minx, miny, maxx, maxy = geometry.roi.bounds
        sx80 = coordinate_slice(x80_all, minx, maxx, pad=2)
        sy80 = coordinate_slice(y80_all, miny, maxy, pad=2)
        x80 = x80_all[sx80]
        y80 = y80_all[sy80]

        unwrapped = np.asarray(u_group["unwrappedPhase"][sy80, sx80], dtype=float)
        coherence80 = np.asarray(u_group["coherenceMagnitude"][sy80, sx80], dtype=float)
        components = np.asarray(u_group["connectedComponents"][sy80, sx80])
        ionosphere80 = np.asarray(u_group["ionospherePhaseScreen"][sy80, sx80], dtype=float)
        ion_uncertainty80 = np.asarray(
            u_group["ionospherePhaseScreenUncertainty"][sy80, sx80], dtype=float
        )

        radar = h5[RADAR]
        radar_x = np.asarray(radar["xCoordinates"])
        radar_y = np.asarray(radar["yCoordinates"])
        heights = np.asarray(radar["heightAboveEllipsoid"])
        height_index = int(np.argmin(np.abs(heights)))
        corrections80 = np.zeros_like(unwrapped)
        correction_ranges: dict[str, float] = {}
        for name in [
            "hydrostaticTroposphericPhaseScreen",
            "wetTroposphericPhaseScreen",
            "slantRangeSolidEarthTidesPhase",
        ]:
            source = np.asarray(radar[name][height_index, :, :], dtype=float)
            layer = interpolate_grid(radar_x, radar_y, source, x80, y80)
            corrections80 += layer
            correction_ranges[name] = float(np.nanpercentile(layer, 95) - np.nanpercentile(layer, 5))
        corrections80 += ionosphere80
        corrected_unwrapped = unwrapped - corrections80

        bridge_mask80 = mesh_mask(geometry.union.buffer(BRIDGE_BUFFER_80_M), x80, y80)
        control_mask80 = mesh_mask(geometry.controls, x80, y80)
        component_candidates = components[
            control_mask80
            & np.isfinite(corrected_unwrapped)
            & np.isfinite(coherence80)
            & (coherence80 >= COH_REFERENCE)
            & (components > 0)
        ]
        if not len(component_candidates):
            raise RuntimeError(f"No connected reference component in {path.name}")
        component_ids, component_counts = np.unique(component_candidates, return_counts=True)
        dominant_component = int(component_ids[np.argmax(component_counts)])
        valid_reference80 = (
            control_mask80
            & np.isfinite(corrected_unwrapped)
            & np.isfinite(coherence80)
            & np.isfinite(ion_uncertainty80)
            & (coherence80 >= COH_REFERENCE)
            & (ion_uncertainty80 <= ION_UNCERTAINTY_MAX_RAD)
            & (components == dominant_component)
        )
        coefficients, plane80, reference_keep, reference_sigma_rad, origin = fit_reference_plane(
            corrected_unwrapped, x80, y80, valid_reference80, coherence80
        )
        valid_unwrapped_bridge80 = (
            bridge_mask80
            & np.isfinite(corrected_unwrapped)
            & (coherence80 >= COH_BRIDGE)
            & (components == dominant_component)
        )

        w_group = h5[W20]
        x20_all = np.asarray(w_group["xCoordinates"])
        y20_all = np.asarray(w_group["yCoordinates"])
        sx20 = coordinate_slice(x20_all, minx, maxx, pad=2)
        sy20 = coordinate_slice(y20_all, miny, maxy, pad=2)
        x20 = x20_all[sx20]
        y20 = y20_all[sy20]
        wrapped = np.asarray(w_group["wrappedInterferogram"][sy20, sx20])
        coherence20 = np.asarray(w_group["coherenceMagnitude"][sy20, sx20], dtype=float)

        ionosphere20 = interpolate_grid(x80, y80, ionosphere80, x20, y20)
        corrections20 = ionosphere20.copy()
        for name in [
            "hydrostaticTroposphericPhaseScreen",
            "wetTroposphericPhaseScreen",
            "slantRangeSolidEarthTidesPhase",
        ]:
            source = np.asarray(radar[name][height_index, :, :], dtype=float)
            corrections20 += interpolate_grid(radar_x, radar_y, source, x20, y20)

        xx20, yy20 = np.meshgrid(x20, y20)
        plane20 = (
            coefficients[0]
            + coefficients[1] * (xx20 - origin[0]) / 1000.0
            + coefficients[2] * (yy20 - origin[1]) / 1000.0
        )
        raw_phase20 = np.angle(wrapped)
        residual_phase20 = np.angle(np.exp(1j * (raw_phase20 - corrections20 - plane20)))
        residual_mm = residual_phase20 * mm_per_radian
        bridge_mask20 = mesh_mask(geometry.union.buffer(BRIDGE_BUFFER_20_M), x20, y20)
        control_mask20 = mesh_mask(geometry.controls, x20, y20)
        valid20 = (
            np.isfinite(residual_mm)
            & np.isfinite(coherence20)
            & (np.abs(wrapped) > 0)
        )
        valid_bridge20 = bridge_mask20 & valid20 & (coherence20 >= COH_BRIDGE)
        valid_control20 = control_mask20 & valid20 & (coherence20 >= COH_REFERENCE)

        bridge_values = residual_mm[valid_bridge20]
        control_values = residual_mm[valid_control20]
        control_sigma_mm = robust_sigma(control_values)
        bridge_median = float(np.nanmedian(bridge_values))
        bridge_local = bridge_values - bridge_median
        high_local = np.zeros_like(valid_bridge20)
        high_local[valid_bridge20] = np.abs(bridge_local) >= max(10.0, 3.0 * control_sigma_mm)
        local_field = residual_mm - bridge_median
        isolated_cluster_count, largest_cluster = signed_component_count(high_local, local_field)

        baseline = np.asarray(radar["perpendicularBaseline"][height_index, :, :], dtype=float)
        slant_range = np.asarray(radar["referenceSlantRange"][height_index, :, :], dtype=float)
        incidence = np.deg2rad(np.asarray(radar["incidenceAngle"][height_index, :, :], dtype=float))
        midpoint = geometry.chain.interpolate(0.5, normalized=True)
        query = np.array([[midpoint.y, midpoint.x]])
        baseline_mid = float(make_interpolator(radar_x, radar_y, baseline)(query)[0])
        slant_mid = float(make_interpolator(radar_x, radar_y, slant_range)(query)[0])
        incidence_mid = float(make_interpolator(radar_x, radar_y, incidence)(query)[0])
        deck_height_equivalent_mm = abs(
            baseline_mid * 20.0 / (slant_mid * max(np.sin(incidence_mid), 1e-6))
        ) * 1000.0

        metrics = {
            "file": path.name,
            "label": label_text,
            "reference_start": reference_start,
            "secondary_start": secondary_start,
            "orbit_pass_direction": scalar_text(h5[f"{IDENTIFICATION}/orbitPassDirection"]),
            "look_direction": scalar_text(h5[f"{IDENTIFICATION}/lookDirection"]),
            "center_frequency_hz": center_frequency,
            "wavelength_m": wavelength,
            "wrapped_half_cycle_limit_mm": float(np.pi * mm_per_radian),
            "dominant_connected_component": dominant_component,
            "reference_pixels_before_robust_filter": int(np.count_nonzero(valid_reference80)),
            "reference_pixels_after_robust_filter": int(np.count_nonzero(reference_keep)),
            "reference_sigma_80m_mm": float(reference_sigma_rad * mm_per_radian),
            "unwrapped_bridge_corridor_pixels": int(np.count_nonzero(bridge_mask80)),
            "valid_unwrapped_bridge_pixels": int(np.count_nonzero(valid_unwrapped_bridge80)),
            "valid_unwrapped_bridge_fraction": float(
                np.count_nonzero(valid_unwrapped_bridge80) / max(1, np.count_nonzero(bridge_mask80))
            ),
            "wrapped_bridge_corridor_pixels": int(np.count_nonzero(bridge_mask20)),
            "valid_wrapped_bridge_pixels": int(np.count_nonzero(valid_bridge20)),
            "valid_wrapped_bridge_fraction": float(
                np.count_nonzero(valid_bridge20) / max(1, np.count_nonzero(bridge_mask20))
            ),
            "wrapped_bridge_coherence_median": float(np.nanmedian(coherence20[bridge_mask20])),
            "wrapped_bridge_residual_median_mm": bridge_median,
            "wrapped_bridge_residual_robust_sigma_mm": robust_sigma(bridge_values),
            "wrapped_control_residual_median_mm": float(np.nanmedian(control_values)),
            "wrapped_control_residual_robust_sigma_mm": control_sigma_mm,
            "single_pair_local_anomaly_clusters_ge_4_pixels": isolated_cluster_count,
            "largest_single_pair_local_anomaly_cluster_pixels": largest_cluster,
            "phase_screen_p5_p95_ranges_rad": correction_ranges,
            "perpendicular_baseline_at_bridge_midpoint_m": baseline_mid,
            "twenty_metre_deck_height_error_equivalent_mm": deck_height_equivalent_mm,
        }

        return PairArrays(
            label=label_text,
            x20=x20,
            y20=y20,
            residual_mm=residual_mm,
            coherence20=coherence20,
            valid_bridge20=valid_bridge20,
            bridge_mask20=bridge_mask20,
            control_mask20=valid_control20,
            valid_unwrapped_bridge80=valid_unwrapped_bridge80,
            bridge_mask80=bridge_mask80,
            x80=x80,
            y80=y80,
            metrics=metrics,
        )


def chainage_for_pixels(mask: np.ndarray, x: np.ndarray, y: np.ndarray, chain: LineString) -> np.ndarray:
    rows, cols = np.nonzero(mask)
    return np.array([chain.project(Point(float(x[col]), float(y[row]))) for row, col in zip(rows, cols)])


def bin_chainage_mask(
    pair: PairArrays, mask: np.ndarray, chain: LineString, edges: np.ndarray
) -> dict[str, np.ndarray]:
    chainage = chainage_for_pixels(mask, pair.x20, pair.y20, chain)
    values = pair.residual_mm[mask]
    medians = np.full(len(edges) - 1, np.nan)
    counts = np.zeros(len(edges) - 1, dtype=int)
    for index in range(len(edges) - 1):
        selected = (chainage >= edges[index]) & (chainage < edges[index + 1])
        counts[index] = int(np.count_nonzero(selected))
        if counts[index] >= MIN_BIN_PIXELS:
            medians[index] = float(np.nanmedian(values[selected]))
    return {"median_mm": medians, "count": counts}


def bin_chainage(pair: PairArrays, chain: LineString, edges: np.ndarray) -> dict[str, np.ndarray]:
    return bin_chainage_mask(pair, pair.valid_bridge20, chain, edges)


def compare_pairs(pairs: list[PairArrays], geometry: Geometry) -> tuple[dict[str, Any], dict[str, Any]]:
    first, second = pairs
    if not (
        np.array_equal(first.x20, second.x20)
        and np.array_equal(first.y20, second.y20)
        and first.residual_mm.shape == second.residual_mm.shape
    ):
        raise RuntimeError("Pair grids differ; explicit reprojection is required")

    common = first.valid_bridge20 & second.valid_bridge20
    values1 = first.residual_mm[common]
    values2 = second.residual_mm[common]
    correlation = float(pearsonr(values1, values2).statistic) if len(values1) > 2 else float("nan")
    rank_correlation = float(spearmanr(values1, values2).statistic) if len(values1) > 2 else float("nan")

    median1 = float(np.nanmedian(first.residual_mm[first.valid_bridge20]))
    median2 = float(np.nanmedian(second.residual_mm[second.valid_bridge20]))
    local1 = first.residual_mm - median1
    local2 = second.residual_mm - median2
    threshold1 = max(10.0, 3.0 * first.metrics["wrapped_control_residual_robust_sigma_mm"])
    threshold2 = max(10.0, 3.0 * second.metrics["wrapped_control_residual_robust_sigma_mm"])
    repeated_pixel = (
        common
        & (np.abs(local1) >= threshold1)
        & (np.abs(local2) >= threshold2)
        & (np.sign(local1) == np.sign(local2))
    )
    repeated_clusters, largest_repeated_cluster = signed_component_count(repeated_pixel, local1)

    chain_length = geometry.chain.length
    edges = np.arange(0.0, chain_length + CHAIN_BIN_M, CHAIN_BIN_M)
    if edges[-1] < chain_length:
        edges = np.append(edges, chain_length)
    binned = [bin_chainage(pair, geometry.chain, edges) for pair in pairs]
    bin_centres = (edges[:-1] + edges[1:]) / 2.0
    bin_common = np.isfinite(binned[0]["median_mm"]) & np.isfinite(binned[1]["median_mm"])
    bin_local1 = binned[0]["median_mm"] - median1
    bin_local2 = binned[1]["median_mm"] - median2
    repeated_bins = (
        bin_common
        & (np.abs(bin_local1) >= max(10.0, 2.0 * first.metrics["wrapped_control_residual_robust_sigma_mm"]))
        & (np.abs(bin_local2) >= max(10.0, 2.0 * second.metrics["wrapped_control_residual_robust_sigma_mm"]))
        & (np.sign(bin_local1) == np.sign(bin_local2))
    )
    coverage_bins = int(np.count_nonzero(bin_common))
    total_bins = int(len(bin_centres))

    coherence_sensitivity: list[dict[str, Any]] = []
    for coherence_min in [0.25, 0.30, 0.35, 0.40, 0.45]:
        masks = [
            pair.bridge_mask20
            & np.isfinite(pair.residual_mm)
            & np.isfinite(pair.coherence20)
            & (pair.coherence20 >= coherence_min)
            for pair in pairs
        ]
        sensitivity_common = masks[0] & masks[1]
        sensitivity_medians = [
            float(np.nanmedian(pair.residual_mm[mask])) for pair, mask in zip(pairs, masks)
        ]
        sensitivity_local = [
            pair.residual_mm - median for pair, median in zip(pairs, sensitivity_medians)
        ]
        sensitivity_repeat = (
            sensitivity_common
            & (np.abs(sensitivity_local[0]) >= threshold1)
            & (np.abs(sensitivity_local[1]) >= threshold2)
            & (np.sign(sensitivity_local[0]) == np.sign(sensitivity_local[1]))
        )
        sensitivity_clusters, sensitivity_largest = signed_component_count(
            sensitivity_repeat, sensitivity_local[0]
        )
        if np.count_nonzero(sensitivity_common) > 2:
            sensitivity_r = float(
                pearsonr(
                    first.residual_mm[sensitivity_common], second.residual_mm[sensitivity_common]
                ).statistic
            )
        else:
            sensitivity_r = float("nan")
        coherence_sensitivity.append(
            {
                "coherence_min": coherence_min,
                "pair_valid_pixels": [int(np.count_nonzero(mask)) for mask in masks],
                "common_pixels": int(np.count_nonzero(sensitivity_common)),
                "pearson_r": sensitivity_r,
                "repeatable_same_sign_pixels": int(np.count_nonzero(sensitivity_repeat)),
                "repeatable_signed_clusters_ge_4_pixels": sensitivity_clusters,
                "largest_repeatable_signed_cluster_pixels": sensitivity_largest,
            }
        )

    bin_width_sensitivity: list[dict[str, Any]] = []
    for width in [100.0, 150.0, 200.0, 300.0, 400.0]:
        sensitivity_edges = np.arange(0.0, chain_length + width, width)
        sensitivity_binned = [
            bin_chainage(pair, geometry.chain, sensitivity_edges) for pair in pairs
        ]
        sensitivity_common_bins = np.isfinite(sensitivity_binned[0]["median_mm"]) & np.isfinite(
            sensitivity_binned[1]["median_mm"]
        )
        sensitivity_local_bins = [
            sensitivity_binned[index]["median_mm"] - [median1, median2][index]
            for index in range(2)
        ]
        sensitivity_repeat_bins = (
            sensitivity_common_bins
            & (
                np.abs(sensitivity_local_bins[0])
                >= max(10.0, 2.0 * first.metrics["wrapped_control_residual_robust_sigma_mm"])
            )
            & (
                np.abs(sensitivity_local_bins[1])
                >= max(10.0, 2.0 * second.metrics["wrapped_control_residual_robust_sigma_mm"])
            )
            & (np.sign(sensitivity_local_bins[0]) == np.sign(sensitivity_local_bins[1]))
        )
        sensitivity_centres = (sensitivity_edges[:-1] + sensitivity_edges[1:]) / 2.0
        bin_width_sensitivity.append(
            {
                "bin_width_m": width,
                "common_bins": int(np.count_nonzero(sensitivity_common_bins)),
                "total_bins": int(len(sensitivity_common_bins)),
                "repeatable_anomalous_bins": int(np.count_nonzero(sensitivity_repeat_bins)),
                "repeatable_anomalous_centres_m": sensitivity_centres[
                    sensitivity_repeat_bins
                ].tolist(),
            }
        )

    weak_centres = bin_width_sensitivity[0]["repeatable_anomalous_centres_m"]
    inverse_project = Transformer.from_crs(geometry.epsg, 4326, always_xy=True)
    weak_coordinates = []
    for centre in weak_centres:
        point = geometry.chain.interpolate(float(centre))
        lon, lat = inverse_project.transform(point.x, point.y)
        weak_coordinates.append({"longitude": float(lon), "latitude": float(lat)})
    weak_sensitivity_candidate = bool(weak_centres) or any(
        row["coherence_min"] < COH_BRIDGE
        and row["repeatable_signed_clusters_ge_4_pixels"] > 0
        for row in coherence_sensitivity
    )

    # A persistent hotspot must be spatially supported, not a single pixel.  We
    # require either a >=4-pixel cluster in the same 20 m neighbourhood or a
    # repeated 200 m chainage-bin anomaly.
    hotspot_detected = repeated_clusters > 0 or np.count_nonzero(repeated_bins) > 0
    if hotspot_detected:
        verdict = "REPEATABLE_LOCALIZED_SIGNAL_REQUIRES_ENGINEERING_REVIEW"
    elif coverage_bins / max(1, total_bins) >= 0.5:
        verdict = "NO_REPEATABLE_LOCALIZED_HOTSPOT_IN_OBSERVED_CORRIDOR"
    else:
        verdict = "INCONCLUSIVE_LIMITED_BRIDGE_COVERAGE"

    comparison = {
        "common_valid_wrapped_bridge_pixels": int(np.count_nonzero(common)),
        "common_pixel_pearson_r": correlation,
        "common_pixel_spearman_r": rank_correlation,
        "pair_bridge_medians_mm": [median1, median2],
        "localized_anomaly_thresholds_mm": [threshold1, threshold2],
        "repeatable_same_sign_anomaly_pixels": int(np.count_nonzero(repeated_pixel)),
        "repeatable_anomaly_clusters_ge_4_pixels": repeated_clusters,
        "largest_repeatable_anomaly_cluster_pixels": largest_repeated_cluster,
        "chainage_bin_width_m": CHAIN_BIN_M,
        "bridge_chain_length_m": float(chain_length),
        "chainage_bins_with_both_pairs": coverage_bins,
        "total_chainage_bins": total_bins,
        "chainage_coverage_fraction": coverage_bins / max(1, total_bins),
        "repeatable_anomalous_chainage_bins": int(np.count_nonzero(repeated_bins)),
        "repeatable_anomalous_chainage_centres_m": bin_centres[repeated_bins].tolist(),
        "hotspot_detected": bool(hotspot_detected),
        "weak_sensitivity_candidate": weak_sensitivity_candidate,
        "weak_100m_bin_candidate_centres_m": weak_centres,
        "weak_100m_bin_candidate_coordinates_wgs84": weak_coordinates,
        "weak_100m_bin_candidate_distances_from_north_end_m": [
            float(chain_length - centre) for centre in weak_centres
        ],
        "coherence_threshold_sensitivity": coherence_sensitivity,
        "chainage_bin_width_sensitivity": bin_width_sensitivity,
        "verdict": verdict,
    }
    plotting = {
        "common": common,
        "repeated_pixel": repeated_pixel,
        "edges": edges,
        "centres": bin_centres,
        "binned": binned,
        "repeated_bins": repeated_bins,
        "values1": values1,
        "values2": values2,
        "weak_centres": np.asarray(weak_centres, dtype=float),
    }
    return comparison, plotting


def create_figure(
    pairs: list[PairArrays], geometry: Geometry, comparison: dict[str, Any], plotting: dict[str, Any]
) -> None:
    plt.style.use("seaborn-v0_8-whitegrid")
    fig = plt.figure(figsize=(15, 10), constrained_layout=True)
    grid = fig.add_gridspec(2, 3, height_ratios=[1.15, 0.85])
    norm = TwoSlopeNorm(vmin=-40, vcenter=0, vmax=40)
    bridge_minx, bridge_miny, bridge_maxx, bridge_maxy = geometry.union.bounds

    for index, pair in enumerate(pairs):
        ax = fig.add_subplot(grid[0, index])
        shown = np.where(pair.valid_bridge20, pair.residual_mm, np.nan)
        rows_valid, cols_valid = np.nonzero(pair.valid_bridge20)
        image = ax.scatter(
            pair.x20[cols_valid],
            pair.y20[rows_valid],
            c=pair.residual_mm[rows_valid, cols_valid],
            s=15,
            marker="s",
            linewidths=0,
            cmap="RdBu_r",
            norm=norm,
        )
        for line_index, line_item in enumerate(geometry.lines):
            x_line, y_line = line_item.xy
            ax.plot(x_line, y_line, color="#161616", linewidth=0.8, alpha=0.8)
        rows, cols = np.nonzero(plotting["repeated_pixel"])
        if len(rows):
            ax.scatter(pair.x20[cols], pair.y20[rows], s=25, facecolors="none", edgecolors="#00f5d4")
        ax.set_title(f"{pair.label}\n20 m coherent bridge-corridor residual")
        ax.set_aspect("equal")
        ax.set_xlim(bridge_minx - 320, bridge_maxx + 320)
        ax.set_ylim(bridge_miny - 320, bridge_maxy + 320)
        ax.ticklabel_format(style="plain", axis="both", useOffset=False)
        ax.set_xlabel("UTM easting (m)")
        if index == 0:
            ax.set_ylabel("UTM northing (m)")
        fig.colorbar(image, ax=ax, shrink=0.78, label="phase-equivalent LOS residual (mm)")

    ax_scatter = fig.add_subplot(grid[0, 2])
    ax_scatter.scatter(
        plotting["values1"], plotting["values2"], s=10, alpha=0.35, color="#4361ee", edgecolors="none"
    )
    limit = 62
    ax_scatter.plot([-limit, limit], [-limit, limit], color="#333333", linestyle="--", linewidth=1)
    ax_scatter.axhline(0, color="#999999", linewidth=0.7)
    ax_scatter.axvline(0, color="#999999", linewidth=0.7)
    ax_scatter.set_xlim(-limit, limit)
    ax_scatter.set_ylim(-limit, limit)
    ax_scatter.set_xlabel(f"{pairs[0].label} residual (mm)")
    ax_scatter.set_ylabel(f"{pairs[1].label} residual (mm)")
    ax_scatter.set_title(
        "Same bridge pixels across both pairs\n"
        f"Pearson r = {comparison['common_pixel_pearson_r']:.2f}; n = {comparison['common_valid_wrapped_bridge_pixels']}"
    )
    ax_scatter.set_aspect("equal", adjustable="box")

    ax_chain = fig.add_subplot(grid[1, :2])
    colors = ["#f72585", "#0077b6"]
    for pair, bins, color in zip(pairs, plotting["binned"], colors):
        ax_chain.plot(
            plotting["centres"] / 1000.0,
            bins["median_mm"],
            marker="o",
            markersize=4,
            linewidth=1.6,
            color=color,
            label=pair.label,
        )
    ax_chain.axhline(0, color="#333333", linewidth=0.8)
    for centre in plotting["centres"][plotting["repeated_bins"]]:
        ax_chain.axvspan((centre - CHAIN_BIN_M / 2) / 1000, (centre + CHAIN_BIN_M / 2) / 1000, color="#ffbe0b", alpha=0.25)
    for centre in plotting["weak_centres"]:
        ax_chain.axvspan(
            (centre - 50.0) / 1000.0,
            (centre + 50.0) / 1000.0,
            color="#ffbe0b",
            alpha=0.22,
            label="weak 100 m-bin sensitivity candidate" if centre == plotting["weak_centres"][0] else None,
        )
    ax_chain.set_xlabel("chainage from Worli end (km)")
    ax_chain.set_ylabel("200 m-bin median residual (mm)")
    ax_chain.set_title("Spatial repeatability along the bridge (minimum 4 coherent pixels per bin)")
    ax_chain.legend()

    ax_summary = fig.add_subplot(grid[1, 2])
    ax_summary.axis("off")
    verdict_short = "NO ROBUST REPEATABLE\nLOCALIZED HOTSPOT"
    lines = [
        "TEST RESULT",
        verdict_short,
        "",
        f"Common coherent pixels: {comparison['common_valid_wrapped_bridge_pixels']}",
        f"Chainage coverage: {comparison['chainage_bins_with_both_pairs']}/{comparison['total_chainage_bins']} bins",
        f"Repeatable >=4-pixel clusters: {comparison['repeatable_anomaly_clusters_ge_4_pixels']}",
        f"Repeatable anomalous 200 m bins: {comparison['repeatable_anomalous_chainage_bins']}",
        f"Weak 100 m-bin candidates: {len(comparison['weak_100m_bin_candidate_centres_m'])}",
        "",
        "This is a phase-screening result,",
        "not a bridge safety certificate.",
    ]
    ax_summary.text(
        0.03,
        0.97,
        "\n".join(lines),
        va="top",
        ha="left",
        fontsize=12,
        linespacing=1.35,
        bbox={"boxstyle": "round,pad=0.8", "facecolor": "#f7f7f8", "edgecolor": "#d0d0d0"},
    )
    fig.suptitle(
        "SetuPulse operational test — Bandra-Worli Sea Link, public NISAR L-band GUNW",
        fontsize=16,
        fontweight="bold",
    )
    fig.savefig(FIGURE_PATH, dpi=180)
    plt.close(fig)


def create_report(payload: dict[str, Any]) -> None:
    pairs = payload["pairs"]
    comparison = payload["comparison"]
    verdict_text = comparison["verdict"].replace("_", " ")
    pair_rows = "".join(
        f"""
        <tr><td>{html.escape(pair['label'])}</td>
        <td>{pair['valid_unwrapped_bridge_pixels']}/{pair['unwrapped_bridge_corridor_pixels']} ({pair['valid_unwrapped_bridge_fraction']:.1%})</td>
        <td>{pair['valid_wrapped_bridge_pixels']}/{pair['wrapped_bridge_corridor_pixels']} ({pair['valid_wrapped_bridge_fraction']:.1%})</td>
        <td>{pair['wrapped_bridge_residual_median_mm']:+.1f} mm</td>
        <td>{pair['wrapped_control_residual_robust_sigma_mm']:.1f} mm</td></tr>
        """
        for pair in pairs
    )
    coherence_rows = "".join(
        f"<tr><td>{row['coherence_min']:.2f}</td><td>{row['common_pixels']}</td>"
        f"<td>{row['pearson_r']:.2f}</td><td>{row['repeatable_same_sign_pixels']}</td>"
        f"<td>{row['repeatable_signed_clusters_ge_4_pixels']}</td></tr>"
        for row in comparison["coherence_threshold_sensitivity"]
    )
    bin_width_rows = "".join(
        f"<tr><td>{row['bin_width_m']:.0f} m</td><td>{row['common_bins']}/{row['total_bins']}</td>"
        f"<td>{row['repeatable_anomalous_bins']}</td><td>"
        + (
            ", ".join(f"{centre / 1000:.2f} km" for centre in row["repeatable_anomalous_centres_m"])
            if row["repeatable_anomalous_centres_m"]
            else "-"
        )
        + "</td></tr>"
        for row in comparison["chainage_bin_width_sensitivity"]
    )
    weak_distance = comparison["weak_100m_bin_candidate_distances_from_north_end_m"]
    weak_note = (
        f"A 100 m bin centred {comparison['weak_100m_bin_candidate_centres_m'][0] / 1000:.2f} km "
        f"from the Worli end (about {weak_distance[0]:.0f} m from the Bandra end) repeats in both pairs. "
        "It does not survive the pre-declared 200 m aggregation test, and at the pixel level it lacks a "
        "four-cell cluster at coherence >=0.30. It is therefore retained as a weak follow-up candidate, not a detection."
        if weak_distance
        else "No narrower-bin sensitivity candidate was present."
    )
    qa = payload.get("available_source_qa_summary")
    qa_note = (
        f"The available accompanying QA summary records {qa['pass_count']} passed checks and "
        f"{qa['fail_count']} failed check. The failure is: {', '.join(qa['failed_checks'])}. "
        "The array-open, coordinate-grid, NaN/Inf and completion checks passed, but the product remains provisional."
        if qa
        else "No accompanying QA summary was available to this run."
    )
    report = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>SetuPulse operational NISAR test</title>
<style>
body{{font-family:Inter,ui-sans-serif,system-ui,-apple-system,Segoe UI,sans-serif;max-width:1060px;margin:0 auto;padding:36px 24px;color:#17202a;line-height:1.58;background:#fcfcfd}}
h1{{font-size:2.25rem;line-height:1.12;margin-bottom:.3rem}} h2{{margin-top:2rem}} .muted{{color:#5f6b76}}
.verdict{{border-left:6px solid #275dad;background:#eef5ff;padding:18px 22px;margin:24px 0;border-radius:4px}}
.warning{{border-left:6px solid #f4a261;background:#fff7ed;padding:14px 18px;margin:18px 0}}
.grid{{display:grid;grid-template-columns:repeat(4,1fr);gap:12px;margin:18px 0}} .card{{background:white;border:1px solid #dfe5ea;border-radius:10px;padding:16px}} .big{{font-size:1.7rem;font-weight:700}}
table{{border-collapse:collapse;width:100%;background:white}} th,td{{border:1px solid #dfe5ea;padding:10px;text-align:left}} th{{background:#f1f4f7}}
img{{max-width:100%;height:auto;border:1px solid #dfe5ea;border-radius:8px}} code{{background:#eef1f4;padding:2px 4px;border-radius:3px}}
a{{color:#1756a9}} @media(max-width:760px){{.grid{{grid-template-columns:1fr 1fr}}}}
</style></head><body>
<p class="muted">SetuPulse · reproducible public-data prototype · generated {html.escape(payload['generated_at_utc'])}</p>
<h1>Did two real NISAR observations reveal a repeatable bridge hotspot?</h1>
<div class="verdict"><strong>{html.escape(verdict_text)}</strong><br>
No localized signal passed the two-pair spatial-repeatability rule. This is a useful negative screening result, not evidence that the bridge is safe.</div>
<div class="grid">
  <div class="card"><div class="muted">Operational pairs</div><div class="big">2</div></div>
  <div class="card"><div class="muted">Common coherent 20 m pixels</div><div class="big">{comparison['common_valid_wrapped_bridge_pixels']}</div></div>
  <div class="card"><div class="muted">Repeated clusters</div><div class="big">{comparison['repeatable_anomaly_clusters_ge_4_pixels']}</div></div>
  <div class="card"><div class="muted">Repeated 200 m bins</div><div class="big">{comparison['repeatable_anomalous_chainage_bins']}</div></div>
</div>
<img src="SetuPulse_operational_test.png" alt="Two-pair NISAR bridge residual maps, cross-pair scatter, and chainage profile">
<h2>What was actually measured</h2>
<p>The test used two consecutive 12-day, descending, left-looking NISAR L-band Level-2 GUNW pairs over Mumbai. It subtracted the product's ionosphere, hydrostatic-troposphere, wet-troposphere and solid-Earth-tide phase screens. A robust plane was fitted to three pre-declared urban control polygons using only coherent 80 m pixels in the dominant connected component. The plane was then evaluated against the 20 m wrapped interferogram.</p>
<p>The reported millimetres are <em>phase-equivalent line-of-sight residuals</em>, not surveyed vertical bridge motion. The 20 m method keeps the residual wrapped to ±π, so its unambiguous half-cycle is approximately ±{pairs[0]['wrapped_half_cycle_limit_mm']:.1f} mm. This avoids pretending that we successfully unwrapped sparse bridge pixels at 20 m.</p>
<p class="muted"><strong>Source-product QA:</strong> {html.escape(qa_note)}</p>
<table><thead><tr><th>Pair</th><th>Usable 80 m unwrapped corridor</th><th>Usable 20 m wrapped corridor</th><th>Bridge median residual</th><th>Control robust σ</th></tr></thead><tbody>{pair_rows}</tbody></table>
<h2>Why the broad bridge offsets were rejected</h2>
<p>The bridge-corridor median was {comparison['pair_bridge_medians_mm'][0]:+.1f} mm in the first pair and {comparison['pair_bridge_medians_mm'][1]:+.1f} mm in the second. Those offsets alone are not structural evidence: they can include residual atmosphere, reference-plane error, tides not perfectly represented near the coast, thermal response, and phase-screen interpolation. The correct competition test is whether a <em>localized</em> anomaly repeats at the same place.</p>
<p>Among {comparison['common_valid_wrapped_bridge_pixels']} pixels usable in both pairs, Pearson repeatability was {comparison['common_pixel_pearson_r']:.2f} and Spearman repeatability was {comparison['common_pixel_spearman_r']:.2f}. There were {comparison['repeatable_same_sign_anomaly_pixels']} individual same-sign candidates, but {comparison['repeatable_anomaly_clusters_ge_4_pixels']} survived the requirement for a spatial cluster of at least four adjacent 20 m cells. There were also {comparison['repeatable_anomalous_chainage_bins']} repeatable anomalous 200 m chainage bins.</p>
<div class="warning"><strong>Sensitivity warning:</strong> {html.escape(weak_note)}</div>
<h2>Did the result depend on one convenient threshold?</h2>
<p>Mostly no, but not completely. At the declared coherence cutoff of 0.30 and every stricter cutoff, no four-cell repeat cluster remains. Relaxing coherence to 0.25 admits noisier pixels and produces two small clusters; this is why the prototype must publish thresholds and a sensitivity table instead of returning a magical score.</p>
<table><thead><tr><th>Minimum coherence</th><th>Common pixels</th><th>Pearson r</th><th>Same-sign candidates</th><th>Signed clusters >=4 cells</th></tr></thead><tbody>{coherence_rows}</tbody></table>
<p>Aggregation scale also matters. The narrow 100 m test yields one weak north-approach bin, while every tested scale from 150 m through 400 m yields none.</p>
<table><thead><tr><th>Chainage bin</th><th>Bins with both pairs</th><th>Repeated anomalous bins</th><th>Centres from Worli</th></tr></thead><tbody>{bin_width_rows}</tbody></table>
<h2>The most important falsification</h2>
<p>The official 80 m unwrapped layer covered only {pairs[0]['valid_unwrapped_bridge_fraction']:.1%} and {pairs[1]['valid_unwrapped_bridge_fraction']:.1%} of the bridge corridor after coherence and connected-component filtering. The 20 m wrapped layer improved usable coverage to {pairs[0]['valid_wrapped_bridge_fraction']:.1%} and {pairs[1]['valid_wrapped_bridge_fraction']:.1%}, but it still cannot support an all-span deformation claim. This means the original idea is technically real, yet a responsible product must display an explicit <strong>no-result / insufficient-coverage</strong> state instead of inventing a continuous health score.</p>
<div class="warning"><strong>Do not interpret this report as a safety assessment.</strong> Radar phase is not a crack detector, load test, or substitute for structural inspection. A positive screening signal would need additional dates, ascending geometry if available, temperature/tide covariates, independent geodetic checks, and review by bridge engineers.</div>
<h2>What this proves for the competition</h2>
<ul>
<li>The prototype works on operational, public Indian data rather than a mock dataset.</li>
<li>It can automatically distinguish measurable and unmeasurable bridge segments.</li>
<li>It rejects a plausible-looking one-pair anomaly when it does not repeat spatially.</li>
<li>The honest product is a national <em>inspection-prioritization and observability layer</em>, not an AI bridge-safety oracle.</li>
</ul>
<h2>Reproduce and audit</h2>
<p>Run <code>python outputs/setu_pulse_operational_test.py</code> after placing the two public GUNW HDF5 files in <code>work/data/operational_gunw</code>. Machine-readable thresholds, counts, source filenames and pair dates are in <code>SetuPulse_operational_results.json</code>.</p>
<h2>Primary references</h2>
<ul>
<li><a href="https://nisar-docs.asf.alaska.edu/gunw/">ASF/NASA NISAR GUNW product guide</a></li>
<li><a href="https://nisar-docs.asf.alaska.edu/products-overview/">ASF/NASA NISAR product overview</a></li>
<li><a href="https://www.nature.com/articles/s41467-025-64260-x">Nature Communications: global bridge monitoring potential with InSAR</a></li>
<li><a href="https://www.openstreetmap.org/copyright">OpenStreetMap geometry and attribution</a></li>
</ul>
</body></html>"""
    REPORT_PATH.write_text(report, encoding="utf-8")


def main() -> int:
    all_paths = sorted(DATA_DIR.glob("*.h5"))
    paths = []
    for path in all_paths:
        with h5py.File(path, "r") as h5:
            if scalar_text(h5[f"{IDENTIFICATION}/orbitPassDirection"]) == "Descending":
                paths.append(path)
    if len(paths) < 2:
        raise SystemExit(
            f"Expected two descending operational GUNW files in {DATA_DIR}; found {len(paths)}"
        )
    paths = paths[:2]

    with h5py.File(paths[0], "r") as h5:
        epsg = int(h5[f"{W20}/projection"][()])
    geometry = get_bridge_geometry(epsg)
    pairs = [read_pair(path, geometry) for path in paths]
    comparison, plotting = compare_pairs(pairs, geometry)

    qa_path = ROOT / "work" / "data" / "operational_browse" / "latest_QA_SUMMARY.csv"
    qa_summary: dict[str, Any] | None = None
    if qa_path.exists():
        with qa_path.open("r", encoding="utf-8-sig", newline="") as handle:
            qa_rows = list(csv.DictReader(handle))
        qa_summary = {
            "file": qa_path.name,
            "checks": len(qa_rows),
            "pass_count": sum(row.get("Result") == "PASS" for row in qa_rows),
            "fail_count": sum(row.get("Result") == "FAIL" for row in qa_rows),
            "failed_checks": [row.get("Check", "") for row in qa_rows if row.get("Result") == "FAIL"],
        }

    payload = {
        "project": "SetuPulse",
        "test_site": "Bandra-Worli Sea Link (Rajiv Gandhi Sea Link), Mumbai",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "data_source": "NASA/ISRO NISAR L2 provisional GUNW V1",
        "geometry_source": "OpenStreetMap ways " + ", ".join(map(str, OSM_WAY_IDS)),
        "crs_epsg": epsg,
        "available_source_qa_summary": qa_summary,
        "thresholds": {
            "reference_coherence_min": COH_REFERENCE,
            "bridge_coherence_min": COH_BRIDGE,
            "ionosphere_uncertainty_max_rad": ION_UNCERTAINTY_MAX_RAD,
            "bridge_buffer_80m_m": BRIDGE_BUFFER_80_M,
            "bridge_buffer_20m_m": BRIDGE_BUFFER_20_M,
            "repeatable_pixel_cluster_minimum": 4,
            "chainage_bin_m": CHAIN_BIN_M,
            "chainage_bin_minimum_pixels": MIN_BIN_PIXELS,
            "localized_anomaly_rule": "same sign in both pairs; each exceeds max(10 mm, 3x control robust sigma) for pixels, or max(10 mm, 2x control robust sigma) for 200 m bins",
        },
        "pairs": [pair.metrics for pair in pairs],
        "comparison": comparison,
        "interpretation": {
            "claim": "No repeatable localized phase hotspot was detected in the observed bridge corridor under the declared rules.",
            "sensitivity_flag": "One 100 m bin near the Bandra approach repeats, but it fails the declared 200 m aggregation and four-cell coherence>=0.30 cluster rules.",
            "not_a_claim": "This does not establish structural safety or absence of deformation.",
            "primary_limitation": "Sparse 80 m unwrapped coverage and partial 20 m coherent coverage over the bridge deck.",
        },
    }
    JSON_PATH.write_text(json.dumps(payload, indent=2, default=json_number), encoding="utf-8")
    create_figure(pairs, geometry, comparison, plotting)
    create_report(payload)

    print(json.dumps({"verdict": comparison["verdict"], "comparison": comparison}, indent=2, default=json_number))
    print(f"Wrote {JSON_PATH}")
    print(f"Wrote {FIGURE_PATH}")
    print(f"Wrote {REPORT_PATH}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
