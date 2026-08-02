"""SetuPulse multi-asset validation and inspection-priority engine.

The engine keeps four questions separate:

1. Is a mapped bridge large and coherent enough to observe from space?
2. Do independent observability datasets agree?
3. Does a localized phase residual repeat in real NISAR observations?
4. Can the detector recover known injected signals in real noise without
   producing too many alerts on nearby negative-control lines?

None of those questions is a structural safety assessment.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import html
import json
import math
import re
import sys
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Sequence

import h5py
import matplotlib.pyplot as plt
import numpy as np
import rasterio
import requests
import shapefile
from pyproj import Transformer
from scipy.stats import pearsonr
from shapely.geometry import LineString, Point, shape
from shapely.ops import substring, transform


ROOT = Path(__file__).resolve().parents[2]
OUTPUTS = ROOT / "outputs"
WORK_DATA = ROOT / "work" / "data"
ENGINE_DIR = OUTPUTS / "setu-pulse-engine"
CROPPED = WORK_DATA / "validation_sources" / "cropped_n20e072"
OSM_PATH = WORK_DATA / "osm_bridges_n20e072.json"
GUNW_DIR = WORK_DATA / "operational_gunw"
SENTINEL_SHP = WORK_DATA / "validation_sources" / "snt_availability" / "asc_dsc_sent"
POWER_CACHE = WORK_DATA / "nasa_power_mumbai_20260620_20260725.json"

INVENTORY_CSV = OUTPUTS / "SetuPulse_bridge_inventory.csv"
RESULTS_JSON = OUTPUTS / "SetuPulse_validation_results.json"
CASES_CSV = OUTPUTS / "SetuPulse_operational_cases.csv"
FIGURE_PNG = OUTPUTS / "SetuPulse_validation_benchmark.png"
REPORT_HTML = OUTPUTS / "SetuPulse_validation_report.html"

TILE_BOUNDS = (72.0, 19.0, 73.0, 20.0)
SEASONS = ("winter", "spring", "summer", "fall")
COHERENCE_MIN = 0.30
OPERATIONAL_EPSG = 32643
OPERATIONAL_SEGMENT_MAX_M = 4000.0
OPERATIONAL_CONTROL_OUTER_M = 1500.0
OPERATIONAL_CONTROL_INNER_M = 250.0
NEGATIVE_OFFSET_M = (350.0, -350.0, 700.0, -700.0)
INJECTION_AMPLITUDES_MM = (8.0, 10.0, 15.0, 20.0, 30.0, 40.0)
INJECTION_CENTRE_FRACTIONS = (0.25, 0.5, 0.75)

sys.path.insert(0, str(OUTPUTS))
import setu_pulse_operational_test as core  # noqa: E402


@dataclass
class BridgeAsset:
    osm_id: int
    name: str
    mode: str
    status: str
    length_m: float
    line_wgs84: LineString
    tags: dict[str, str]


@dataclass
class OperationalUnit:
    unit_id: str
    osm_id: int | None
    name: str
    parent_length_m: float
    segment_length_m: float
    line_utm: LineString
    inventory: dict[str, Any]


@dataclass(frozen=True)
class DetectorParameters:
    coherence_min: float
    sigma_multiplier: float
    floor_mm: float
    min_pixels: int
    window_m: float = 100.0
    step_m: float = 20.0


@dataclass
class Profile:
    label: str
    orbit: str
    chainage_m: np.ndarray
    residual_local_mm: np.ndarray
    coherence: np.ndarray
    control_sigma_mm: float


@dataclass
class UnitRun:
    unit: OperationalUnit
    pairs: list[core.PairArrays]
    target_profiles: list[Profile]
    negative_profiles: list[list[Profile]]
    negative_labels: list[str]
    pair_summaries: list[dict[str, Any]]


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def serializable(value: Any) -> Any:
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        number = float(value)
        return number if math.isfinite(number) else None
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, Path):
        return str(value)
    raise TypeError(type(value).__name__)


def normalized_name(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", value.lower()).strip()


def classify_asset(tags: dict[str, str]) -> tuple[str, str]:
    highway = tags.get("highway", "")
    railway = tags.get("railway", "")
    lifecycle = " ".join(
        str(tags.get(key, "")).lower()
        for key in ("construction", "proposed", "disused", "abandoned")
    )
    values = {highway.lower(), railway.lower(), tags.get("bridge", "").lower()}
    if values & {"construction", "proposed", "abandoned", "disused"} or any(
        token in lifecycle for token in ("construction", "proposed", "abandoned", "disused")
    ):
        status = "non_operational_or_uncertain"
    else:
        status = "mapped_operational"
    if highway:
        mode = "road"
    elif railway:
        mode = "rail"
    else:
        mode = "other"
    return mode, status


def load_osm_assets() -> list[BridgeAsset]:
    payload = json.loads(OSM_PATH.read_text(encoding="utf-8"))
    projector = Transformer.from_crs(4326, OPERATIONAL_EPSG, always_xy=True).transform
    assets: list[BridgeAsset] = []
    for element in payload.get("elements", []):
        points = element.get("geometry") or []
        if len(points) < 2:
            continue
        line = LineString([(item["lon"], item["lat"]) for item in points])
        if line.is_empty or not line.is_valid:
            continue
        tags = {str(key): str(value) for key, value in element.get("tags", {}).items()}
        mode, status = classify_asset(tags)
        length = float(transform(projector, line).length)
        name = tags.get("name") or tags.get("ref") or f"OSM bridge way {element['id']}"
        assets.append(
            BridgeAsset(
                osm_id=int(element["id"]),
                name=name,
                mode=mode,
                status=status,
                length_m=length,
                line_wgs84=line,
                tags=tags,
            )
        )
    return assets


def raster_cells(line: LineString, dataset: rasterio.io.DatasetReader) -> list[tuple[int, int]]:
    projector = Transformer.from_crs(4326, OPERATIONAL_EPSG, always_xy=True).transform
    metric_line = transform(projector, line)
    sample_count = max(2, int(math.ceil(metric_line.length / 25.0)) + 1)
    inverse = Transformer.from_crs(OPERATIONAL_EPSG, 4326, always_xy=True).transform
    points_metric = [metric_line.interpolate(distance, normalized=True) for distance in np.linspace(0, 1, sample_count)]
    points = [transform(inverse, point) for point in points_metric]
    cells: set[tuple[int, int]] = set()
    for point in points:
        if not (
            dataset.bounds.left <= point.x <= dataset.bounds.right
            and dataset.bounds.bottom <= point.y <= dataset.bounds.top
        ):
            continue
        row, col = dataset.index(point.x, point.y)
        if 0 <= row < dataset.height and 0 <= col < dataset.width:
            cells.add((int(row), int(col)))
    return sorted(cells)


def valid_values(array: np.ndarray, cells: Sequence[tuple[int, int]], scale: float = 1.0) -> np.ndarray:
    if not cells:
        return np.array([], dtype=float)
    values = np.array([array[row, col] for row, col in cells], dtype=float) / scale
    values[~np.isfinite(values)] = np.nan
    values[values <= 0] = np.nan
    return values[np.isfinite(values)]


def raster_samples(
    line: LineString, dataset: rasterio.io.DatasetReader, array: np.ndarray, spacing_m: float = 50.0
) -> np.ndarray:
    projector = Transformer.from_crs(4326, OPERATIONAL_EPSG, always_xy=True).transform
    inverse = Transformer.from_crs(OPERATIONAL_EPSG, 4326, always_xy=True).transform
    metric = transform(projector, line)
    count = max(2, int(math.ceil(metric.length / spacing_m)) + 1)
    points = [transform(inverse, metric.interpolate(value, normalized=True)) for value in np.linspace(0, 1, count)]
    cells: set[tuple[int, int]] = set()
    for point in points:
        if dataset.bounds.left <= point.x <= dataset.bounds.right and dataset.bounds.bottom <= point.y <= dataset.bounds.top:
            row, col = dataset.index(point.x, point.y)
            if 0 <= row < dataset.height and 0 <= col < dataset.width:
                cells.add((int(row), int(col)))
    if not cells:
        return np.array([], dtype=float)
    values = np.array([array[row, col] for row, col in cells], dtype=float)
    if dataset.nodata is not None:
        values[values == dataset.nodata] = np.nan
    return values[np.isfinite(values)]


def paper_monitoring_score(availability_fraction: float, ps_count_100m: float) -> float:
    """Reproduce the PS-availability class thresholds published with the benchmark."""
    if not math.isfinite(availability_fraction) or not math.isfinite(ps_count_100m):
        return 0.0
    p, count = availability_fraction, ps_count_100m
    if p < 0.2:
        return 0.2 if count < 10 else 0.4
    if p < 0.4:
        return 0.2 if count < 3 else 0.4 if count < 10 else 0.6
    if p < 0.6:
        return 0.2 if count < 1 else 0.4 if count < 5 else 0.6 if count < 10 else 0.8
    if p < 0.8:
        return 0.2 if count < 1 else 0.4 if count < 3 else 0.6 if count < 5 else 0.8 if count < 10 else 1.0
    return 0.4 if count < 1 else 0.6 if count < 3 else 0.8 if count < 5 else 1.0


def score_label(score: float) -> str:
    if score >= 0.8:
        return "very_high"
    if score >= 0.6:
        return "high"
    if score >= 0.4:
        return "medium"
    if score > 0:
        return "low"
    return "unavailable"


def load_sentinel_coverage() -> list[tuple[Any, dict[str, str]]]:
    reader = shapefile.Reader(str(SENTINEL_SHP))
    fields = [field[0] for field in reader.fields[1:]]
    west, south, east, north = TILE_BOUNDS
    coverage: list[tuple[Any, dict[str, str]]] = []
    for shp_record in reader.iterShapeRecords():
        bbox = shp_record.shape.bbox
        if bbox[2] < west or bbox[0] > east or bbox[3] < south or bbox[1] > north:
            continue
        try:
            geometry = shape(shp_record.shape.__geo_interface__)
        except Exception:
            continue
        record = {key: str(value) for key, value in zip(fields, shp_record.record)}
        coverage.append((geometry, record))
    return coverage


def minimum_repeat_days(dates: list[datetime]) -> int | None:
    unique = sorted(set(dates))
    if len(unique) < 2:
        return None
    return min((second - first).days for first, second in zip(unique, unique[1:]))


def sentinel_metrics(point: Point, coverage: list[tuple[Any, dict[str, str]]]) -> dict[str, Any]:
    by_direction_track: dict[tuple[str, str], list[datetime]] = defaultdict(list)
    acquisitions = 0
    for geometry, record in coverage:
        if not geometry.covers(point):
            continue
        try:
            date = datetime.fromisoformat(record["Name"][:19])
        except (KeyError, ValueError):
            continue
        direction = record.get("flight_dir", "unknown").lower()
        track = record.get("OrbitRelat", "unknown")
        by_direction_track[(direction, track)].append(date)
        acquisitions += 1
    result: dict[str, Any] = {"acquisition_footprints": acquisitions}
    for direction in ("ascending", "descending"):
        repeats = [
            minimum_repeat_days(dates)
            for (current, _), dates in by_direction_track.items()
            if current == direction
        ]
        finite = [value for value in repeats if value is not None]
        result[f"{direction}_tracks"] = sum(current == direction for current, _ in by_direction_track)
        result[f"{direction}_minimum_repeat_days"] = min(finite) if finite else None
    return result


def fetch_nasa_power() -> dict[str, Any]:
    if POWER_CACHE.exists():
        return json.loads(POWER_CACHE.read_text(encoding="utf-8"))
    params = {
        "parameters": "T2M,T2M_MAX,T2M_MIN,PRECTOTCORR,RH2M",
        "community": "RE",
        "longitude": 72.90,
        "latitude": 19.10,
        "start": "20260620",
        "end": "20260725",
        "format": "JSON",
        "time-standard": "UTC",
    }
    response = requests.get(
        "https://power.larc.nasa.gov/api/temporal/daily/point",
        params=params,
        headers={"User-Agent": "SetuPulse validation research"},
        timeout=90,
    )
    response.raise_for_status()
    payload = response.json()
    POWER_CACHE.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return payload


def weather_for_pairs(pairs: Sequence[core.PairArrays]) -> tuple[dict[str, Any], dict[str, Any]]:
    try:
        raw = fetch_nasa_power()
    except Exception as error:
        return {}, {"status": "unavailable", "error": f"{type(error).__name__}: {error}"}
    parameters = raw.get("properties", {}).get("parameter", {})

    def value(parameter: str, date_key: str) -> float | None:
        result = parameters.get(parameter, {}).get(date_key)
        if result is None or float(result) <= -900:
            return None
        return float(result)

    by_pair: dict[str, Any] = {}
    for pair in pairs:
        reference = str(pair.metrics["reference_start"])[:10].replace("-", "")
        secondary = str(pair.metrics["secondary_start"])[:10].replace("-", "")
        days = sorted(
            key
            for key in parameters.get("T2M", {})
            if reference <= key <= secondary
        )
        precipitation = [value("PRECTOTCORR", day) for day in days]
        precipitation = [item for item in precipitation if item is not None]
        t_ref = value("T2M", reference)
        t_sec = value("T2M", secondary)
        by_pair[pair.label] = {
            "reference_date": reference,
            "secondary_date": secondary,
            "daily_mean_temperature_reference_c": t_ref,
            "daily_mean_temperature_secondary_c": t_sec,
            "temperature_delta_c": (t_sec - t_ref) if t_ref is not None and t_sec is not None else None,
            "interval_precipitation_total_mm": float(sum(precipitation)) if precipitation else None,
            "reference_relative_humidity_percent": value("RH2M", reference),
            "secondary_relative_humidity_percent": value("RH2M", secondary),
            "temporal_resolution": "daily UTC reanalysis/near-real-time grid value; not bridge-deck temperature",
        }
    metadata = {
        "status": "available",
        "source": "NASA POWER Daily API",
        "documentation": "https://power.larc.nasa.gov/docs/services/api/temporal/daily/",
        "point": {"longitude": 72.90, "latitude": 19.10},
        "parameters": ["T2M", "T2M_MAX", "T2M_MIN", "PRECTOTCORR", "RH2M"],
        "cache_file": POWER_CACHE.name,
        "pair_covariates": by_pair,
    }
    return by_pair, metadata


def analyze_inventory(assets: list[BridgeAsset]) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    raster_paths: dict[str, tuple[Path, float]] = {}
    for season in SEASONS:
        raster_paths[f"rho_{season}"] = (WORK_DATA / f"N20E072_{season}_vv_rho.tif", 1000.0)
        raster_paths[f"coh12_{season}"] = (WORK_DATA / f"N20E072_{season}_vv_COH12.tif", 100.0)
        raster_paths[f"amplitude_{season}"] = (WORK_DATA / f"N20E072_{season}_vv_AMP.tif", 1.0)
    raster_paths["incidence"] = (WORK_DATA / "N20E072_034D_inc.tif", 1.0)

    opened: dict[str, rasterio.io.DatasetReader] = {}
    arrays: dict[str, np.ndarray] = {}
    for key, (path, _) in raster_paths.items():
        opened[key] = rasterio.open(path)
        arrays[key] = opened[key].read(1).astype(float)

    auxiliary_paths = {
        "predicted_ps": CROPPED / "predicted_ps_asia_n20e072.tif",
        "landslide_hazard": CROPPED / "landslide_hazard_n20e072.tif",
        "subsidence_hazard": CROPPED / "subsidence_hazard_n20e072.tif",
    }
    auxiliary = {key: rasterio.open(path) for key, path in auxiliary_paths.items()}
    auxiliary_arrays = {key: dataset.read(1).astype(float) for key, dataset in auxiliary.items()}
    coverage = load_sentinel_coverage()

    rows: list[dict[str, Any]] = []
    base = opened["rho_summer"]
    for asset in assets:
        cells = raster_cells(asset.line_wgs84, base)
        row: dict[str, Any] = {
            "osm_id": asset.osm_id,
            "name": asset.name,
            "mode": asset.mode,
            "status": asset.status,
            "length_m": asset.length_m,
            "distinct_100m_cells": len(cells),
            "bridge_tag": asset.tags.get("bridge"),
            "highway": asset.tags.get("highway"),
            "railway": asset.tags.get("railway"),
        }
        rho_medians, rho_fractions, coh_medians = [], [], []
        for season in SEASONS:
            rho = valid_values(arrays[f"rho_{season}"], cells, 1000.0)
            coh = valid_values(arrays[f"coh12_{season}"], cells, 100.0)
            amp = valid_values(arrays[f"amplitude_{season}"], cells, 1.0)
            row[f"rho_{season}_median"] = float(np.median(rho)) if rho.size else None
            row[f"rho_{season}_fraction_ge_0_30"] = float(np.mean(rho >= 0.30)) if rho.size else None
            row[f"coh12_{season}_median"] = float(np.median(coh)) if coh.size else None
            row[f"amplitude_{season}_median"] = float(np.median(amp)) if amp.size else None
            rho_medians.append(row[f"rho_{season}_median"])
            rho_fractions.append(row[f"rho_{season}_fraction_ge_0_30"])
            coh_medians.append(row[f"coh12_{season}_median"])
        incidence = valid_values(arrays["incidence"], cells)
        row["incidence_angle_median_deg"] = float(np.median(incidence)) if incidence.size else None

        ps = raster_samples(asset.line_wgs84, auxiliary["predicted_ps"], auxiliary_arrays["predicted_ps"])
        ps = ps[(ps >= 0) & (ps < 255)]
        ps_fraction = float(np.mean(ps > 0)) if ps.size else 0.0
        ps_count = float(np.mean(ps)) if ps.size else 0.0
        monitoring = paper_monitoring_score(ps_fraction, ps_count)
        row.update(
            predicted_ps_sample_cells=int(ps.size),
            predicted_ps_availability_fraction=ps_fraction,
            predicted_ps_count_100m_mean=ps_count,
            published_monitoring_score=monitoring,
            published_monitoring_class=score_label(monitoring),
        )
        for key in ("landslide_hazard", "subsidence_hazard"):
            values = raster_samples(asset.line_wgs84, auxiliary[key], auxiliary_arrays[key])
            values = values[(values >= 0) & np.isfinite(values)]
            row[f"{key}_median"] = float(np.median(values)) if values.size else None
            row[f"{key}_maximum"] = float(np.max(values)) if values.size else None

        rho_gate = sum(value is not None and value >= 0.30 for value in rho_medians) >= 3
        fraction_gate = sum(value is not None and value >= 0.50 for value in rho_fractions) >= 3
        coh_gate = sum(value is not None and value >= 0.30 for value in coh_medians) >= 3
        coherence_ready = rho_gate and fraction_gate and coh_gate
        ps_ready = monitoring >= 0.60
        row["seasonal_coherence_ready"] = coherence_ready
        if asset.length_m < 80 or len(cells) < 2:
            observability = "too_short_or_sparse"
        elif coherence_ready and monitoring >= 0.60:
            observability = "high"
        elif coherence_ready or monitoring >= 0.40:
            observability = "medium"
        else:
            observability = "low"
        row["observability_class"] = observability
        row["cross_dataset_agreement"] = (
            "agree_observable" if coherence_ready and ps_ready else
            "agree_limited" if not coherence_ready and not ps_ready else
            "discordant_coherence_higher" if coherence_ready else
            "discordant_ps_higher"
        )
        midpoint = asset.line_wgs84.interpolate(0.5, normalized=True)
        row.update(sentinel_metrics(midpoint, coverage))
        rows.append(row)

    for dataset in [*opened.values(), *auxiliary.values()]:
        dataset.close()

    counts = Counter(row["observability_class"] for row in rows)
    agreement = Counter(row["cross_dataset_agreement"] for row in rows)
    summary = {
        "osm_bridge_ways": len(rows),
        "ways_ge_100m": sum(row["length_m"] >= 100 for row in rows),
        "mapped_operational": sum(row["status"] == "mapped_operational" for row in rows),
        "observability_counts": dict(counts),
        "cross_dataset_agreement_counts": dict(agreement),
        "seasonal_sentinel_layers_used": 13,
        "auxiliary_rasters_used": 3,
        "sentinel_acquisition_footprints_intersecting_tile": len(coverage),
    }
    return rows, summary


def representative_segment(line: LineString, maximum_length: float = OPERATIONAL_SEGMENT_MAX_M) -> LineString:
    if line.length <= maximum_length:
        return line
    start = (line.length - maximum_length) / 2.0
    return LineString(substring(line, start, start + maximum_length).coords)


def select_operational_units(
    assets: list[BridgeAsset], inventory: list[dict[str, Any]], maximum: int
) -> list[OperationalUnit]:
    rows_by_id = {int(row["osm_id"]): row for row in inventory}
    assets_by_id = {asset.osm_id: asset for asset in assets}
    project = Transformer.from_crs(4326, OPERATIONAL_EPSG, always_xy=True).transform

    units: list[OperationalUnit] = []
    # The exact centerline used in the original test remains a fixed anchor so
    # the multi-site engine must reproduce, not silently replace, that result.
    anchor_geometry = core.get_bridge_geometry(OPERATIONAL_EPSG)
    anchor_row = next(
        (
            row
            for row in inventory
            if "bandra" in row["name"].lower() or int(row["osm_id"]) in core.OSM_WAY_IDS
        ),
        {},
    )
    units.append(
        OperationalUnit(
            unit_id="anchor-bandra-worli-sea-link",
            osm_id=None,
            name="Bandra-Worli Sea Link (fixed reproducibility anchor)",
            parent_length_m=float(anchor_geometry.chain.length),
            segment_length_m=float(anchor_geometry.chain.length),
            line_utm=anchor_geometry.chain,
            inventory=dict(anchor_row),
        )
    )

    candidates = [
        row
        for row in inventory
        if row["status"] == "mapped_operational"
        and row["mode"] in {"road", "rail"}
        and 300.0 <= row["length_m"] <= 30_000.0
        and row["observability_class"] in {"high", "medium"}
        and row["distinct_100m_cells"] >= 3
    ]
    candidates.sort(
        key=lambda row: (
            row["published_monitoring_score"],
            bool(row["seasonal_coherence_ready"]),
            min(row["length_m"], 8000.0),
        ),
        reverse=True,
    )
    # Deliberately mix sea crossings, creek crossings, road flyovers and
    # elevated rail instead of allowing the longest metro viaducts to dominate.
    priority_names = [
        "atal setu",
        "vashi bridge",
        "new vashi bridge",
        "mulund airoli bridge",
        "ghatkopar mankhurd link road flyover",
        "eastern freeway",
        "king s circle flyover",
        "nitin cadbury junction flyover",
        "mumbai metro line 1",
        "mumbai monorail line 1",
        "line 7",
        "bkc connector",
    ]
    diverse: list[dict[str, Any]] = []
    included_ids: set[int] = set()
    for requested in priority_names:
        match = next(
            (
                row
                for row in candidates
                if normalized_name(row["name"]) == requested
                and int(row["osm_id"]) not in included_ids
            ),
            None,
        )
        if match is not None:
            diverse.append(match)
            included_ids.add(int(match["osm_id"]))
    diverse.extend(row for row in candidates if int(row["osm_id"]) not in included_ids)
    candidates = diverse
    used_names = {"bandra worli sea link", "rajiv gandhi sea link"}
    unnamed_limit = 3
    unnamed_used = 0
    for row in candidates:
        if len(units) >= maximum:
            break
        asset = assets_by_id[int(row["osm_id"])]
        key = normalized_name(asset.name)
        is_unnamed = key.startswith("osm bridge way")
        if key in used_names or (is_unnamed and unnamed_used >= unnamed_limit):
            continue
        metric_line = transform(project, asset.line_wgs84)
        segment = representative_segment(metric_line)
        if segment.length < 300:
            continue
        units.append(
            OperationalUnit(
                unit_id=f"osm-{asset.osm_id}",
                osm_id=asset.osm_id,
                name=asset.name,
                parent_length_m=asset.length_m,
                segment_length_m=float(segment.length),
                line_utm=segment,
                inventory=dict(row),
            )
        )
        used_names.add(key)
        unnamed_used += int(is_unnamed)
    return units


def geometry_for_unit(unit: OperationalUnit) -> core.Geometry:
    outer = unit.line_utm.buffer(OPERATIONAL_CONTROL_OUTER_M)
    controls = outer.difference(unit.line_utm.buffer(OPERATIONAL_CONTROL_INNER_M))
    return core.Geometry(
        epsg=OPERATIONAL_EPSG,
        lines=[unit.line_utm],
        union=unit.line_utm,
        chain=unit.line_utm,
        controls=controls,
        roi=outer.envelope,
    )


def offset_line(line: LineString, distance: float) -> LineString | None:
    side = "left" if distance > 0 else "right"
    shifted = line.parallel_offset(abs(distance), side, join_style=2)
    if shifted.is_empty:
        return None
    if shifted.geom_type == "MultiLineString":
        shifted = max(shifted.geoms, key=lambda item: item.length)
    if shifted.geom_type != "LineString" or shifted.length < 0.7 * line.length:
        return None
    return LineString(shifted.coords)


def make_profile(pair: core.PairArrays, line: LineString, label: str) -> Profile:
    mask = (
        core.mesh_mask(line.buffer(core.BRIDGE_BUFFER_20_M), pair.x20, pair.y20)
        & np.isfinite(pair.residual_mm)
        & np.isfinite(pair.coherence20)
        & (pair.coherence20 >= 0.20)
    )
    chainage = core.chainage_for_pixels(mask, pair.x20, pair.y20, line)
    values = pair.residual_mm[mask]
    local = values - np.nanmedian(values) if values.size else values
    return Profile(
        label=pair.label,
        orbit=pair.metrics["orbit_pass_direction"],
        chainage_m=chainage,
        residual_local_mm=local,
        coherence=pair.coherence20[mask],
        control_sigma_mm=float(pair.metrics["wrapped_control_residual_robust_sigma_mm"]),
    )


def run_operational_units(
    units: list[OperationalUnit], h5_paths: list[Path]
) -> tuple[list[UnitRun], list[dict[str, Any]]]:
    successful: list[UnitRun] = []
    failures: list[dict[str, Any]] = []
    for index, unit in enumerate(units, start=1):
        print(f"[{index}/{len(units)}] NISAR screening: {unit.name}", flush=True)
        geometry = geometry_for_unit(unit)
        try:
            pairs = [core.read_pair(path, geometry) for path in h5_paths]
            targets = [make_profile(pair, unit.line_utm, "bridge") for pair in pairs]
            negative_profiles: list[list[Profile]] = []
            negative_labels: list[str] = []
            for distance in NEGATIVE_OFFSET_M:
                shifted = offset_line(unit.line_utm, distance)
                if shifted is None:
                    continue
                profiles = [make_profile(pair, shifted, f"offset_{distance:+.0f}m") for pair in pairs]
                if all(len(profile.chainage_m) >= 3 for profile in profiles):
                    negative_profiles.append(profiles)
                    negative_labels.append(f"parallel offset {distance:+.0f} m")
            pair_summaries = [
                {
                    "label": pair.label,
                    "orbit": pair.metrics["orbit_pass_direction"],
                    "valid_pixels_coherence_ge_0_30": int(
                        np.count_nonzero(
                            (profile.coherence >= 0.30) & np.isfinite(profile.residual_local_mm)
                        )
                    ),
                    "median_coherence": float(np.nanmedian(profile.coherence))
                    if len(profile.coherence)
                    else None,
                    "control_robust_sigma_mm": profile.control_sigma_mm,
                    "reference_pixels": pair.metrics["reference_pixels_after_robust_filter"],
                }
                for pair, profile in zip(pairs, targets)
            ]
            successful.append(
                UnitRun(
                    unit=unit,
                    pairs=pairs,
                    target_profiles=targets,
                    negative_profiles=negative_profiles,
                    negative_labels=negative_labels,
                    pair_summaries=pair_summaries,
                )
            )
        except Exception as error:
            failures.append(
                {
                    "unit_id": unit.unit_id,
                    "name": unit.name,
                    "error_type": type(error).__name__,
                    "error": str(error),
                }
            )
            print(f"  no result: {type(error).__name__}: {error}", flush=True)
    return successful, failures


def descending_indices(profiles: Sequence[Profile]) -> list[int]:
    return [index for index, profile in enumerate(profiles) if profile.orbit == "Descending"]


def adjusted_profile(
    profile: Profile,
    parameters: DetectorParameters,
    injection_center: float | None = None,
    injection_amplitude: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    keep = (
        np.isfinite(profile.residual_local_mm)
        & np.isfinite(profile.coherence)
        & (profile.coherence >= parameters.coherence_min)
    )
    chainage = profile.chainage_m[keep]
    values = profile.residual_local_mm[keep].copy()
    if injection_center is not None and injection_amplitude:
        injected = np.abs(chainage - injection_center) <= parameters.window_m / 2.0
        values[injected] += injection_amplitude
        if values.size:
            values -= np.nanmedian(values)
    return chainage, values


def evaluate_center(
    profiles: Sequence[Profile],
    center: float,
    parameters: DetectorParameters,
    injection_center: float | None = None,
    injection_amplitude: float = 0.0,
) -> dict[str, Any]:
    values, counts, thresholds, passes = [], [], [], []
    for profile in profiles:
        chainage, residual = adjusted_profile(
            profile, parameters, injection_center, injection_amplitude
        )
        selected = np.abs(chainage - center) <= parameters.window_m / 2.0
        count = int(np.count_nonzero(selected))
        value = float(np.nanmedian(residual[selected])) if count >= parameters.min_pixels else float("nan")
        threshold = max(parameters.floor_mm, parameters.sigma_multiplier * profile.control_sigma_mm)
        values.append(value)
        counts.append(count)
        thresholds.append(threshold)
        passes.append(bool(math.isfinite(value) and abs(value) >= threshold))
    finite_signs = [int(np.sign(value)) for value in values if math.isfinite(value)]
    same_sign = len(finite_signs) == len(values) and len(set(finite_signs)) == 1
    return {
        "values_mm": values,
        "counts": counts,
        "thresholds_mm": thresholds,
        "passes": passes,
        "detected": bool(all(passes) and same_sign),
        "same_sign": same_sign,
    }


def scan_profile(profiles: Sequence[Profile], parameters: DetectorParameters) -> list[dict[str, Any]]:
    if not profiles:
        return []
    maximum = min(
        (float(np.nanmax(profile.chainage_m)) for profile in profiles if len(profile.chainage_m)),
        default=0.0,
    )
    if maximum < parameters.window_m:
        return []
    centers = np.arange(
        parameters.window_m / 2.0,
        maximum - parameters.window_m / 2.0 + parameters.step_m,
        parameters.step_m,
    )
    hits = []
    for center in centers:
        result = evaluate_center(profiles, float(center), parameters)
        if result["detected"]:
            hits.append({"center_m": float(center), **result})
    return hits


def stable_split(unit_id: str) -> str:
    bucket = int(hashlib.sha256(unit_id.encode("utf-8")).hexdigest()[:8], 16) % 10
    return "train" if bucket < 7 else "test"


def validation_metrics(
    runs: Sequence[UnitRun], parameters: DetectorParameters, amplitude_mm: float = 20.0
) -> dict[str, Any]:
    negative_total = 0
    negative_alerts = 0
    negative_alert_details: list[dict[str, Any]] = []
    positive_total = 0
    positive_recovered = 0
    for run in runs:
        indices = descending_indices(run.target_profiles)
        if len(indices) < 2:
            continue
        targets = [run.target_profiles[index] for index in indices[:2]]
        for control_index, controls in enumerate(run.negative_profiles):
            selected = [controls[index] for index in indices[:2]]
            negative_total += 1
            hits = scan_profile(selected, parameters)
            negative_alerts += int(bool(hits))
            if hits:
                negative_alert_details.append(
                    {
                        "unit_id": run.unit.unit_id,
                        "name": run.unit.name,
                        "control": run.negative_labels[control_index],
                        "hit_centers_m": group_hit_centers(hits),
                    }
                )
        length = run.unit.segment_length_m
        for fraction in INJECTION_CENTRE_FRACTIONS:
            center = length * fraction
            if center < parameters.window_m or center > length - parameters.window_m:
                continue
            positive_total += 1
            result = evaluate_center(
                targets,
                center,
                parameters,
                injection_center=center,
                injection_amplitude=amplitude_mm,
            )
            positive_recovered += int(result["detected"])
    return {
        "negative_controls": negative_total,
        "negative_alerts": negative_alerts,
        "negative_alert_details": negative_alert_details,
        "false_positive_rate": negative_alerts / negative_total if negative_total else None,
        "injected_trials": positive_total,
        "injected_recovered": positive_recovered,
        "injection_recall": positive_recovered / positive_total if positive_total else None,
        "injection_amplitude_mm": amplitude_mm,
    }


def calibrate_detector(runs: list[UnitRun]) -> tuple[DetectorParameters, dict[str, Any]]:
    train = [run for run in runs if stable_split(run.unit.unit_id) == "train"]
    test = [run for run in runs if stable_split(run.unit.unit_id) == "test"]
    if len(train) < 2:
        train, test = runs[: max(2, len(runs) - 1)], runs[max(2, len(runs) - 1) :]
    if not test:
        test = train[-1:]
        train = train[:-1] or test

    candidates: list[tuple[tuple[float, ...], DetectorParameters, dict[str, Any]]] = []
    for coherence in (0.25, 0.30, 0.35):
        for multiplier in (1.5, 2.0, 2.5, 3.0):
            for floor in (8.0, 10.0, 12.0):
                for minimum in (3, 4, 6):
                    parameters = DetectorParameters(coherence, multiplier, floor, minimum)
                    metrics = validation_metrics(train, parameters, amplitude_mm=20.0)
                    fpr = metrics["false_positive_rate"]
                    recall = metrics["injection_recall"]
                    if fpr is None or recall is None:
                        continue
                    feasible = 1.0 if fpr <= 0.05 else 0.0
                    objective = (
                        feasible,
                        recall - 2.0 * fpr,
                        -fpr,
                        multiplier,
                        floor,
                        minimum,
                        coherence,
                    )
                    candidates.append((objective, parameters, metrics))
    if not candidates:
        raise RuntimeError("No detector parameter candidate could be evaluated")
    _, selected, training_metrics = max(candidates, key=lambda item: item[0])
    recovery = [
        validation_metrics(test, selected, amplitude_mm=amplitude)
        for amplitude in INJECTION_AMPLITUDES_MM
    ]
    return selected, {
        "split_rule": "deterministic 70/30 split by SHA-256 of operational unit ID",
        "training_units": [run.unit.unit_id for run in train],
        "held_out_units": [run.unit.unit_id for run in test],
        "candidate_parameter_sets": len(candidates),
        "selection_constraint": "prefer <=5% negative-control false-positive rate, then maximize 20 mm injection recall",
        "training_false_positive_constraint_met": bool(
            training_metrics["false_positive_rate"] is not None
            and training_metrics["false_positive_rate"] <= 0.05
        ),
        "selected_parameters": asdict(selected),
        "training_metrics": training_metrics,
        "held_out_recovery_curve": recovery,
        "negative_control_definition": "parallel lines offset 350 m and 700 m on both sides, evaluated in the same real NISAR residual field",
        "positive_definition": "known localized phase-equivalent signals injected into real bridge-pixel noise; labels are synthetic, backgrounds are real",
    }


def los_east_at_point(path: Path, point_utm: Point) -> float:
    with h5py.File(path, "r") as h5:
        radar = h5[core.RADAR]
        x = np.asarray(radar["xCoordinates"])
        y = np.asarray(radar["yCoordinates"])
        heights = np.asarray(radar["heightAboveEllipsoid"])
        height_index = int(np.argmin(np.abs(heights)))
        values = np.asarray(radar["losUnitVectorX"][height_index, :, :], dtype=float)
        return float(core.make_interpolator(x, y, values)([[point_utm.y, point_utm.x]])[0])


def group_hit_centers(hits: list[dict[str, Any]]) -> list[float]:
    if not hits:
        return []
    values = sorted(hit["center_m"] for hit in hits)
    groups: list[list[float]] = [[values[0]]]
    for value in values[1:]:
        if value - groups[-1][-1] <= 20.1:
            groups[-1].append(value)
        else:
            groups.append([value])
    return [float(np.median(group)) for group in groups]


def analyze_case(
    run: UnitRun,
    parameters: DetectorParameters,
    h5_paths: list[Path],
    weather_by_pair: dict[str, Any],
) -> dict[str, Any]:
    desc_indices = descending_indices(run.target_profiles)
    base: dict[str, Any] = {
        "unit_id": run.unit.unit_id,
        "osm_id": run.unit.osm_id,
        "name": run.unit.name,
        "parent_length_m": run.unit.parent_length_m,
        "tested_segment_length_m": run.unit.segment_length_m,
        "inventory_observability": run.unit.inventory.get("observability_class"),
        "published_monitoring_score": run.unit.inventory.get("published_monitoring_score"),
        "landslide_hazard_maximum": run.unit.inventory.get("landslide_hazard_maximum"),
        "subsidence_hazard_maximum": run.unit.inventory.get("subsidence_hazard_maximum"),
        "pair_summaries": run.pair_summaries,
        "negative_control_lines": len(run.negative_profiles),
    }
    if len(desc_indices) < 2:
        return {
            **base,
            "status": "INSUFFICIENT_SAME_ORBIT_DATA",
            "candidate": None,
            "interpretation": "Fewer than two descending observations were usable.",
        }
    desc_profiles = [run.target_profiles[index] for index in desc_indices[:2]]
    if any(
        np.count_nonzero(profile.coherence >= parameters.coherence_min) < parameters.min_pixels
        for profile in desc_profiles
    ):
        return {
            **base,
            "status": "INSUFFICIENT_COHERENT_PIXELS",
            "candidate": None,
            "interpretation": "The target did not meet the calibrated coherent-pixel support rule.",
        }

    width_sensitivity: list[dict[str, Any]] = []
    hits_by_width: dict[float, list[dict[str, Any]]] = {}
    for width in (80.0, 100.0, 120.0, 150.0, 200.0):
        current = DetectorParameters(
            parameters.coherence_min,
            parameters.sigma_multiplier,
            parameters.floor_mm,
            parameters.min_pixels,
            width,
            parameters.step_m,
        )
        hits = scan_profile(desc_profiles, current)
        hits_by_width[width] = hits
        width_sensitivity.append(
            {
                "window_m": width,
                "hit_windows": len(hits),
                "candidate_centers_m": group_hit_centers(hits),
            }
        )

    supported_widths = [width for width, hits in hits_by_width.items() if hits]
    if not supported_widths:
        control_alerts = 0
        for controls in run.negative_profiles:
            selected = [controls[index] for index in desc_indices[:2]]
            control_alerts += int(bool(scan_profile(selected, parameters)))
        return {
            **base,
            "status": "NO_REPEATABLE_LOCALIZED_CANDIDATE",
            "candidate": None,
            "width_sensitivity": width_sensitivity,
            "negative_control_alerts": control_alerts,
            "interpretation": "No localized same-sign residual repeated in both descending observations under the calibrated detector.",
        }

    candidate_width = 100.0 if hits_by_width.get(100.0) else min(supported_widths)
    candidate_parameters = DetectorParameters(
        parameters.coherence_min,
        parameters.sigma_multiplier,
        parameters.floor_mm,
        parameters.min_pixels,
        candidate_width,
        parameters.step_m,
    )
    preferred_hits = hits_by_width[candidate_width]
    strongest_hit = max(
        preferred_hits,
        key=lambda hit: min(
            abs(value) - threshold
            for value, threshold in zip(hit["values_mm"], hit["thresholds_mm"])
        ),
    )
    candidate_center = float(strongest_hit["center_m"])
    supported_widths_at_candidate = [
        width
        for width, hits in hits_by_width.items()
        if any(abs(hit["center_m"] - candidate_center) <= max(20.0, width / 4.0) for hit in hits)
    ]
    candidate_point = run.unit.line_utm.interpolate(candidate_center)
    to_wgs84 = Transformer.from_crs(OPERATIONAL_EPSG, 4326, always_xy=True).transform
    candidate_wgs84 = transform(to_wgs84, candidate_point)

    observations: list[dict[str, Any]] = []
    for index, (profile, h5_path) in enumerate(zip(run.target_profiles, h5_paths)):
        single = evaluate_center([profile], candidate_center, candidate_parameters)
        value = single["values_mm"][0]
        observations.append(
            {
                "pair": profile.label,
                "orbit": profile.orbit,
                "local_residual_mm": value if math.isfinite(value) else None,
                "coherent_pixels": single["counts"][0],
                "threshold_mm": single["thresholds_mm"][0],
                "passes_magnitude": single["passes"][0],
                "los_east_coefficient": los_east_at_point(h5_path, candidate_point),
                "weather_covariates": weather_by_pair.get(profile.label),
            }
        )
    ascending = [item for item in observations if item["orbit"] == "Ascending"]
    descending = [item for item in observations if item["orbit"] == "Descending"]
    cross_geometry_support = bool(ascending and all(item["passes_magnitude"] for item in ascending))
    desc_sign = int(np.sign(np.nanmedian([item["local_residual_mm"] for item in descending])))
    asc_sign = (
        int(np.sign(np.nanmedian([item["local_residual_mm"] for item in ascending])))
        if ascending and all(item["local_residual_mm"] is not None for item in ascending)
        else 0
    )
    east_reverses = bool(
        ascending
        and np.sign(np.nanmedian([item["los_east_coefficient"] for item in ascending]))
        != np.sign(np.nanmedian([item["los_east_coefficient"] for item in descending]))
    )
    if cross_geometry_support and asc_sign != 0 and asc_sign != desc_sign and east_reverses:
        geometry_interpretation = "east_west_or_thermal_compatible_sign_reversal"
    elif cross_geometry_support and asc_sign == desc_sign:
        geometry_interpretation = "vertical_compatible_but_not_identified"
    else:
        geometry_interpretation = "single_geometry_or_ambiguous"

    support_count = len(supported_widths_at_candidate)
    support_reaches_150m = any(width >= 150 for width in supported_widths_at_candidate)
    passing_counts = [item["coherent_pixels"] for item in observations if item["passes_magnitude"]]
    minimum_pixels = min(passing_counts) if passing_counts else 0
    if support_count >= 3 and support_reaches_150m and cross_geometry_support and minimum_pixels >= 6:
        status = "INSPECTION_REVIEW_PRIORITY"
    elif support_count >= 2 and cross_geometry_support:
        status = "CROSS_GEOMETRY_WATCHLIST"
    else:
        status = "WEAK_OR_SINGLE_GEOMETRY_WATCHLIST"

    control_alerts = 0
    for controls in run.negative_profiles:
        selected = [controls[index] for index in desc_indices[:2]]
        control_alerts += int(bool(scan_profile(selected, parameters)))
    return {
        **base,
        "status": status,
        "candidate": {
            "chainage_m": candidate_center,
            "longitude": candidate_wgs84.x,
            "latitude": candidate_wgs84.y,
            "observations": observations,
            "supported_window_widths_m": supported_widths_at_candidate,
            "primary_window_width_m": candidate_width,
            "cross_geometry_support": cross_geometry_support,
            "geometry_interpretation": geometry_interpretation,
        },
        "width_sensitivity": width_sensitivity,
        "negative_control_alerts": control_alerts,
        "interpretation": "A screening candidate controls inspection priority only; it is not a damage label or safety conclusion.",
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    fields: list[str] = []
    for row in rows:
        for key in row:
            if key not in fields:
                fields.append(key)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    key: json.dumps(value, default=serializable)
                    if isinstance(value, (dict, list, tuple))
                    else value
                    for key, value in row.items()
                }
            )


def create_figure(payload: dict[str, Any]) -> None:
    inventory = payload["inventory"]
    cases = payload["operational_validation"]["cases"]
    recovery = payload["detector_validation"]["held_out_recovery_curve"]
    colors = {
        "high": "#ef8a32",
        "medium": "#7367b8",
        "low": "#a7a7a7",
        "too_short_or_sparse": "#d9d4ca",
    }
    fig, axes = plt.subplots(2, 2, figsize=(15, 11), constrained_layout=True)
    ax = axes[0, 0]
    for classification in ("high", "medium", "low", "too_short_or_sparse"):
        lengths = [
            min(row["length_m"], 30_000.0)
            for row in inventory
            if row["observability_class"] == classification and row["length_m"] > 0
        ]
        if lengths:
            ax.hist(
                lengths,
                bins=np.logspace(0, math.log10(30_000), 35),
                alpha=0.62,
                label=f"{classification.replace('_', ' ')} (n={len(lengths)})",
                color=colors[classification],
            )
    ax.set_xscale("log")
    ax.set_xlabel("OSM bridge-way length (m; capped at 30 km)")
    ax.set_ylabel("Mapped ways")
    ax.set_title("2,988 real mapped bridge ways: observability is not universal")
    ax.legend(fontsize=8)

    ax = axes[0, 1]
    x, y, c = [], [], []
    for row in inventory:
        rho = [row.get(f"rho_{season}_median") for season in SEASONS]
        finite = [value for value in rho if value is not None]
        if not finite:
            continue
        x.append(float(np.mean(finite)))
        y.append(row["published_monitoring_score"])
        c.append(colors[row["observability_class"]])
    ax.scatter(x, y, c=c, s=10, alpha=0.55, edgecolors="none")
    ax.axvline(0.30, color="#333333", linestyle="--", linewidth=1)
    ax.axhline(0.60, color="#333333", linestyle="--", linewidth=1)
    ax.set_xlabel("Mean seasonal long-term coherence")
    ax.set_ylabel("Published PS monitoring score")
    ax.set_title("Independent observability datasets reveal agreement and discordance")

    ax = axes[1, 0]
    amps = [item["injection_amplitude_mm"] for item in recovery]
    recalls = [item["injection_recall"] if item["injection_recall"] is not None else np.nan for item in recovery]
    ax.plot(amps, recalls, marker="o", color="#cc3f6b", linewidth=2.5)
    for amp, recall in zip(amps, recalls):
        if np.isfinite(recall):
            ax.annotate(f"{recall:.0%}", (amp, recall), xytext=(0, 8), textcoords="offset points", ha="center")
    ax.set_ylim(-0.03, 1.05)
    ax.set_xlabel("Injected localized phase-equivalent signal (mm)")
    ax.set_ylabel("Held-out recovery")
    ax.set_title("Known signals injected into real radar noise")
    ax.grid(alpha=0.25)

    ax = axes[1, 1]
    status_counts = Counter(case["status"] for case in cases)
    labels = [label.replace("_", "\n") for label in status_counts]
    values = list(status_counts.values())
    ax.bar(labels, values, color=["#285c73", "#7367b8", "#ef8a32", "#b9b2a7"][: len(values)])
    ax.set_ylabel("Operational units")
    ax.set_title("Real NISAR screening states (never safety labels)")
    ax.tick_params(axis="x", labelsize=8)
    fig.suptitle(
        "SetuPulse validation benchmark — public data, real noise, explicit controls",
        fontsize=17,
        fontweight="bold",
    )
    fig.savefig(FIGURE_PNG, dpi=180, bbox_inches="tight")
    plt.close(fig)


def create_report(payload: dict[str, Any]) -> None:
    summary = payload["inventory_summary"]
    detector = payload["detector_validation"]
    cases = payload["operational_validation"]["cases"]
    status_counts = Counter(case["status"] for case in cases)
    recovery_rows = "".join(
        f"<tr><td>{row['injection_amplitude_mm']:.0f} mm</td><td>{row['injected_recovered']}/{row['injected_trials']}</td><td>{row['injection_recall']:.1%}</td><td>{row['negative_alerts']}/{row['negative_controls']}</td></tr>"
        for row in detector["held_out_recovery_curve"]
        if row["injection_recall"] is not None
    )
    case_rows = "".join(
        "<tr>"
        f"<td>{html.escape(case['name'])}</td>"
        f"<td>{case['tested_segment_length_m'] / 1000:.2f} km</td>"
        f"<td>{html.escape(case['inventory_observability'] or 'n/a')}</td>"
        f"<td><code>{html.escape(case['status'])}</code></td>"
        f"<td>{'—' if not case.get('candidate') else format(case['candidate']['chainage_m'], '.0f') + ' m'}</td>"
        "</tr>"
        for case in cases
    )
    params = detector["selected_parameters"]
    REPORT_HTML.write_text(
        f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>SetuPulse multi-asset validation</title>
<style>
:root{{--ink:#18212a;--paper:#f5f0e6;--amber:#ef8a32;--purple:#7367b8;--pink:#cc3f6b;--blue:#285c73;}}
*{{box-sizing:border-box}} body{{margin:0;background:var(--paper);color:var(--ink);font:16px/1.55 Arial,sans-serif}} main{{max-width:1180px;margin:auto;padding:40px 24px 80px}} h1{{font-size:clamp(2.4rem,7vw,5.8rem);line-height:.92;max-width:950px;margin:.2em 0}} h2{{margin-top:2.2em;border-top:2px solid var(--ink);padding-top:.6em}} .eyebrow{{text-transform:uppercase;letter-spacing:.12em;font-weight:bold;color:var(--pink)}} .lead{{font-size:1.25rem;max-width:850px}} .grid{{display:grid;grid-template-columns:repeat(4,1fr);gap:12px;margin:26px 0}} .card{{border:1px solid #777;padding:18px;background:#fffaf1}} .big{{font-size:2.3rem;font-weight:bold;color:var(--blue)}} .warning{{border:2px solid var(--pink);padding:18px;background:#fff7f7}} table{{width:100%;border-collapse:collapse;background:#fffaf1}} th,td{{text-align:left;border-bottom:1px solid #aaa;padding:10px;vertical-align:top}} img{{width:100%;border:1px solid #777;background:white}} code{{font-size:.82em}} a{{color:var(--blue)}} @media(max-width:800px){{.grid{{grid-template-columns:1fr 1fr}} table{{font-size:.8rem}}}} @media(max-width:520px){{.grid{{grid-template-columns:1fr}}}}
</style></head><body><main>
<div class="eyebrow">SetuPulse / validation build</div>
<h1>From one bridge to a falsifiable system.</h1>
<p class="lead">This run separates radar observability, real multi-date screening, negative controls, and injected-signal recovery. A watchlist candidate can prioritize human review; it cannot label a bridge damaged, safe, or unsafe.</p>
<div class="grid">
 <div class="card"><div>OSM bridge ways</div><div class="big">{summary['osm_bridge_ways']:,}</div></div>
 <div class="card"><div>Ways ≥100 m</div><div class="big">{summary['ways_ge_100m']:,}</div></div>
 <div class="card"><div>Real NISAR units</div><div class="big">{len(cases)}</div></div>
 <div class="card"><div>Parameter sets tested</div><div class="big">{detector['candidate_parameter_sets']}</div></div>
</div>
<div class="warning"><strong>Hard boundary:</strong> these results are phase-equivalent line-of-sight residuals and measurement-availability estimates. They are not structural condition labels and do not replace inspection.</div>
<h2>Validation evidence</h2><img src="SetuPulse_validation_benchmark.png" alt="SetuPulse observability population, cross-dataset comparison, injection recovery, and real operational states">
<p>The detector was calibrated only on the training units, using nearby parallel lines as negative controls and localized known signals injected into real radar noise as positives. The held-out bridge units were not used to select thresholds.</p>
<table><thead><tr><th>Injected signal</th><th>Recovered</th><th>Held-out recall</th><th>Negative-control alerts</th></tr></thead><tbody>{recovery_rows}</tbody></table>
<p>Selected operating point: coherence ≥ {params['coherence_min']:.2f}; threshold = max({params['floor_mm']:.0f} mm, {params['sigma_multiplier']:.1f}× local-control robust σ); at least {params['min_pixels']} coherent pixels in a {params['window_m']:.0f} m window. Training false-positive constraint met: <strong>{'yes' if detector['training_false_positive_constraint_met'] else 'no — reported as a limitation'}</strong>.</p>
<h2>Real operational examples</h2>
<table><thead><tr><th>Asset / representative segment</th><th>Length tested</th><th>Observability</th><th>System state</th><th>Candidate chainage</th></tr></thead><tbody>{case_rows}</tbody></table>
<p>Status counts: {html.escape(json.dumps(dict(status_counts)))}. “No candidate” is not evidence of safety; “insufficient data” is a first-class result.</p>
<h2>Every dataset has one job</h2>
<ul>
<li><strong>OpenStreetMap:</strong> 2,988 mapped bridge-tagged ways and lifecycle tags.</li>
<li><strong>13 Sentinel-1 seasonal layers:</strong> four long-term coherence, four 12-day coherence, four amplitude, and incidence angle layers.</li>
<li><strong>Published PS prediction:</strong> independent measurement-availability counts and the paper’s monitoring classes.</li>
<li><strong>Sentinel acquisition footprints:</strong> ascending/descending track and repeat-interval context.</li>
<li><strong>Global landslide and subsidence layers:</strong> hazard context only; never movement evidence.</li>
<li><strong>Three NISAR GUNWs:</strong> corrected real phase, coherence, connected components, orbit geometry, and repeatability.</li>
<li><strong>NASA POWER daily weather:</strong> temperature, humidity and precipitation covariates for each interferogram interval; contextual rather than bridge-deck measurements.</li>
</ul>
<h2>What the validation can and cannot establish</h2>
<p>It can estimate whether the current public products observe a bridge, measure false-alert behaviour on explicit controls, measure recovery of known signals in real noise, and retain only spatially and temporally repeated candidates. It cannot estimate clinical-style sensitivity to actual structural damage because no open Indian bridge dataset supplies synchronized engineering inspections and satellite-derived labels at this scale.</p>
<h2>Audit files</h2>
<ul><li><a href="SetuPulse_validation_results.json">Full machine-readable results</a></li><li><a href="SetuPulse_bridge_inventory.csv">2,988-way inventory</a></li><li><a href="SetuPulse_operational_cases.csv">Operational case table</a></li><li><a href="setu-pulse-engine/setupulse_engine.py">Executable engine</a></li></ul>
<h2>Primary sources</h2>
<ul><li><a href="https://doi.org/10.5281/zenodo.15797030">Published bridge-risk/PS/hazard benchmark data</a></li><li><a href="https://www.nature.com/articles/s41467-025-64260-x">Nature Communications validation context</a></li><li><a href="https://hyp3-docs.asf.alaska.edu/nisar-docs/gunw/">Official NISAR GUNW documentation</a></li><li><a href="https://registry.opendata.aws/ebd-sentinel-1-global-coherence-backscatter/">Sentinel-1 global coherence/backscatter</a></li><li><a href="https://www.openstreetmap.org/copyright">OpenStreetMap contributors</a></li></ul>
<p><small>Generated {html.escape(payload['generated_at_utc'])}. SetuPulse is an inspection-prioritization research prototype.</small></p>
</main></body></html>""",
        encoding="utf-8",
    )


def build_payload(maximum_operational: int) -> dict[str, Any]:
    required = [OSM_PATH, CROPPED / "source_manifest.json", SENTINEL_SHP.with_suffix(".shp")]
    missing = [str(path) for path in required if not path.exists()]
    if missing:
        raise FileNotFoundError(f"Run prepare_sources.py first. Missing: {missing}")
    assets = load_osm_assets()
    inventory, inventory_summary = analyze_inventory(assets)
    write_csv(INVENTORY_CSV, inventory)

    h5_paths = sorted(GUNW_DIR.glob("*.h5"))
    if len(h5_paths) < 3:
        raise RuntimeError(f"Expected three downloaded NISAR GUNWs, found {len(h5_paths)}")
    units = select_operational_units(assets, inventory, maximum_operational)
    runs, failures = run_operational_units(units, h5_paths)
    if len(runs) < 3:
        raise RuntimeError(f"Too few operational units succeeded for calibration: {len(runs)}")
    parameters, detector_validation = calibrate_detector(runs)
    weather_by_pair, weather_metadata = weather_for_pairs(runs[0].pairs)
    cases = [analyze_case(run, parameters, h5_paths, weather_by_pair) for run in runs]
    units_by_id = {unit.unit_id: unit for unit in units}
    for failure in failures:
        unit = units_by_id[failure["unit_id"]]
        cases.append(
            {
                "unit_id": unit.unit_id,
                "osm_id": unit.osm_id,
                "name": unit.name,
                "parent_length_m": unit.parent_length_m,
                "tested_segment_length_m": unit.segment_length_m,
                "inventory_observability": unit.inventory.get("observability_class"),
                "published_monitoring_score": unit.inventory.get("published_monitoring_score"),
                "landslide_hazard_maximum": unit.inventory.get("landslide_hazard_maximum"),
                "subsidence_hazard_maximum": unit.inventory.get("subsidence_hazard_maximum"),
                "pair_summaries": [],
                "negative_control_lines": 0,
                "status": "PROCESSING_NO_RESULT",
                "candidate": None,
                "error_type": failure["error_type"],
                "error": failure["error"],
                "interpretation": "The public product could not support a calibrated result for this unit.",
            }
        )
    write_csv(CASES_CSV, cases)

    catalog_path = OUTPUTS / "SetuPulse_all_available_results.json"
    catalog = json.loads(catalog_path.read_text(encoding="utf-8")) if catalog_path.exists() else {}
    payload = {
        "project": "SetuPulse",
        "generated_at_utc": utc_now(),
        "claim_boundary": "Inspection-priority and observability research; not a bridge safety assessment.",
        "validation_design": {
            "population": "Every OSM bridge-tagged way returned for 19-20N, 72-73E",
            "independent_observability": "Published PS-availability prediction compared with measured seasonal Sentinel-1 coherence",
            "negative_controls": "Four parallel offset lines per operational unit where coverage permits",
            "positive_controls": "Localized known phase-equivalent signals injected into real NISAR bridge-pixel noise",
            "holdout": "Threshold selection and evaluation split by asset identity",
            "real_screening": "Two consecutive descending NISAR observations plus one ascending geometry",
        },
        "source_manifest": json.loads((CROPPED / "source_manifest.json").read_text(encoding="utf-8")),
        "nisar_catalog_completeness": catalog.get("catalog_completeness"),
        "nisar_products": [path.name for path in h5_paths],
        "weather_context": weather_metadata,
        "inventory_summary": inventory_summary,
        "inventory": inventory,
        "detector_validation": detector_validation,
        "operational_validation": {
            "requested_units": len(units),
            "successful_units": len(runs),
            "failed_units": failures,
            "status_counts": dict(Counter(case["status"] for case in cases)),
            "cases": cases,
        },
        "limitations": [
            "OpenStreetMap ways are map features, not an authoritative unique national bridge register; parallel carriageways and long viaducts can be separate ways.",
            "Injected-signal recovery measures detector sensitivity in real noise, not sensitivity to real structural damage modes.",
            "Parallel offsets are proxy negative controls and may themselves cross moving ground or infrastructure.",
            "Three NISAR interferograms are enough to test repeatability logic but not to estimate seasonal baselines or long-term velocity.",
            "Wrapped 20 m phase is limited to approximately half a cycle; reported millimetres are phase-equivalent LOS residuals.",
            "Hazard rasters and PS predictions provide context and observability only; they never create a deformation alert.",
        ],
    }
    return payload


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-operational", type=int, default=12)
    args = parser.parse_args()
    payload = build_payload(maximum_operational=max(3, args.max_operational))
    RESULTS_JSON.write_text(
        json.dumps(payload, indent=2, default=serializable), encoding="utf-8"
    )
    create_figure(payload)
    create_report(payload)
    print(
        json.dumps(
            {
                "inventory": payload["inventory_summary"],
                "detector": payload["detector_validation"],
                "operational": payload["operational_validation"]["status_counts"],
                "outputs": [
                    str(RESULTS_JSON),
                    str(INVENTORY_CSV),
                    str(CASES_CSV),
                    str(FIGURE_PNG),
                    str(REPORT_HTML),
                ],
            },
            indent=2,
            default=serializable,
        ),
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
