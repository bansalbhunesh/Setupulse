"""Prepare the public SetuPulse validation sources.

The upstream rasters are continent/global scale.  This script extracts only the
published source members that are needed, crops them to the Mumbai-Konkan
benchmark tile, verifies archive checksums, and writes a machine-readable
provenance manifest.  It deliberately does not download or manufacture labels.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import rasterio
from rasterio.windows import from_bounds


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "work" / "data"
SOURCE_ROOT = DATA / "validation_sources"
CROPPED = SOURCE_ROOT / "cropped_n20e072"
BOUNDS = (72.0, 19.0, 73.0, 20.0)

ARCHIVES = {
    "predicted_PS.zip": {
        "md5": "a078e411963db8707390792540a0765e",
        "url": "https://zenodo.org/api/records/15797030/files/predicted_PS.zip/content",
    },
    "hazard.zip": {
        "md5": "b080c0a6b37fc2c0268be0d705abd8f4",
        "url": "https://zenodo.org/api/records/15797030/files/hazard.zip/content",
    },
    "snt_availability.zip": {
        "md5": "0c4e26627ae2611e0a5dda0e1d6e65dc",
        "url": "https://zenodo.org/api/records/15797030/files/snt_availability.zip/content",
    },
}

RASTERS = {
    "predicted_ps": (
        "predicted_PS.zip",
        "predicted_PS/ml_model_data_asia/merged_asia.tif",
        "predicted_ps_asia_n20e072.tif",
    ),
    "landslide_hazard": (
        "hazard.zip",
        "hazard/landslides/LS_TH_normalised.tif",
        "landslide_hazard_n20e072.tif",
    ),
    "subsidence_hazard": (
        "hazard.zip",
        "hazard/subsidence/GSH_2040_normalised.tif",
        "subsidence_hazard_n20e072.tif",
    ),
}

SENTINEL_MEMBERS = [
    "snt_availability/asc_dsc_sent.cpg",
    "snt_availability/asc_dsc_sent.dbf",
    "snt_availability/asc_dsc_sent.prj",
    "snt_availability/asc_dsc_sent.shp",
    "snt_availability/asc_dsc_sent.shx",
    "snt_availability/data_sources.txt",
]


def digest(path: Path, algorithm: str = "sha256") -> str:
    hasher = hashlib.new(algorithm)
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


def verify_archives() -> dict[str, Any]:
    results: dict[str, Any] = {}
    for name, metadata in ARCHIVES.items():
        path = DATA / name
        if not path.exists():
            raise FileNotFoundError(f"Missing public source archive: {path}")
        actual = digest(path, "md5")
        if actual.lower() != metadata["md5"]:
            raise RuntimeError(f"Checksum mismatch for {name}: {actual}")
        results[name] = {
            "bytes": path.stat().st_size,
            "md5": actual,
            "verified": True,
            "download_url": metadata["url"],
        }
    return results


def extract_member(archive: Path, member: str, destination_root: Path) -> Path:
    target = destination_root / Path(member)
    if target.exists() and target.stat().st_size:
        return target
    target.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(archive) as zipped:
        info = zipped.getinfo(member)
        with zipped.open(info) as source, target.open("wb") as destination:
            shutil.copyfileobj(source, destination, length=8 * 1024 * 1024)
    return target


def crop_raster(source: Path, target: Path) -> dict[str, Any]:
    target.parent.mkdir(parents=True, exist_ok=True)
    if not target.exists():
        with rasterio.open(source) as dataset:
            if str(dataset.crs) != "EPSG:4326":
                raise RuntimeError(f"Expected EPSG:4326 source, found {dataset.crs}: {source}")
            window = from_bounds(*BOUNDS, transform=dataset.transform)
            window = window.round_offsets().round_lengths()
            array = dataset.read(1, window=window)
            profile = dataset.profile.copy()
            profile.update(
                driver="GTiff",
                width=array.shape[1],
                height=array.shape[0],
                transform=dataset.window_transform(window),
                compress="deflate",
                predictor=2,
                tiled=True,
                blockxsize=256,
                blockysize=256,
            )
            with rasterio.open(target, "w", **profile) as output:
                output.write(array, 1)
    with rasterio.open(target) as dataset:
        sample = dataset.read(1, masked=True)
        finite = np.asarray(sample.compressed(), dtype=float)
        return {
            "file": target.name,
            "bytes": target.stat().st_size,
            "sha256": digest(target),
            "crs": str(dataset.crs),
            "bounds": list(dataset.bounds),
            "shape": list(dataset.shape),
            "resolution": list(dataset.res),
            "dtype": dataset.dtypes[0],
            "nodata": dataset.nodata,
            "valid_pixels": int(finite.size),
            "minimum": float(np.nanmin(finite)) if finite.size else None,
            "maximum": float(np.nanmax(finite)) if finite.size else None,
        }


def prepare() -> dict[str, Any]:
    archives = verify_archives()
    cropped: dict[str, Any] = {}
    for key, (archive_name, member, output_name) in RASTERS.items():
        source = extract_member(DATA / archive_name, member, SOURCE_ROOT)
        cropped[key] = crop_raster(source, CROPPED / output_name)

    sentinel_root = SOURCE_ROOT / "snt_availability"
    for member in SENTINEL_MEMBERS:
        extract_member(DATA / "snt_availability.zip", member, SOURCE_ROOT)

    manifest = {
        "project": "SetuPulse",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "crop_bounds_wgs84": list(BOUNDS),
        "publication": {
            "title": "Global Geo-hazard Risk Assessment of Long-Span Bridges Enhanced with InSAR Availability - research data",
            "doi": "10.5281/zenodo.15797030",
            "license": "CC-BY-4.0",
        },
        "archives": archives,
        "cropped_rasters": cropped,
        "sentinel_availability": {
            "directory": str(sentinel_root.relative_to(ROOT)),
            "members": [Path(item).name for item in SENTINEL_MEMBERS],
        },
        "interpretation_limits": {
            "predicted_ps": "A published estimate of likely MT-InSAR measurement availability, not measured displacement.",
            "hazards": "Contextual susceptibility layers, not a bridge condition label.",
            "sentinel_availability": "Acquisition-footprint history, not proof that a bridge is coherent.",
        },
    }
    manifest_path = CROPPED / "source_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return manifest


def cleanup_large_sources() -> list[str]:
    """Remove only full-size extracted rasters after verified crops exist."""
    removed: list[str] = []
    base = SOURCE_ROOT.resolve()
    for _, (_, member, output_name) in RASTERS.items():
        source = (SOURCE_ROOT / member).resolve()
        crop = CROPPED / output_name
        if not crop.exists() or crop.stat().st_size == 0:
            raise RuntimeError(f"Refusing cleanup without verified crop: {crop}")
        if base not in source.parents:
            raise RuntimeError(f"Refusing cleanup outside source root: {source}")
        if source.exists():
            source.unlink()
            removed.append(str(source.relative_to(ROOT)))
    return removed


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--cleanup-large",
        action="store_true",
        help="Delete extracted continent/global rasters after verified regional crops are written.",
    )
    args = parser.parse_args()
    manifest = prepare()
    print(json.dumps({"prepared": manifest["cropped_rasters"]}, indent=2))
    if args.cleanup_large:
        print(json.dumps({"removed_large_sources": cleanup_large_sources()}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
