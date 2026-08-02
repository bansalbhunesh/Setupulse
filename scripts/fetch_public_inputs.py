"""Download the public inputs required by the SetuPulse benchmark.

The default path needs no account and downloads only the exact OSM, Sentinel-1,
and Zenodo inputs consumed by the engine. NISAR is opt-in because the current
benchmark products total roughly 7 GB and NASA Earthdata Login is required.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path
from typing import Any

import requests


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "work" / "data"
TILE = "N20E072"
SEASONS = ("winter", "spring", "summer", "fall")
SENTINEL_BASE = (
    "https://sentinel-1-global-coherence-earthbigdata.s3.us-west-2.amazonaws.com/"
    f"data/tiles/{TILE}"
)
OVERPASS_ENDPOINTS = (
    "https://overpass.kumi.systems/api/interpreter",
    "https://overpass-api.de/api/interpreter",
)
USER_AGENT = "SetuPulse-reproducibility/1.0 (public research prototype)"

ZENODO_ARCHIVES = {
    "predicted_PS.zip": (
        "https://zenodo.org/api/records/15797030/files/predicted_PS.zip/content",
        "a078e411963db8707390792540a0765e",
    ),
    "hazard.zip": (
        "https://zenodo.org/api/records/15797030/files/hazard.zip/content",
        "b080c0a6b37fc2c0268be0d705abd8f4",
    ),
    "snt_availability.zip": (
        "https://zenodo.org/api/records/15797030/files/snt_availability.zip/content",
        "0c4e26627ae2611e0a5dda0e1d6e65dc",
    ),
}


def digest(path: Path, algorithm: str) -> str:
    hasher = hashlib.new(algorithm)
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


def download(url: str, destination: Path, expected_md5: str | None = None) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() and destination.stat().st_size:
        if expected_md5 and digest(destination, "md5") != expected_md5:
            raise RuntimeError(f"Existing file has the wrong MD5: {destination}")
        print(f"reuse {destination.relative_to(ROOT)}")
        return

    partial = destination.with_suffix(destination.suffix + ".part")
    with requests.get(
        url,
        stream=True,
        timeout=(30, 180),
        headers={"User-Agent": USER_AGENT},
    ) as response:
        response.raise_for_status()
        with partial.open("wb") as handle:
            for chunk in response.iter_content(1024 * 1024):
                if chunk:
                    handle.write(chunk)
    partial.replace(destination)
    if expected_md5 and digest(destination, "md5") != expected_md5:
        raise RuntimeError(f"Downloaded file has the wrong MD5: {destination}")
    print(f"downloaded {destination.relative_to(ROOT)}")


def fetch_osm() -> None:
    destination = DATA / "osm_bridges_n20e072.json"
    query = '[out:json][timeout:180];way["bridge"](19,72,20,73);out geom;'
    last_error: Exception | None = None
    for endpoint in OVERPASS_ENDPOINTS:
        try:
            response = requests.post(
                endpoint,
                data={"data": query},
                timeout=(30, 240),
                headers={"User-Agent": USER_AGENT},
            )
            response.raise_for_status()
            payload = response.json()
            if not payload.get("elements"):
                raise RuntimeError("Overpass returned no bridge ways")
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_text(json.dumps(payload), encoding="utf-8")
            print(
                f"downloaded {destination.relative_to(ROOT)} "
                f"({len(payload['elements'])} bridge ways)"
            )
            return
        except Exception as error:  # try the second public mirror
            last_error = error
    raise RuntimeError(f"Could not retrieve the OSM bridge population: {last_error}")


def fetch_static_inputs() -> None:
    DATA.mkdir(parents=True, exist_ok=True)
    for name, (url, md5) in ZENODO_ARCHIVES.items():
        download(url, DATA / name, md5)

    filenames = [
        f"{TILE}_{season}_vv_{metric}.tif"
        for season in SEASONS
        for metric in ("rho", "COH12", "AMP")
    ]
    filenames.append(f"{TILE}_034D_inc.tif")
    for filename in filenames:
        download(f"{SENTINEL_BASE}/{filename}", DATA / filename)
    fetch_osm()


def fetch_nisar() -> None:
    try:
        import earthaccess
    except ImportError as error:
        raise RuntimeError(
            "Install the engine requirements before using --include-nisar"
        ) from error

    print("Authenticating with NASA Earthdata Login...")
    earthaccess.login()
    results: list[Any] = earthaccess.search_data(
        short_name="NISAR_L2_GUNW_PROVISIONAL_V1",
        bounding_box=(72.75, 18.95, 72.95, 19.15),
        count=-1,
    )
    if not results:
        raise RuntimeError("NASA CMR returned no NISAR GUNW products")
    destination = DATA / "operational_gunw"
    destination.mkdir(parents=True, exist_ok=True)
    print(f"NASA CMR returned {len(results)} product(s); downloading all of them...")
    earthaccess.download(results, local_path=str(destination))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--include-nisar",
        action="store_true",
        help="Authenticate with Earthdata and download every currently catalogued GUNW.",
    )
    args = parser.parse_args()
    fetch_static_inputs()
    if args.include_nisar:
        fetch_nisar()
    else:
        print("NISAR skipped; rerun with --include-nisar for the full experiment.")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (requests.RequestException, RuntimeError) as error:
        print(f"error: {error}", file=sys.stderr)
        raise SystemExit(1)

