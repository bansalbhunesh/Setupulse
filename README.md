# SetuPulse

SetuPulse is a reproducible bridge-observability and inspection-priority research system for India. It combines public NISAR interferograms, seasonal Sentinel-1 coherence/backscatter, OpenStreetMap bridge geometry, published persistent-scatterer predictions, hazard context, acquisition footprints, and NASA POWER weather.

It is **not a bridge safety certificate, structural diagnosis, or replacement for an engineering inspection**. Its defensible use is to identify where satellite evidence is observable, where a localized signal repeats, and which assets merit human review.

**Live evidence dashboard:** [setu-pulse-india.looper2003.chatgpt.site](https://setu-pulse-india.looper2003.chatgpt.site/)

![SetuPulse validation benchmark](outputs/SetuPulse_validation_benchmark.png)

## What was actually validated

The committed result is a real 24-unit Mumbai-Konkan benchmark, not a mock-up:

| Test | Result |
| --- | ---: |
| OSM bridge-tagged ways evaluated | 2,988 |
| Ways at least 100 m long | 854 |
| Real NISAR operational units requested | 24 |
| Detector parameter sets calibrated on asset-level training split | 108 |
| Held-out negative-control false alerts | 1 / 33 (3.03%) |
| Recovery of injected 20 mm signals in real bridge-pixel noise | 20 / 30 (66.7%) |
| Recovery of injected 30 mm signals | 26 / 30 (86.7%) |
| Recovery of injected 40 mm signals | 28 / 30 (93.3%) |

The selected rule requires coherence of at least 0.35, at least six coherent pixels, and a localized residual above `max(12 mm, 2.5 x local-control robust sigma)` within a 100 m window. Twenty-three real units produced no repeatable localized candidate. Atal Setu produced an explicit no-result because the tested sea segment lacked a connected coherent ascending reference. Neither outcome establishes safety.

The positive-control experiment measures detector recovery in real noise. It does not estimate sensitivity to real structural damage because no open Indian dataset currently supplies synchronized engineering inspections and satellite-derived damage labels at this scale.

## Repository map

- `outputs/setu-pulse-engine/` - population analysis, calibration, held-out evaluation, and report generation.
- `outputs/setu_pulse_operational_test.py` - conservative two-pair NISAR processing core used by the main engine.
- `outputs/setu_pulse_all_available_test.py` - live NASA CMR completeness check and all-catalogued-product experiment.
- `outputs/SetuPulse_validation_results.json` - complete machine-readable evidence and limitations.
- `outputs/SetuPulse_bridge_inventory.csv` - all 2,988 mapped ways and cross-dataset fields.
- `dashboard/` - the tested web evidence dashboard.
- `scripts/fetch_public_inputs.py` - repeatable public-input acquisition; NISAR download is opt-in because it is about 7 GB and requires Earthdata Login.
- `DATA_SOURCES.md` - provenance, expected paths, licences, and claim boundaries.

## Reproduce the experiment

Python 3.11+ and Node.js 22.13+ are recommended.

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r outputs\setu-pulse-engine\requirements.txt

# Downloads the unauthenticated public inputs used by the engine.
python scripts\fetch_public_inputs.py

# Optional: downloads every NISAR GUNW currently returned by NASA CMR for
# the benchmark box. This prompts for Earthdata Login and is about 7 GB.
python scripts\fetch_public_inputs.py --include-nisar

# Verify/crop the large published source rasters.
python outputs\setu-pulse-engine\prepare_sources.py --cleanup-large

# Rebuild the 24-unit validation evidence.
python outputs\setu-pulse-engine\setupulse_engine.py --max-operational 24

# Run detector and artifact tests.
python -m unittest discover outputs\setu-pulse-engine\tests -v
```

Build and test the dashboard separately:

```powershell
cd dashboard
npm ci
npm test
```

The raw NISAR products and global/continental archives are intentionally excluded from Git. The downloader places them under `work/data/`; checksums and exact product filenames are preserved in the committed JSON evidence. See [DATA_SOURCES.md](DATA_SOURCES.md) before interpreting or extending the results.

## Scientific boundary

SetuPulse separates four questions:

1. Is a mapped bridge large and coherent enough to be observed?
2. Do independent observability datasets agree?
3. Does a localized phase residual repeat in real NISAR observations?
4. Can the detector recover known signals in real noise without alerting excessively on nearby controls?

Only a qualified authority with engineering evidence can answer whether a bridge is safe. This repository is research software and has no open-source licence grant yet; contact the repository owner before reuse beyond evaluation.

