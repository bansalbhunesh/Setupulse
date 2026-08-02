# SetuPulse validation engine

SetuPulse is a reproducible bridge-observability and inspection-priority research system. It does **not** label a bridge safe, unsafe, or damaged.

## What this build actually validates

- Population: every OpenStreetMap bridge-tagged way returned for 19–20° N, 72–73° E (2,988 ways).
- Independent observability: 13 seasonal Sentinel-1 layers are compared with the published Asia persistent-scatterer prediction and its monitoring classes.
- Hazard context: published global landslide and subsidence rasters remain separate from movement evidence.
- Acquisition context: published Sentinel-1 footprints plus three complete NISAR GUNWs (one ascending, two consecutive descending).
- Weather context: NASA POWER daily temperature, humidity, and precipitation for each interferogram interval.
- Negative controls: nearby parallel lines evaluated in the same real NISAR noise field.
- Positive controls: known localized signals injected into real bridge-pixel noise.
- Calibration: 108 rule sets evaluated on a deterministic asset-level training split, followed by held-out evaluation.

The injection experiment tests the detector. It is not a substitute for synchronized engineering ground truth.

## Reproduce

The large public archives are stored under `work/data`; cropped public inputs are prepared with:

```powershell
& work\.venv\Scripts\python.exe outputs\setu-pulse-engine\prepare_sources.py --cleanup-large
```

Run the 24-unit operational benchmark:

```powershell
& work\.venv\Scripts\python.exe outputs\setu-pulse-engine\setupulse_engine.py --max-operational 24
```

Run the verification tests:

```powershell
& work\.venv\Scripts\python.exe -m unittest discover outputs\setu-pulse-engine\tests -v
```

## Outputs

- `SetuPulse_validation_results.json`: complete machine-readable evidence.
- `SetuPulse_bridge_inventory.csv`: all 2,988 OSM ways and cross-dataset observability fields.
- `SetuPulse_operational_cases.csv`: real NISAR unit outcomes.
- `SetuPulse_validation_benchmark.png`: validation summary graphic.
- `SetuPulse_validation_report.html`: judge-readable technical report.

## Current calibrated result

The 24-unit run selected coherence ≥0.35, at least six coherent pixels, and a threshold of `max(12 mm, 2.5 × local-control robust sigma)` in a 100 m window. On the held-out set, one of 33 negative controls alerted (3.0%). It recovered 20/30 injected 20 mm signals (66.7%), 26/30 at 30 mm (86.7%), and 28/30 at 40 mm (93.3%).

Twenty-three real operational units produced no repeatable localized candidate. Atal Setu produced an explicit no-result because the tested sea segment lacked a connected coherent reference component in the ascending product. Neither outcome establishes safety.
