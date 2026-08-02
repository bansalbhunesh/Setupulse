# Data sources and provenance

The benchmark tile is `19-20 N, 72-73 E`; the focused NISAR catalogue query is `72.75-72.95 E, 18.95-19.15 N`. Raw products are downloaded to `work/data/` and are ignored by Git.

| Input | Role in SetuPulse | Access | Interpretation boundary |
| --- | --- | --- | --- |
| OpenStreetMap bridge-tagged ways | Candidate asset population and mapped geometry | Public Overpass API; ODbL attribution applies | Map features are not an authoritative bridge register; divided carriageways and viaduct sections may be separate ways |
| Global Seasonal Sentinel-1 Coherence and Backscatter | Four seasonal VV amplitude, 12-day coherence, coherence-decay rho layers, plus local incidence angle | Public AWS Open Data bucket, CC BY 4.0; contains modified Copernicus Sentinel data | Observability and context, not displacement or condition labels |
| Zenodo record 15797030 | Published Asia persistent-scatterer prediction, landslide/subsidence context, Sentinel acquisition footprints | `https://doi.org/10.5281/zenodo.15797030`, CC BY 4.0 | Predictions and hazards never create a deformation alert |
| NASA/ISRO NISAR L2 GUNW provisional V1 | Real phase, coherence, connected components, correction layers, orbit geometry, and repeatability | NASA CMR/Earthdata Login; short name `NISAR_L2_GUNW_PROVISIONAL_V1` | Provisional interferometric observations, not structural measurements |
| NASA POWER Daily API | Temperature, humidity, and precipitation over the pair intervals | Public NASA POWER API | Regional weather covariates, not bridge-deck sensor readings |

## Exact unauthenticated inputs

`scripts/fetch_public_inputs.py` downloads and verifies the following:

- `predicted_PS.zip`, MD5 `a078e411963db8707390792540a0765e`
- `hazard.zip`, MD5 `b080c0a6b37fc2c0268be0d705abd8f4`
- `snt_availability.zip`, MD5 `0c4e26627ae2611e0a5dda0e1d6e65dc`
- `N20E072_{winter,spring,summer,fall}_vv_{AMP,COH12,rho}.tif`
- `N20E072_034D_inc.tif`
- every OSM way tagged `bridge=*` returned for the one-degree benchmark tile

The Sentinel-1 tile prefix is:

```text
https://sentinel-1-global-coherence-earthbigdata.s3.us-west-2.amazonaws.com/data/tiles/N20E072/
```

The engine fetches NASA POWER daily values itself and caches them at `work/data/nasa_power_mumbai_20260620_20260725.json`.

## NISAR catalogue and benchmark snapshot

The committed August 2026 run queried NASA CMR and used all three GUNWs then catalogued over the focused Mumbai box:

1. `NISAR_L2_PR_GUNW_023_113_A_011_024_4000_SH_20260622T003449_20260622T003524_20260704T003449_20260704T003523_P05023_N_F_J_001.h5`
2. `NISAR_L2_PR_GUNW_024_034_D_079_025_4000_SH_20260628T134239_20260628T134314_20260710T134239_20260710T134313_P05023_N_F_J_001.h5`
3. `NISAR_L2_PR_GUNW_025_034_D_079_026_4000_SH_20260710T134239_20260710T134313_20260722T134238_20260722T134313_P05023_N_F_J_001.h5`

The files belong in `work/data/operational_gunw/`. Running the opt-in downloader later may return more products as the public catalogue grows; that is a new temporal experiment, not a bit-for-bit reproduction of this snapshot. The committed `outputs/SetuPulse_all_available_results.json` records the original completeness assertion.

## Evidence integrity

The exact archive MD5s, cropped-raster SHA-256 hashes, bounds, shape, resolution, product filenames, calibration split, parameter grid, held-out controls, and limitations are embedded in `outputs/SetuPulse_validation_results.json`.

Do not treat any of the following as ground truth: OSM lifecycle status, hazard susceptibility, persistent-scatterer availability, an injected signal, or a no-candidate/no-result screen. A future field trial should preregister assets and thresholds, then compare blinded SetuPulse outputs against synchronized survey and engineering observations.

