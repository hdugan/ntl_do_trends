# ntl_do_trends

Figures, tables and statistics for a manuscript on seasonal asymmetry in temperature and
dissolved-oxygen (DO) trends in the North Temperate Lakes LTER (NTL-LTER) lakes. 

**Study design.** Nine lakes in two Wisconsin landscapes, in three groups (the same order is used in
every figure): northern lakes with stable clarity (Trout, Big Muskellunge, Sparkling, Allequash),
northern lakes with a browning trend (Crystal, Trout Bog, Crystal Bog), and southern lakes (Mendota,
Monona). Northern records run 1981-2025, southern records 1995-2025. 
Also used: a 1906 Lake Mendota comparison (digitized from Birge & Juday 1911), daily Lake Mendota buoy
data (2006-2026), and NTL-LTER ice phenology.

## Run order

1. `00_pull_data.R` pulls the newest revision of each EDI data package (via `EDIutils`) into `data/`
   (profiles, chemistry, Secchi, colour, chlorophyll, lake levels).
2. `01_plot_profiles.R` plots every individual profile so sensor glitches are visible.
3. `02_clean_profiles.R` removes physically implausible points and writes `data/profiles_clean.csv`
   (the raw `data/profiles.csv` is left untouched). All figure scripts read the cleaned file.
4. `01c_buoy_daily_2026.R` builds the 2026 buoy file used by Figure 5 and the turnover script.
5. `Figure1_map.R`
6. `FigureSX_clarity_trends.R` writes `figures/figSX_clarity_trends_table.csv`, needed by Figure 2.
7. `Figure2_rate_of_change.R` writes the trend tables in `figures/` that Figure 3 reads.
8. `Figure3_volatility.R`
9. `Figure4_Mendota_1906_comp.R`
10. `FigureSX_Mendota_turnover.R` writes the turnover dates needed by Figure 5.
11. `Figure5_Mendota_fall_daily.R`
12. `Statistics_Ice.R` (ice-off statistics for the text and the ice figure; independent of the other steps)

Run scripts from the project root (paths are relative, `data/...`, `figures/...`).

## Data not pulled by `00_pull_data.R`

These were added by hand and are tracked in `data/`:

| File | What it is |
|---|---|
| `data/ntl32_v10.csv` | NTL-LTER ice phenology, northern lakes (ice-off per lake x year, 1982-2025) |
| `data/ntl33_v14.csv` | Madison-lakes ice phenology (from the 1850s; to 2026) |
| `data/lakehypsometry.csv` | Fraction of lake volume per depth layer (`hp_factor`); weights depth bins by volume in Figure 3 |
| `data/Buoy/ntl130_1_v14.csv`, `ntl130_daily_2026.csv` | Lake Mendota buoy (EDI knb-lter-ntl.130), daily means, 2006-2025 plus 2026 |
| `data/Juday/` | 1906 Lake Mendota temperature and DO digitized from Birge & Juday (1911) Plates I and II, plus the plate images and a redrawn check |
| `data/MEMO/` | Extra Mendota casts (MEMO, EDI knb-lter-ntl.415) merged into the Mendota profile record |
| `data/GIS/NHLDshp/` | NHD lake polygons for the map |

`01c_buoy_daily_2026.R` reads the 1-minute 2026 buoy file `data/Buoy/Lake_Mendota_2026-04-01_to_2026-11-25.csv`,
which is not yet included in the repository. 

## Paper figures

| Script | Output | Notes |
|---|---|---|
| `Figure1_map.R` | `fig01_map.png` | Site map, two regional panels (Vilas County northern lakes, Dane County southern lakes) on real basemap tiles (`maptiles`, Esri World Light Gray Canvas); lake outlines from the NHD polygons. Southern panel has an orthographic globe inset. Needs an internet connection and installs missing packages when run. Fish Lake and Lake Wingra are not shown |
| `Figure2_rate_of_change.R` | `fig02_rate_mgL.png`, `fig02_rate_sat.png`, `fig02_rate_block_mgL.png`, `fig02_rate_block_sat.png`, `fig02_cell_trends.csv`, `fig02_block_trends.csv` | Theil-Sen trend (per decade) in temperature and DO by depth x half-month, 9 lakes in three groups. Each cast interpolated to depth bins (1 m; 0.5 m in lakes < 10 m deep); half-month bins from 1 April to 15 November; DO < 0.5 mg/L floored to 0 (anoxic floor); trends are fitted to annual medians of residuals from a median seasonal curve (quantile regression, natural spline), so shifts in sampling date within a period do not register. **Northern lakes start on 16 April** (1-15 April casts are excluded: they come mostly from early-ice-off years). Crystal Lake 2012-2013 is excluded (whole-lake mixing experiment). The `block` versions outline depth blocks (5 m, 2 m, 1 m by lake depth) with a significant trend (Mann-Kendall on block-mean residuals, Benjamini-Hochberg q < 0.05 within each lake). DOC and Secchi arrows are read from the clarity table (June-September trend) |
| `Figure3_volatility.R` | `fig03_volatility.png`, `fig03_volatility_volume.png` | Seasonal summary of Figure 2 by lake x half-month. Tiles: mean trend over depth; dots: percentage of the lake in significant depth blocks; top bars: that percentage split into increases and decreases, averaged across lakes. `fig03_volatility.png` weights each depth bin equally; `fig03_volatility_volume.png` weights by lake volume from `data/lakehypsometry.csv`. The paper uses the volume-weighted version |
| `Figure4_Mendota_1906_comp.R` | `fig04_mendota_1906_comp.png` (DO in mg/L), `fig04_mendota_1906_comp_sat.png` (DO in % saturation) | Lake Mendota depth x half-month heatmaps, temperature (top) and DO (bottom): 1906 / 2016-2025 mean / difference. Each modern panel is built at the 1906 fixed depths. Difference panels use thresholds of 1 degC, 1.5 mg/L or 15 % saturation. Temperature stops on 31 October (the 1906 record has a single temperature cast in 1-15 November); the mg/L panel keeps 1-15 November, the % saturation panel stops on 31 October because % saturation needs the temperature. % saturation is computed the same way for both eras (Benson-Krause at Mendota's elevation), not from the NTL-LTER `o2sat` column |
| `Figure5_Mendota_fall_daily.R` | `fig05_Mendota_fall_daily.png`, `fig05_Mendota_fall_daily_trends.csv`, `fig05_Mendota_fall_daily_blocks.csv` | (A) Theil-Sen temperature trend by day x 1-m depth, 4 September-6 November, from daily buoy means (7-day centred running mean; only autumns with data on >= 75 % of days, 15 autumns 2008-2026). (B) Fall turnover date per buoy year (17 years, 2008-2026) with a Theil-Sen trend. Reads `figures/figSX_Mendota_turnover.csv` |

## Supplementary figures, tables and statistics

| Script | Output | Notes |
|---|---|---|
| `Statistics_Ice.R` | `figSX_ice_april_temp.png` (+ console statistics) | Ice-off statistics: (1) median and trend per northern lake; (2) early (1982-1999) vs late (2015-2025) distribution; (3) share of 1-15 April lake-days ice-free; (4) sampling vs ice, including how close casts are to ice-off; (5) the figure of ice-off timing and 1-15 April temperature and O2 saturation vs ice state; (6) Mendota and Monona ice-off trends (1995-2025 and 1995-2005 vs 2015-2025, plus the full record); (7) Trout Lake. Statistics for the text are printed to the console, not saved |
| `FigureSX_clarity_trends.R` | `figSX_clarity_trends.png`, `figSX_clarity_trends_table.csv` | Standardized (robust z-score, median/MAD) trends in Kd (northern lakes only), DOC and Secchi depth. CDOM colour is not used. The table holds lake x metric slopes and p-values and feeds Figure 2 |
| `FigureSX_regressiondemo.R` | `figSX_regressiondemo.png` | Simulated example (not lake data) of why the seasonal curve is removed before testing for trends: sampling date drifts across a steep seasonal curve and produces a false trend |
| `FigureSX_Mendota_turnover.R` | `figSX_Mendota_turnover.png`, `figSX_Mendota_turnover.csv` | Mendota fall turnover dated each year (bottom 18-20 m minus surface 0-2 m density difference < 0.3 kg/m3 and staying below for 30 days), from the buoy and from profiles |
| `FigureSX_do_heatmaps.R` | `figSX_northern_do/sat.png`, `figSX_southern_do/sat.png` | DO depth x time heatmaps, northern vs southern lakes |
| `FigureSX_o2_profiles.R` | `figSX_o2_profiles.png`, `figSX_o2_profiles_leveladjusted.png` | August DO (% saturation) profiles, four decade medians. The level-adjusted version (Crystal, Sparkling, Big Muskellunge) uses interpolated daily lake level (`data/lake_levels.csv`) |
| `FigureSX_chl_profiles.R` | `figSX_chl_profiles.png` | August chlorophyll profile, 1995-2005 vs 2016-2025, four northern lakes |
| `FigureSX_habitability.R` | `figSX_habitability.png` | Median DO vs a 3 mg/L habitat threshold, baseline (pre-2016) vs recent (2016-2025), by depth x half-month |
| `FigureSX_thermocline.R` | `figSX_thermocline.png`, `figSX_centerbuoyancy.png` | Thermocline depth and center of buoyancy through the season, one line per year coloured by decade |
| `FigureSX_thermocline_trends.R` | `figSX_thermocline_trends.png` (+ `.csv`) | Trends in thermocline depth and center of buoyancy by half-month and June-August (Theil-Sen, Mann-Kendall, Benjamini-Hochberg per lake) |
| `FigureSX_southern_strat_onset.R` | `figSX_southern_strat_onset.png` (+ `.csv`), `figSX_southern_strat_thresholds.png` | Onset of stratification in Mendota and Monona with Monte Carlo uncertainty; spring density-gradient curves, 1995-2009 vs 2010-2025. Reads ice-off dates and Mendota buoy data |
| `FigureSX_surface_temp.R` | `figSX_surface_temp.png` | Surface temperature by month, boxplots by lake |
| `FigureSX_temp_spread.R` | `figSX_temp_spread.png` | 5th-95th percentile range of surface and bottom temperature by month and lake |
| `FigureSX_BM_o2sat.R` | `figSX_BM_o2sat_1996-05.png` (+ legend) | Big Muskellunge DO % saturation panel |
| `TableS1_Characteristics.R` | `tables/TableS1_Characteristics.tex` | Static lake characteristics from EDI 434 (`data/lake_characteristics.csv`) as a LaTeX table |
| `diagnostic_metadepths.R` | `figures/diagnostics/diag_<lake>_<year>_metadepths.png` | Checks the per-cast thermocline detection used by the thermocline figures (edit `LAKE` / `YEAR` at the top) |

`00_pull_data.R` and `02_clean_profiles.R` write no figures. `01_plot_profiles.R` writes
`figures/diagnostics/diag_<lake>_<bin>_profiles.png`.

## Data cleaning (`02_clean_profiles.R`)

- Lakes deeper than 10 m: the single deepest reading is set to missing when temperature jumps up by more than 5 degC or DO by more than 20 % saturation against the next-shallowest reading. Removed points are logged to `data/profiles_removed_points.csv`.
- Manual removals: one bad-sensor DO profile (Sparkling, 2004-08-16) and all temperature and DO for Crystal Lake in 2012-2013.
- Depth binning is done inside the Figure 2 and Figure 4 scripts, not in `profiles_clean.csv`, which holds the raw measured depths.

## Packages

`data.table`, `ggplot2`, `patchwork`, `quantreg`, `rLakeAnalyzer`, `scales`, `readr`, `sf`, `ggtext`, `ggh4x`,
`ggrepel`, `ggridges`, `ggspatial`, `maptiles`, `tidyterra`, `splines`, and `EDIutils` (data pull only).
Requires ggplot2 >= 4.0 (the figure scripts use `legend.title.position` and `axis.minor.ticks.*`).
