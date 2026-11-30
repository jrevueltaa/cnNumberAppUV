# CN Method – Watershed Hydrology

**An interactive R/Shiny app for rainfall–runoff simulation with the SCS Curve Number (SCS-CN) method**

![R](https://img.shields.io/badge/R-%E2%89%A5%204.1-276DC3?logo=r&logoColor=white)
![Shiny](https://img.shields.io/badge/built%20with-Shiny-blue)
![Version](https://img.shields.io/badge/version-1.0.1-green)

*CN Method – Watershed Hydrology* takes a **Curve Number (CN) raster** of a delineated watershed and a **rainfall record** (a storm at any time step, or a multi-year daily series). It then computes, step by step, cumulative rainfall, the hyetograph, initial abstraction (*Ia*), continuing abstraction or infiltration (*Fa*), and direct runoff (*Q*).

It was written as a teaching tool for the course **Hidrología** (Civil Engineering, Universidad Veracruzana). It also works for thesis and research projects.

> 📘 The full user manual is in Spanish: [`docs/Manual_CN_Method.pdf`](docs/Manual_CN_Method.pdf)

---

## Features

- **Real watersheds.** Reads a GeoTIFF of CN values. Cells outside the basin must be NoData. Cell area comes from the raster's CRS, so both projected (e.g., UTM) and geographic (lat/lon) rasters work.
- **Storms or daily series.** Takes storm events at any time step (minutes, hours, or date-times) and daily series spanning several years. In daily mode, each day is an independent event, and you can choose to adjust CN for antecedent moisture (AMC I/II/III) from the previous 5 days of rainfall.
- **Rainfall partitioning.** The hyetograph can be split into *Ia* / *Fa* / *Q*, and cumulative curves show when runoff begins.
- **Compare approaches.** CN can be applied in **distributed** mode (area-weighted, one calculation per CN value) or **lumped** mode (a single area-weighted mean CN). You can use **λ = 0.20** (NRCS standard) or **λ = 0.05** (Hawkins et al., 2002), which includes automatic conversion of *S*.
- **Volumes, maps, tables:**
  - runoff depth and volume, runoff coefficient, and peak intensity
  - a per-cell runoff map, downloadable as **GeoTIFF**
  - a full time-step table, downloadable as **CSV**
- **Flexible units.** Input rainfall in mm, cm or in. Output depths in mm or in, and volumes in m³, ha·m or ac·ft. You can change units after computing without re-running.
- **Built-in examples.** One click loads a real 53.3 km² basin with either a 24-h design storm or a full year of daily rainfall.

---

## Installation

### Requirements

- **R ≥ 4.1**: <https://www.r-project.org/>
- **RStudio** (recommended): <https://posit.co/download/rstudio-desktop/>
- An up-to-date web browser

### Install the R packages

```r
install.packages(c("shiny", "bslib", "terra", "plotly", "DT"))
```

**Linux:** `terra` needs the GDAL, GEOS and PROJ system libraries. On Ubuntu:

```bash
sudo apt install libgdal-dev libgeos-dev libproj-dev
```

### Get the code

```bash
git clone https://github.com/<user>/<repo>.git
```

Or download the ZIP. Keep `CN_METHOD.R` and `CN_BASIN.tif` **in the same folder**, because the example buttons read `CN_BASIN.tif` from there.

---

## Running the app

```r
shiny::runApp("path/to/CN_Method/CN_METHOD.R")
```

Example on Windows (use forward slashes):

```r
shiny::runApp("C:/Users/<you>/CN_Method/CN_METHOD.R")
```

If the app does not open in your browser:

```r
shiny::runApp("path/to/CN_METHOD.R", launch.browser = TRUE)
```

To stop the app, close the window and press **Stop** (or `Esc`) in the RStudio console.

---

## Repository structure

```
CN_Method/
├── CN_METHOD.R          # The Shiny application (single file)
├── CN_BASIN.tif         # Example CN raster (53.35 km², UTM 15N)
├── docs/
│   └── Manual_CN_Method.pdf   # User manual (Spanish)
├── LICENSE
└── README.md
```

---

## Input data

### 1. Curve Number raster

- GeoTIFF (`.tif` / `.tiff`) with one CN value per cell, clipped to the watershed, and **NoData outside the basin**.
- Cells outside `0 < CN ≤ 100` are ignored, and the app reports how many there were.
- If the raster has several bands, only the first is used. Maximum upload size is 500 MB.

### 2. Rainfall file (`.csv` / `.txt`)

- **Column 1:** time. **Column 2:** *incremental* rainfall, meaning the depth that fell during the interval ending at that time. Any extra columns are ignored.
- Missing values are treated as zero, and the app warns you how many there were.
- Times must be strictly increasing. The first interval is given the same duration as the second.

| Storm (time in hours) | Daily series (dates) |
|---|---|
| <pre>time_h,rain_mm<br>0.25,0.4<br>0.50,0.6<br>0.75,1.1<br>1.00,2.3</pre> | <pre>date,rain_mm<br>2025-01-01,0<br>2025-01-02,12.5<br>2025-01-03,3.2<br>2025-01-04,0</pre> |

Time can be **elapsed time** (minutes, hours or days) or a **date/date-time** string given with R format codes, such as `%Y-%m-%d`, `%d/%m/%Y`, or `%Y-%m-%d %H:%M`.

---

## Outputs

| Output | Description |
|---|---|
| Water-balance cards | *P*, *Ia*, *Fa*, *Q*, runoff coefficient *C = Q/P*, volume *V = Q·A*, and peak intensity. Always *P = Ia + Fa + Q* |
| Hyetograph | Depth or intensity, optionally split into *Ia*/*Fa*/*Q*, with bars drawn from the top if wanted |
| Cumulative curves and rates | *P*, *Ia + Fa*, *Ia*, *Fa*, and *Q* over time, plus loss, infiltration, and runoff rates |
| Runoff map | Total runoff depth per cell (GeoTIFF download in the original CRS) |
| Runoff by CN class | Runoff depth for each CN value, with point size proportional to area fraction |
| Time-step table | `time`, `dt_h`, `AMC`, `P`, `Ia`, `Fa`, `Q`, cumulative columns, and `Intensity_mm_h` (CSV download) |

---

## Method

Maximum potential retention (mm):

$$S = \frac{25400}{CN} - 254$$

Direct runoff for cumulative rainfall *P*, with $I_a = \lambda S$:

$$
Q = \begin{cases} \dfrac{(P - I_a)^2}{P - I_a + S} & P > I_a \\[2mm] 0 & P \le I_a \end{cases}
\qquad
F_a = P - I_a - Q
$$

- **Storm mode:** the equations are applied to cumulative rainfall $P_t$. Interval values are the differences between consecutive times.
- **Daily mode:** each day is an independent event with full initial abstraction.
- **Antecedent moisture (Chow et al., 1988):**

$$CN_I = \frac{4.2\,CN_{II}}{10 - 0.058\,CN_{II}} \qquad CN_{III} = \frac{23\,CN_{II}}{10 + 0.13\,CN_{II}}$$

| 5-day antecedent rainfall | Dormant season | Growing season |
|---|---|---|
| AMC I (dry) | < 12.7 mm | < 35.6 mm |
| AMC II (normal) | 12.7 – 27.9 mm | 35.6 – 53.3 mm |
| AMC III (wet) | > 27.9 mm | > 53.3 mm |

- **λ = 0.05 conversion (Hawkins et al., 2002):** $S_{0.05} = 1.33\,S_{0.20}^{1.15}$, with *S* in inches.
- **Distributed vs lumped:** distributed mode uses $Q_{basin} = \sum_k w_k\,Q(P, CN_k)$ with $w_k = A_k/A$. Lumped mode uses $\overline{CN} = \sum_k w_k CN_k$. Because *Q* is convex in *CN*, lumped runoff is generally ≤ distributed runoff.

---

## Examples

Both examples use `CN_BASIN.tif`: 53.35 km², 823 cells of 254.6 m in WGS 84 / UTM 15N, with CN 55–81 and an area-weighted mean CN of 69.1.

### Example 1: 24-h design storm (150 mm, 15-min steps)

| Options | Q (mm) | C |
|---|---|---|
| Distributed, λ = 0.20 | 67.9 | 0.453 |
| Lumped (CN = 69.1), λ = 0.20 | 67.4 | 0.449 |
| Distributed, λ = 0.05 | 61.1 | 0.407 |

With distributed CN and λ = 0.20, the storm splits into *Ia* = 23.5 mm and *Fa* = 58.7 mm, and runoff volume is about 3.62 × 10⁶ m³.

### Example 2: One year of daily rainfall (2025, 1 060.8 mm)

With the 5-day AMC adjustment (growing season), annual runoff is only **20.0 mm** (*C* = 0.019). Skipping the adjustment raises it to **85.2 mm**. Comparing the two examples shows why SCS-CN was formulated for storm events and needs care when applied to daily series.

---

## Limitations

- It estimates runoff **volume**, not discharge. A transform such as a unit hydrograph is needed to get a hydrograph.
- Runoff depends on cumulative rainfall, **not intensity**.
- The time distribution of *Fa* comes from the shape of the equation, not from infiltration physics.
- Daily application ignores redistribution and evapotranspiration between events. The AMC adjustment only approximates them.
- It covers direct runoff only, with no baseflow or interflow.
- Results are highly sensitive to *CN* and *λ*, especially for small storms.

---

## Troubleshooting

| Problem | Fix |
|---|---|
| Package installation fails | Check your internet connection. On Linux, install GDAL/GEOS/PROJ (see above) |
| `data_table.so: undefined symbol: SETLENGTH` when installing `plotly` (Linux) | Run `install.packages("data.table")`, then `install.packages("plotly")` |
| `CN_BASIN.tif was not found` | Put `CN_BASIN.tif` in the same folder as `CN_METHOD.R` |
| Whole rectangle treated as basin | The CN raster has no NoData outside the watershed |
| Rainfall looks wrong in the preview | Check units, the date format string, and the header checkbox |

---

## Authors

- **Dr. Josept David Revuelta Acosta** (contact: jrevuelta@uv.mx)
- Dr. Javier Garrido Meléndez
- Dr. Gerardo Alcalá Perea
- Dr. Roberto Agustín Conde Gutiérrez

Facultad de Ingeniería, Región Coatzacoalcos–Minatitlán, Universidad Veracruzana, México.

## How to cite

```
Revuelta Acosta, J. D., Garrido Meléndez, J., Alcalá Perea, G., & Conde Gutiérrez, R. A. (2026).
CN Method – Watershed Hydrology (Version 1.0.1) [Computer software]. Universidad Veracruzana.
https://github.com/<user>/<repo>
```

## License

<!-- Choose a license (e.g., MIT or GPL-3.0) and add a LICENSE file. -->
To be defined.

## References

1. Chow, V. T., Maidment, D. R., & Mays, L. W. (1988). *Applied Hydrology*. McGraw-Hill.
2. Hawkins, R. H., Jiang, R., Woodward, D. E., Hjelmfelt, A. T., & Van Mullem, J. A. (2002). Runoff curve number method: examination of the initial abstraction ratio. *Proc. 2nd Federal Interagency Hydrologic Modeling Conference*, Las Vegas, NV.
3. USDA-NRCS (2004). *National Engineering Handbook, Part 630 Hydrology, Ch. 10*.
4. USDA-SCS (1986). *Urban Hydrology for Small Watersheds* (TR-55).
