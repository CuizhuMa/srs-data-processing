# SRS MNPs Data Processing

Unified Python workflow for extracting, blank-correcting, calculating concentrations, and plotting SRS micro/nanoplastics data.

## Inputs

Place the raw SRS CSV files in one folder. Each row should represent one particle and include:

- `MinFeretDiameter`
- `MaxFeretDiameter`
- `Polymer`

The procedural blank is expected to be named:

```text
Fareo_21B blank.csv
```

## Processing Steps

The pipeline creates:

- `data1.csv`: particle-level extraction with file name, particle ID, Feret diameters, and polymer type.
- `data2_blank extraction.csv`: polymer-specific blank-corrected particle counts.
- `data3_counts_per_L.csv`: polymer-specific and total number concentrations in counts/L.
- `data4_ng_per_L.csv`: polymer-specific and total mass concentrations in ng/L.
- `data3_counts_per_L_bar.*`: stacked number-concentration bar plots.
- `data4_ng_per_L_bar.*`: stacked mass-concentration bar plots.

## Assumptions

- Feret diameters are exported in pixels.
- Pixel-to-size calibration: `0.199 um/pixel`.
- Counts represent five fields of view.
- Filter scaling factor: `411`.
- Sample volume: `0.1 L`.
- Blank-corrected negative values are set to zero.
- Mass is estimated using a spherical model with diameter equal to the mean of minimum and maximum Feret diameters.

Polymer densities in g/cm3:

| Polymer | Density |
|---|---:|
| PVC | 1.38 |
| PA66 | 1.14 |
| PMMA | 1.19 |
| PS | 1.05 |
| PE | 0.94 |
| PET | 1.38 |
| PP | 0.91 |

## Usage

Install dependencies:

```bash
python3 -m pip install -r requirements.txt
```

Run the full workflow:

```bash
python3 src/srs_pipeline.py all --data-dir "/path/to/SRS"
```

Run individual steps:

```bash
python3 src/srs_pipeline.py data1 --data-dir "/path/to/SRS"
python3 src/srs_pipeline.py data2 --data-dir "/path/to/SRS"
python3 src/srs_pipeline.py data3 --data-dir "/path/to/SRS"
python3 src/srs_pipeline.py data4 --data-dir "/path/to/SRS"
python3 src/srs_pipeline.py plot-counts --data-dir "/path/to/SRS"
python3 src/srs_pipeline.py plot-mass --data-dir "/path/to/SRS"
```

