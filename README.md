# Computational pathology of the melanoma tumour microenvironment

**How much does nuclear density vary across a single melanoma section?** This Python pilot processes one public TCGA-SKCM whole-slide image from end to end. It measures the density of candidate nuclear profiles in stained tissue. The detector uses classical image processing and has no trained model.

![Whole-slide overview, density map and three detection overlays](results/overview.jpg)

## Reading the map

Across 792 tiles, the detector found **75,493 candidates in 19.07 mm²** of segmented tissue, or **3,959 candidates/mm²**. Among the 297 fields meeting the display threshold, density rose from 2,447 at the 10th percentile to 5,290 at the 90th, a 2.16-fold difference. Field C looks more densely stained than field A. Differences in staining can also affect how many objects pass the threshold.

Each coloured square represents a 512 × 512 pixel field (about 256 µm wide). White areas have less than 0.03 mm² of segmented tissue per tile. The three fields nearest the 10th, 50th and 90th percentiles show how the detector behaves across the distribution. Cyan rings mark centroids. Yellow lines mark tissue edges where visible.

## Where the single-cell study fits

The [companion melanoma scRNA-seq project](https://github.com/chumawinnie/scRNA-melanoma-TME) reports differences between acral and cutaneous melanoma in GSE215120. The slide comes from a different cohort. This comparison connects research questions only. No cells or patients were matched.

| Companion project observation | What the image measures | How to test the link |
| --- | --- | --- |
| The acral group had a higher reported regulatory T-cell fraction and fewer cytotoxic CD8 cells | Total nuclear density can rise in an immune-rich field or in tightly packed tumour | Use matched multiplex staining and annotated tumour boundaries to compare immune-cell densities inside and outside tumour |
| CD8 cells differed in checkpoint gene expression | H&E density cannot identify PDCD1 or HAVCR2 expression | Map expression in matched spatial data with cell-type annotations |

A useful next experiment would compare the same regions across adjacent stained sections. Any subtype comparison needs multiple independent patients per group. Tiles from this slide are spatial observations within one specimen.

## Reproduce the analysis

Tested with Python 3.12 on Linux. Use a fresh virtual environment. The first run downloads about 48 MB from the NCI Genomic Data Commons and checks its MD5 against the file manifest.

```bash
python -m pip install -r requirements.txt
python -m unittest -v
python analysis.py
python check.py
python plot.py
python analysis.py --strict
```

- [summary.json](results/summary.json) contains slide dimensions, pixel spacing, area and aggregate counts.
- [tiles.csv](results/tiles.csv) contains level-zero top-left coordinates in pixels, total and tissue pixels, tissue area in mm², counts and density. Empty tissue has undefined density.
- The run creates results/centroids.csv locally with x and y in level-zero pixels from the top left. The optional stricter run writes to strict/.
- The synthetic tests check empty glass and an object centred on a tile boundary. The consistency check reconciles exported coordinates with all tile counts. Neither test establishes biological accuracy.

## Method and limitations

1. OpenSlide reads every level-zero tile with a 32 px margin. Only centroids inside the central tile count. This reduces edge effects, although large connected regions may still be split inconsistently.
2. A colour mask selects pink and purple tissue using max(red, blue) − green > 10, green < 226 and blue > 45. Morphological closing fills small gaps and components below 400 px are dropped. The mask includes stroma and other stained areas.
3. After HED colour deconvolution and Gaussian smoothing, threshold the haematoxylin channel at 0.024. Use local maxima of the smoothed distance transform to seed watershed segmentation. Keep regions of 48–600 px (about 12–150 µm²).
4. Divide total detections by total masked area from both OpenSlide pixel spacings. The display filter applies only to the map and field percentiles.

**Threshold sensitivity is substantial.** Raising the stain threshold from 0.024 to 0.045 reduced the count to 12,176 (639/mm²), an 84% drop on the same tissue mask. The lower threshold was selected after visual inspection on this slide to retain lighter profiles. Neither value has been calibrated against expert labels. See the [stricter run](results/strict_summary.json).

Pigment, folds, stain intensity and overlapping nuclei can all bias detection. A region can contain several detections per nucleus or miss faint nuclei. The slide was selected for its small download size. Before drawing biological conclusions, compare predictions against independent manual annotations on additional slides and report detection precision, recall and count error. Research demonstration only.

## Data and acknowledgement

Results are based on data generated by [The Cancer Genome Atlas Research Network](https://www.cancer.gov/tcga). [GDC slide record](https://portal.gdc.cancer.gov/files/1c451cf0-f212-482c-b163-1abfbbbbb31d) · TCGA-HR-A5NC-01Z-00-DX1 · diagnostic SVS · 17,989 × 11,135 px · 0.5005 µm/px. The raw slide is excluded from version control.

Single-cell context comes from the companion README and [Zhang et al., Nature Communications (2022)](https://doi.org/10.1038/s41467-022-34877-3).
