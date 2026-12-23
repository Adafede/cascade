<!-- README.md is generated from README.qmd. Please edit README.qmd and render with quarto. -->

# CASCADE <img src="https://raw.githubusercontent.com/adafede/cascade/main/man/figures/logo.svg" align="right" height="139" />

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/adafede/cascade/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/adafede/cascade/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/adafede/cascade/graph/badge.svg)](https://app.codecov.io/gh/adafede/cascade)
[![r-universe
badge](https://adafede.r-universe.dev/cascade/badges/version?&color=blue&style=classic)](https://adafede.r-universe.dev/cascade)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.14515158.svg)](https://doi.org/10.5281/zenodo.14515158)
<!-- badges: end -->

**C**ontextualizing untargeted **A**nnotation with **S**emi-quantitative
**C**harged **A**erosol **D**etection for pertinent characterization of natural
**E**xtracts.

`cascade` is an R package for analyzing natural-product extracts by linking
untargeted LC-HRMS/MS feature tables and taxonomically informed metabolite
annotations with semi-quantitative universal detectors (CAD, PDA, ELSD). It
provides Fourier low-pass filtering, derivative-based peak sharpening,
exponential-Gaussian hybrid (EGH) peak fitting, trapezoidal integration, MS1
extracted ion chromatogram correlation, LOTUS/Wikidata chemotaxonomic summaries,
and interactive plots.

The original method is described at <https://doi.org/10.1021/acs.jafc.3c03099>.

![Workflow](https://raw.githubusercontent.com/adafede/cascade/main/man/figures/cascade-workflow.svg)

## Input Requirements

To process your own extracts you need:

- An [.mzML](https://en.wikipedia.org/wiki/Mass_spectrometry_data_format#mzML)
  file containing MS1 data along with at least one auxiliary chromatographic
  detector trace ([PDA](https://en.wikipedia.org/wiki/UV_detectors),
  [ELSD](https://en.wikipedia.org/wiki/Evaporative_light_scattering_detector),
  or [CAD](https://en.wikipedia.org/wiki/Charged_aerosol_detector)). See
  [wiki/How-to-create-a-compliant-mzML-file](https://github.com/adafede/cascade/wiki/How-to-create-a-compliant-mzML-file).
- A [.csv](https://en.wikipedia.org/wiki/Comma-separated_values) feature table
  exported from [mzmine](https://mzio.io).
- A [.tsv](https://en.wikipedia.org/wiki/Tab-separated_values) annotation table
  from [TIMA](https://taxonomicallyinformedannotation.github.io/tima/).

## Installation

`cascade` is not on CRAN. Requires R (\>= 4.5.0) and NetCDF system libraries for
`mzR` (`brew install netcdf` on macOS; `libnetcdf-dev` on Debian/Ubuntu).

Install from source on GitHub:

```r
# Using pak
pak::pak("adafede/cascade")

# Or using remotes
remotes::install_github("adafede/cascade")
```

Or install prebuilt binaries when available via r-universe:

```r
install.packages(
  "cascade",
  repos = c(
    "https://adafede.r-universe.dev",
    "https://cran.r-universe.dev",
    "https://bioc.r-universe.dev"
  )
)
```

Because the package bundles roughly 45 MB of `bzip2`-compressed example datasets
under `data/`, initial source installation takes several minutes.

## Quickstart

All bundled examples use *Swertia chirayita* LC-CAD-HRMS/MS data and run offline
with `show_example = TRUE`:

```r
library(cascade)

# Inspect detector retention-time alignment and peak integration
check_chromatograms_alignment(show_example = TRUE)
check_peaks_integration(show_example = TRUE)

# Integrate detector peaks and correlate with MS1 extracted ion chromatograms
peaks <- process_compare_peaks(show_example = TRUE)

# Build interactive pseudochromatograms and treemaps from TIMA annotations
plots <- generate_pseudochromatograms(show_example = TRUE)

# Visualize standalone TIMA annotation outputs
prepare_tima_annotations(show_example = TRUE) |>
  plot_tima()
```

Further step-by-step examples are available in the [get started
vignette](https://adafede.github.io/cascade/vignettes/cascade.html).

## Reading the Results

- Peak areas are semi-quantitative: relative areas on the detector trace, not
  concentrations.
- A feature is attributed to a detector peak when its MS1 ion chromatogram
  correlates with the peak shape (`comparison_score`, at least `0.8` by
  default). Several features can match one peak; its area is then split equally
  among them.
- Annotations come from TIMA and are putative. Those scoring below
  `min_confidence`, or with different structures tied at the top rank, are
  reported as not confident rather than as a structure.
- `generate_tables()` lists only peaks with a correlated feature, and its
  `Peak Area [%]` is relative to the listed peaks.

## Scope and Limitations

- **Network-dependent functions**: `generate_ids()` queries the Wikidata SPARQL
  endpoint (`query.wikidata.org`, falling back to QLever). `generate_ids()` and
  `generate_tables()` download the LOTUS snapshot from Zenodo to
  `data/source/libraries/lotus.csv.gz` under the working directory when that
  file is absent.
- **Detector assumptions**: `process_compare_peaks()` correlates MS1 XICs
  against one trace, `detector = "cad"`, `"pda"`, or `"bpi"`; another universal
  detector (e.g. ELSD) is read by mapping its chromatogram ID in `headers`. The
  detector-to-MS offset `shift` (min) aligns the feature overlap and XIC windows
  (`[rt_min + shift, rt_max + shift]`); `check_chromatograms_alignment()` can
  estimate it (`cad_shift = "auto"`).
- **Bundled data coverage**: *Swertia chirayita* extract. Chromatograms are
  bundled for both polarities; MS1 data, features, and annotations for positive
  mode only. External files must follow the mzmine CSV and TIMA TSV column
  schemas.

## Citations and Dependencies

To cite `cascade` in publications, run `citation("cascade")`:

- CASCADE: <https://doi.org/10.1021/acs.jafc.3c03099>

Depending on the steps in your workflow, please also cite the upstream tools and
resources used:

- mzmine: <https://doi.org/10.1038/s41587-023-01690-2>
- SIRIUS (<https://doi.org/10.1038/s41592-019-0344-8>), CSI:FingerId
  (<https://doi.org/10.1073/pnas.1509788112>), ZODIAC
  (<https://doi.org/10.1038/s42256-020-00234-6>), CANOPUS
  (<https://doi.org/10.1038/s41587-020-0740-8>), COSMIC
  (<https://doi.org/10.1038/s41587-021-01045-9>)
- LOTUS (<https://doi.org/10.7554/eLife.70780>); note the snapshot DOI you used:
  <https://doi.org/10.5281/zenodo.5794106>
- ISDB (<https://doi.org/10.1021/acs.analchem.5b04804>); note the version DOI
  you used: <https://doi.org/10.5281/zenodo.5607185>
- TIMA (<https://doi.org/10.3389/fpls.2019.01329>); note the version DOI you
  used: <https://doi.org/10.5281/zenodo.5797920>
- NPClassifier: <https://doi.org/10.1021/acs.jnatprod.1c00399>

Core R package dependencies declared in `DESCRIPTION`: `baseline`, `curl`,
`data.table`, `ggplot2`, `gt`, `mzR`, and `plotly`.
