# TES multisite bioinformatics and Statistical script

The analysis uses R and Python scripts. Input files are read from the `data` folder next to the scripts, and the outputs are CSV reports and figures.

## 1. System requirements

### Operating system

| Operating system | Version | Status |
|---|---|---|
| Windows 11 x64 | Build 26300 | Tested |

The scripts have not been tested on macOS or Linux.

### Software

| Software | Version tested | Needed for |
|---|---|---|
| R | 4.6.2(Bioinformatics)/4.4.3(Statistics) | R scripts |
| Python | 3.13.7 | Python scripts |
| RStudio (optional) | Any recent version | Running R scripts interactively |

### R packages

| Package | Version | Package | Version |
|---|---|---|---|
| asterTES | 0.1.0 | mgcv | 1.9-5 |
| data.table | 1.18.6.1 | moire | 3.7.0 |
| dcifer | 1.5.2 | openxlsx | 4.2.9 |
| dplyr | 1.2.1 | patchwork | 1.3.2 |
| ggbeeswarm | 0.7.3 | plotly | 4.12.1 |
| ggnewscale | 0.5.2 | purrr | 1.2.2 |
| ggplot2 | 4.0.3 | readr | 2.2.0 |
| ggpubr | 1.0.0 | readxl | 1.6.0 |
| grid | 4.6.2 (included with R) | reshape2 | 1.4.5 |
| gridExtra | 2.3.1 | scales | 1.4.0 |
| gt | 1.4.0 | stringr | 1.6.0 |
| gtsummary | 2.6.1 | tidyr | 1.3.2 |
| htmltools | 0.5.9 | tidyverse | 2.0.0 |
| igraph | 2.3.4 | vctrs | 0.7.3 |
| magrittr | 2.0.5 | webshot2 | 0.1.2 |
| survival | 3.8-12 | broom | 1.0.12 |
| | | writexl | 2.0.1 |

`webshot2` also needs a Chromium-based browser (Google Chrome or Microsoft Edge).

### Python packages

| Package | Version |
|---|---|
| matplotlib | 3.10.6 |
| pandas | 2.3.2 |
| cartopy | 0.24.1 |

### Hardware

No non-standard hardware is required. A standard desktop or laptop computer is sufficient.

## 2. Installation guide

An internet connection is required for installation.

### Step 1: Install the base software

1. Install [R 4.6.2](https://cran.r-project.org/).
2. Install [Rtools45](https://cran.r-project.org/bin/windows/Rtools/).
3. Install [Python 3.13.7](https://www.python.org/downloads/). Tick **Add python.exe to PATH** during installation.

### Step 2: Download the scripts

Download or clone this repository and unzip it if necessary.

### Step 3: Install the R packages

Open R or RStudio and run:

```r
# CRAN packages
install.packages(c(
  "tidyverse", "dplyr", "ggplot2", "tidyr", "stringr", "purrr", "readr",
  "data.table", "vctrs", "magrittr", "readxl", "writexl", "openxlsx",
  "scales", "htmltools", "plotly", "gtsummary", "gt", "webshot2",
  "ggpubr", "patchwork", "ggnewscale", "ggbeeswarm", "gridExtra",
  "reshape2", "igraph", "mgcv", "dcifer", "remotes","survival","broom","logistf","lmtest","sandwich"
))

# moire (EPPIcenter repository)
install.packages("moire", repos = c(
  "https://eppicenter.r-universe.dev",
  "https://cloud.r-project.org"
))

# asterTES (GitHub)
remotes::install_github("EPPIcenter/asterTES")
```

These commands install the latest available versions. To install the tested version of a CRAN package, use for example:

```r
remotes::install_version("dplyr", version = "1.2.1")
```

### Step 4: Install the Python packages

Open Command Prompt or PowerShell and run:

```bash
python -m pip install matplotlib==3.10.6 pandas==2.3.2 cartopy==0.24.1
```

### Typical install time

About 15 to 30 minutes on a normal desktop computer with a stable internet connection. Installation takes longer if R packages have to be built from source.

## 3. Demo

The files in the data folder are used to run the demo.

### Instructions

1. Open a terminal in the folder containing the scripts.
2. Run the scripts in this order:

```bash
Rscript [script_name].R
python [script_name].py
```

If `Rscript` is not recognised, open the R script in RStudio, set the working directory with **Session > Set Working Directory > To Source File Location**, and click **Source**.

### Expected run time

About 15 minutes to 1 hour on a normal desktop computer, depending on the system.

## 4. Instructions for use

### Running the software on your data

1. Back up the files in the `data` folder.
2. Place your own files in the `data` folder. Use the same file format, file names, sheet names and column names as the attached files, or update the file paths and column names in the scripts to match yours.
3. Run the scripts as described in the Demo section.
4. Check the CSV reports and figures in output folder. Copy them elsewhere before running a new dataset if the scripts overwrite earlier results.



