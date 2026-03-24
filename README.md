README
================

# CANCAN

## Description

CANCAN (Copy number integrative ANalysis in CANcer) is an R package that
provides a comprehensive set of functions for analyzing and presenting
sequencing-based copy number and somatic variant data in an integrative
manner.\
It is specifically designed for use in precision cancer diagnostics.

The package integrates several novel strategies for normalization and
feature extraction from copy number data, utilizing all available
sequencing information to increase the resolution and robustness of the
analysis.\
CANCAN is compatible with data from a wide range of sequencing platforms
currently used in clinical settings.

## Installation

You can install the latest version of CANCAN directly from GitHub:

``` r
# Install devtools if not already installed
install.packages("devtools")

# Install CANCAN from GitHub
devtools::install_github("arnevpladsen/CANCAN")
```

## Details

The main function in the carma package is the `CANCAN_pipeline`
function. The minimum required input for running the funciton is 1)
normalized copy ratio data and 2) allele frequency data from a tumor
sample. Allele frequencies from a panel of normals can optionally be
added in order to perform normalization of allele frequenices. Haplotype
data from phasing may additionally be added for improved allele
frequency estimation.

## Authors

Maintainer: Arne Pladsen <arne.v.pladsen@gmail.com>

## Examples

``` r

# Run CANCAN pipeline 
        CANCAN_pipeline(
            results.dir = "path/RES_dir", 
            sample.ids = sample.ids,
            normal.ids = normal.ids,
            tumor.cr.files = list.files("path/CR", full.names=T),
            tumor.af.files = list.files("path/TUMOR", full.names=T),
            normal.af.files = list.files("path/NORMAL", full.names=T),
            normalize.baf = T,
            hg = "grch38"
            )
```
