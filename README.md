# divpatterns

<!-- badges: start -->
[![R-CMD-check](https://github.com/jechave/divpatterns/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/jechave/divpatterns/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

divpatterns is a library of functions to calculate and analyse patterns of
protein evolutionary divergence at the sequence, structure and motion levels,
from homologous proteins, given their structures and a sequence alignment.

The package is in early development. Version 0.1.0 shows a family of
homologous structures in the browser.

## Installation

``` r
# install.packages("pak")
pak::pak("jechave/divpatterns")
```

## Viewing a family

You need a sequence alignment (FASTA), one structure file (PDB format, one
chain) per aligned sequence, and a table that gives the file of each sequence,
by its id in the alignment. Each sequence, without its gaps, must be the
sequence of the residues in its file.

``` r
library(divpatterns)

files <- data.frame(
  id = c("1abc_A", "2def_B", "3ghi_A"),
  file = c("1abc_A.pdb", "2def_B.pdb", "3ghi_A.pdb")
)
family <- read_family("family.fasta", files)
fit <- fit_to_reference(family, reference = "1abc_A")
view_family(fit, title = "My family")
```

`read_family()` places every residue of every structure in its alignment
column.

`fit_to_reference()` superposes each homolog on the reference on its own pair
core (residues within 1.2 Å after pruning) and gives each homolog's distance to
the reference at every alignment column.

`view_family()` writes one HTML file and opens it. The matrix of distances to
the reference (homologs by alignment columns) is linked to the 3D superposition
and to the alignment of the chains shown. Point at a cell to mark that residue
in 3D; click a row to show or hide that homolog.

The file holds its data and the 3Dmol.js library, so it works offline and can
be sent as it is. Cartoons need N, C and O atoms; chains with Calpha only are
drawn as traces.

## Residue properties and the pLDDT mask

Residue properties, such as pLDDT or B-factors, are given to `read_family()` as
a table with one row per residue: the columns `id`, `resno` and `insert` say
which residue (by the id of its sequence, and its residue number and insertion
code in its file), and each further column is a property.

``` r
properties <- read.csv("properties.csv") # columns id, resno, insert, plddt
family <- read_family("family.fasta", files, properties)
```

The page shows the values of every property when pointing at a residue. With a
property named `plddt`, a mask can be set at pLDDT 50, 70, 80 or 90: a
homolog's cell is masked when the homolog or the reference has a pLDDT below
the cutoff there. Masked residues are orange in the matrix and in 3D, and are
left out of the profile plot. The mask does not change the fit.

## The profile plot

Under the matrix, in the same columns, a plot shows the lrmsd (or nlrmsd) of
each homolog shown in 3D as a thin line, and their average as a thick line: the
log of the root-mean-square distance over the homologs shown with a value at
the column, where there are at least 3 (for nlrmsd, that average minus its
mean over the columns where it is drawn). Bars under it count those homologs.
The average is computed in the page for display; it is not a definition of a
family profile.
