# divpatterns

<!-- badges: start -->
[![R-CMD-check](https://github.com/jechave/divpatterns/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/jechave/divpatterns/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

divpatterns calculates the profile of structural divergence of a family of
homologous proteins, residue by residue along a reference protein, from their
structures and the alignment of their sequences. It also shows the structures,
superposed, in the browser, to find odd ones.

The package is in early development.

## Installation

``` r
# install.packages("remotes")
remotes::install_github("jechave/divpatterns", dependencies = TRUE, build_vignettes = TRUE)
```

This also installs the vignette, and the packages needed to build it.

## Getting started

The vignette goes through the whole calculation with a real family, included in
the package, and explains each step:

``` r
vignette("divpatterns")
```

A second vignette fits two models to the profile, the MSA model (package
[msamodel](https://github.com/jechave/msamodel)) and fit12, and compares them:

``` r
vignette("fitting", package = "divpatterns")
```

## From the files to the profile

You need a sequence alignment (FASTA), one structure file (PDB format, one
chain) per aligned sequence, and a table that gives the file of each sequence,
by its id in the alignment. Each sequence, without its gaps, must be the
sequence of the residues in its file.

``` r
library(divpatterns)

files <- data.frame(
  id = c("1abc_A", "2def_B", "3ghi_A", "4jkl_A"),
  file = c("1abc_A.pdb", "2def_B.pdb", "3ghi_A.pdb", "4jkl_A.pdb")
)

alignment     <- read_alignment("family.fasta")
tree          <- sequence_tree(reference_columns(alignment, "1abc_A"), "1abc_A")

structures    <- read_structures(files, alignment)
view_structures(structures, "1abc_A")   # look at them first
superposition <- superpose(structures, reference = "1abc_A")

contrasts     <- site_contrasts(superposition, tree)
profile       <- site_profile(contrasts)

plot_profile(profile)
```

| Object | What it is | Made from |
|---|---|---|
| `alignment` | the aligned sequences | the FASTA file |
| `tree` | the tree of the sequences | the reference's columns of the alignment, by `sequence_tree()` or another program |
| `structures` | the coordinates, each residue in its alignment column | the structure files and the whole alignment |
| `superposition` | the structures moved onto the reference, with their TM-scores | the structures |
| `contrasts` | a table: one row per residue and node of the tree | the superposition and the tree |
| `profile` | a table: one row per residue | the contrasts |

A contrast compares the positions of a residue on the two sides of a node of
the tree, taking into account the length of the branches between them
(Felsenstein 1985). `contrasts` has the squared contrast, `sc`, and
`lrsc = log(sqrt(sc))`. The profile, `mlrsc`, is the mean of `lrsc` over the
nodes.

Everything is calculated at the residues of the reference: the superposition,
the contrasts, the profile, and the tree, which is built from the columns where
the reference has a residue (`reference_columns()`). `read_structures()` needs
the whole alignment, to place every residue of every file.

`sequence_tree()` builds a neighbour-joining tree. A tree from another program
can take its place: write `reference_columns(alignment, "1abc_A")` as a FASTA
file (see `?reference_columns`), build the tree from it, and read it with
`tree <- ape::read.tree("family.nwk")`. See `?site_contrasts` for what it must
satisfy.

With a large family, `superpose(structures, "1abc_A", cores = 12)` superposes 12 homologs
at the same time (not on Windows).

## What is left out, and how you are told

Some proteins and residues cannot be used, and are left out. Except where noted
below, a message says which, and why: read the messages.

- **`superpose()`** leaves out a homolog that shares fewer than `min_shared`
  residues (22 by default) with the reference. A message names it, with the
  number of residues it shares, and `superposition$left_out` lists it. It has no
  contrasts. See `?superpose`.
- **`sequence_tree()`** leaves out of the tree, with a message naming them:
  - sequences without a distance to some other sequence: no identical residue
    in the columns they share, or no column in common. They are left out one
    at a time, the one with most such pairs first, until every pair left has a
    distance;
  - all but one of a set of identical sequences (their distance is 0, and a
    contrast between them would divide by 0): the reference is kept, or else
    the one with most residues;
  - a sequence at the end of a negative branch longer than its sister.

  The reference is never left out. See `?sequence_tree`.
- **`site_contrasts()`** gives no contrasts to the structures that are not in
  the tree; a message says how many, and names them. At a residue where fewer
  than 3 structures have coordinates, there are no contrasts: the residue has
  one row with `NA`, no value in the profile, and a gap in the plots. There is
  no message for this. See `?site_contrasts`.

`mask_plddt()` removes coordinates too, but only when you call it, with the
cutoff you choose.

## Plots

``` r
active_site <- c(57, 102, 195) # residue numbers of the reference

plot_contrasts(contrasts, tree, mark = active_site)
plot_distributions(contrasts, mark = active_site)
plot_profile(profile, mark = active_site)
```

- `plot_contrasts()` draws `lrsc` at every node (rows, by clade) and residue. It
  shows which nodes have the high values.
- `plot_distributions()` draws how the nodes' `lrsc` is distributed at each
  residue.
- `plot_profile()` draws `mlrsc` plus and minus `1.96 * se`, and the number of
  nodes at each residue.

They have the same residue axis and are `ggplot2` plots, so the patchwork
package can stack them:
`plot_contrasts(contrasts, tree) / plot_distributions(contrasts) / plot_profile(profile)`.

## Masking residues of low pLDDT

Residue properties, such as pLDDT or B-factors, are given to
`read_structures()` as a table with one row per residue: the columns `id`,
`resno` and `insert` say which residue (by the id of its sequence, and its
residue number and insertion code in its file), and each further column is a
property. With a property named `plddt`, `mask_plddt()` removes the coordinates
of the residues below a cutoff, so that they count neither in the superposition
nor in the contrasts:

``` r
properties    <- read.csv("properties.csv") # columns id, resno, insert, plddt
structures    <- read_structures(files, alignment, properties)
structures    <- mask_plddt(structures, cutoff = 70)
superposition <- superpose(structures, reference = "1abc_A")
```

## Viewing the structures

``` r
view_structures(structures, reference = "1abc_A", title = "My family")
```

`view_structures()` superposes every homolog on the reference, writes one HTML
file and opens it. It is meant for looking at the structures as read, before
any mask, and finding odd ones. The matrix of distances to the
reference (homologs by alignment columns) is linked to the 3D superposition, to
the alignment of the chains shown, and to a plot with one line per homolog
shown. Point at a cell to mark that residue in 3D; click a row to show or hide
that homolog.

| Colour by | What it is | What it shows |
|---|---|---|
| lrsd | `log(d)`, `d` the distance to the reference | homologs that are far |
| lrsd per substitution | `log(d / sqrt(n))`, `n = -log(sequence identity)` | homologs that are far for how much their sequence has diverged |
| nlrsd | `lrsd` minus the homolog's mean | segments that are odd for that homolog |
| pLDDT | the property named `plddt`, if there is one | segments of low confidence |

These values compare each homolog with the reference. They are not the contrasts
of the tree, nor the profile.

The buttons *Highlight pLDDT below* show in orange which residues
`mask_plddt()` would remove with that cutoff, without changing the
superposition. A homolog that shares fewer than 4 residues with the reference
cannot be superposed: it is in the last rows, in light orange, and drawn with its
centre at the reference's.

The file holds its data and the 3Dmol.js library, so it works offline and can
be sent as it is. Cartoons need N, C and O atoms; chains with Calpha only are
drawn as traces. The values of every residue property are shown when pointing at
a residue.
