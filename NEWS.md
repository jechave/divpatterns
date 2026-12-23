# divpatterns 0.3.0

The calculation goes now from the files to the profile in separate steps, and
the functions are named after what they give. Everything is calculated at the
residues of a reference protein, which must be given. Code written for 0.2.0
must be changed.

* `read_family()` is now two functions: `read_alignment()` reads the aligned
  sequences, and `read_structures()` the structures.
* `superpose()` replaces `fit_to_reference()`. The superposition is the same.
  Its result has the moved structures in `structures` (it was `family`), the
  `reference` by its identifier, the TM-scores and the homologs left out; the
  distances to the reference are no longer in it. `reference` must be given.
* A homolog that shares fewer than `min_shared` residues with the reference is
  left out, with a message, and the others are superposed. It was an error.
* `superpose()` has an argument `cores`, to superpose several homologs at the
  same time.
* New `mask_plddt()` removes the coordinates of residues of low pLDDT before
  the superposition.
* New `reference_columns()` keeps the columns of the alignment where the
  reference has a residue, to build the tree from, with `sequence_tree()` or
  another program.
* New `sequence_tree()` builds the neighbour-joining tree of the aligned
  sequences, from the reference's columns. The tree records its reference.
* New `site_contrasts()` gives Felsenstein's contrasts of the superposed
  structures at each residue of the reference and node of a rooted, binary
  tree, from `sequence_tree()` or from another program. Where the reference's
  residue was masked, the other structures give the contrasts.
* New `site_profile()` averages them into the profile of structural divergence.
* New `plot_contrasts()`, `plot_distributions()` and `plot_profile()` draw the
  contrasts of every node at every residue, their distribution at every
  residue, and the profile. They return `ggplot2` plots.
* `view_structures(structures, reference)` replaces `view_family()`. Its page
  is to look at the structures as read, before any mask, and find odd ones. It
  superposes them itself, and is not a step of the calculation:
    * Every homolog that shares 4 residues or more with the reference is
      superposed; the others are marked and placed at the reference's centre.
    * It can also be coloured by `lrsd` per substitution, which takes into
      account how much each sequence has diverged, and by pLDDT.
    * The distance of one homolog is called `lrsd`, and `nlrsd` (they were
      `lrmsd` and `nlrmsd`, but there is no mean in them).
    * The plot under the matrix has a line for each homolog shown, and no longer
      their average: for the profile, see `plot_profile()`.
    * The buttons of the pLDDT mask are now called *Highlight pLDDT below*.
    * Pages of large families are written about 10 times faster.
* New vignette, `vignette("divpatterns")`, which goes through the calculation with
  a family of 11 crystal structures, included in the package (`extdata/fkbp`).
* New vignette, `vignette("fitting")`, which fits the MSA model (package
  msamodel) and fit12 to the profile.
* Coordinates and TM-scores are named by structure: for example,
  `superposition$tm["2def_B"]`.
* The structures no longer keep the names of their files.

# divpatterns 0.2.0

* `fit_to_reference()` now superposes each homolog on the reference by the
  TM-score superposition, on the residues they share, and returns the TM-score
  of each fit (`tm`). The fit and the TM-score are those US-align gives with
  `-TMscore 1`. This replaces the pair core, which dropped the furthest residue
  until all lay within 1.2 Å: when its first fit, on all shared residues, was
  poor, it could end on a core of 15 to 20 residues while a fit placing over
  100 within 1.2 Å existed. The arguments `cutoff` and `min_core` are gone, and
  so are `core` and `reached` in the result. A homolog must share at least
  `min_shared` residues with the reference (default 22, the shortest length
  at which the TM-score's formula for d0 applies).
* `view_family()` shows each homolog's TM-score where it showed its core size.

# divpatterns 0.1.0

* First version: view a family of homologous structures in the browser.
* `fit_to_reference()` superposes each homolog on a reference on its own pair
  core, and gives each homolog's distance to the reference at every alignment
  column.
* `read_family()` reads a sequence alignment and one structure file per
  sequence, given by a table of ids and files, and places every residue in its
  alignment column. It can also read residue properties, such as pLDDT, from a
  table.
* `view_family()` writes an interactive page, one file that works offline: the
  matrix of distances to the reference, linked to the 3D superposition and to
  the alignment. The matrix and the 3D view are coloured by lrmsd or nlrmsd,
  with a mask for residues of low pLDDT, and a plot under the matrix shows the
  profiles of the homologs shown and their average.
