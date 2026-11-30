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
