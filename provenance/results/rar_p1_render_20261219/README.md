# Paper I source and PDF check, 19 December 2026

The user-designated Overleaf checkout was at commit
`a2cd07b1e3333f97ec8a8fa120d7c731f07d03c6`. Its `paper1.tex` was
unchanged in the worktree. A clean temporary build used `pdflatex`,
`bibtex` with `mnras.bst` and `references.bib`, and two further
`pdflatex` passes. The resulting 17-page PDF has SHA-256
`9837bf320f9e01d08f2ba62dfc1bbc87e59383360a93b4b672dce92bb4a579ba`.
The current local `manuscript/paper1.pdf` was refreshed from that build.

The final log reports no undefined citations or references, multiply
defined labels, or overfull horizontal boxes. Underfull vertical-box
warnings remain. A rendered inspection of page 10 confirms that Figure 4
occupies one column and its caption is visible. The figure source is
the `figure` environment using `ddo154_pressure.pdf` at column width.

This check verifies the build and one requested figure layout. It is not
an independent audit of every numerical claim, citation or figure, and
it does not constitute coauthor approval or a journal submission. The
manuscript presents four development galaxies and does not claim an
independent confirmation or an evolved galaxy population. A coauthor
decision on the draft, corresponding-author details and publication of
the reproducibility materials remain open.
