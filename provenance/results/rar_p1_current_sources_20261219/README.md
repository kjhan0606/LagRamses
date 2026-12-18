# Current Paper I source links

The manifest audits `paper1.tex` and `references.bib` from Overleaf
commit `a2cd07b1e3333f97ec8a8fa120d7c731f07d03c6`. It records their
checksums and the LagRamses branch revision used for the object check.
All 16 distinct version-pinned LagRamses links in the current manuscript
resolve locally to the expected file or directory type. Every cited
revision is an ancestor of the recorded LagRamses revision, which was
also the remote branch tip at the time of the check. All 33 citation
keys occur in the recorded bibliography.

The earlier [data index](../rar_p1_data_index_4158b4c/) inventories the
more extensive underlying sources for the earlier manuscript. Two current
links do not appear in that index. One is the index itself. The other is
the [later NGC 1672 kinematic-exposure record](../../NGC1672_KINEMATIC_EXPOSURE_2026-12-18.md),
also linked directly in the current manuscript. The exposure record must
remain attached to any proposed independent use of the galaxy.

Run `python verify.py /path/to/Overleaf/checkout` to recheck the recorded
Git objects and bibliography keys. The check does not verify external
website availability, observational data licences, the scientific content
of references, or the numerical calculations. It does not establish
coauthor approval or authorize a journal submission.
