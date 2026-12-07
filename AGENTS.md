# Concordance analysis

The user authorized a new `investigate_concordance.R` script and this local file;
this supersedes the parent instruction restricting edits to another R script.

- Preserve all original IQ-TREE outputs, gene trees, annotations, logs, and older scripts.
- Use relative, configurable paths and clearly marked RStudio sections. Dependencies: ape, ggplot2.
- Obtain gene identities from the gene-tree list in the Slurm log, sorted in bytewise filename order. Never pair annotation rows directly with trees.
- Validate tree counts, unique IDs, per-gene species counts, and the checked entries 7/8 before joining coordinates by BUSCO ID.
- Preserve IQ-TREE branch IDs by taxon splits through rerooting. Offset gCF labels above branches.
- Use `full_names.txt` for species names in figures. Rename plotting copies only; keep abbreviated IDs in analysis trees, matching, and tables. Validate that every reference taxon has a name.
- Preserve SVG assets in `phylopic/`. The additional illustrated full-topology figure uses optional package `rsvg` (available in `.R-library/` here); match filenames to full species names and preserve image proportions. Original figures remain separate. PDF/PNG silhouettes are rasterized from the SVG sources.
- Use IQ-TREE 2.0.3 neighbor ordering for alternative identities, before rerooting.
- Treat coordinates as 1-based inclusive. Map a gene once by its interval midpoint.
- Distinguish decisive gene counts from quartet-averaged site counts. Do not recompute site percentages from averaged counts.
- Keep unmapped trees in global counts, but exclude them from spatial plots. Scaffold ranges reflect observed coordinates, not assembly lengths.
- Run the script, reconcile focal counts against IQ-TREE, and visually inspect exported plots before completion.
