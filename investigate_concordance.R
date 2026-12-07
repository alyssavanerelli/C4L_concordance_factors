# Concordance around an IQ-TREE branch and across AnePap scaffolds
# Run sections in order in RStudio (working directory = this script's folder),
# or: Rscript investigate_concordance.R
# Dependencies, installed separately if needed: install.packages(c("ape", "ggplot2"))

# 1. Settings and helpers ---------------------------------------------------
input_dir <- "."
species_names_file <- "full_names.txt" # tab-separated abbreviation and full species name
silhouette_dir <- file.path(input_dir, "phylopic")
# Optional SVG dependency can be installed in a project-local library.
if (dir.exists(file.path(input_dir, ".R-library"))) {
  .libPaths(c(file.path(input_dir, ".R-library"), .libPaths()))
}
output_dir <- file.path(input_dir, "outputs", "psc75")
window_bp <- 5e6
scaffolds_per_page <- 6L
outgroup_taxa <- c("CroNil", "PelSin")
for (pkg in c("ape", "ggplot2")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Install required package: ", pkg)
}
library(ape)
library(ggplot2)
stopifnot(window_bp > 0, window_bp == floor(window_bp), scaffolds_per_page > 0)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
input <- function(x) file.path(input_dir, x)
check <- function(ok, message) if (!isTRUE(ok)) stop(message, call. = FALSE)
species_names <- read.delim(input(species_names_file), header = FALSE, sep = "\t",
                           quote = "", comment.char = "", col.names = c("id", "name"),
                           colClasses = "character", stringsAsFactors = FALSE)
species_names[] <- lapply(species_names, trimws)
check(!anyNA(species_names) && all(nzchar(species_names$id)) && all(nzchar(species_names$name)) &&
        !anyDuplicated(species_names$id) && !anyDuplicated(species_names$name),
      "Species name mapping must contain unique, nonempty IDs and full names.")
full_name <- function(ids) {
  result <- species_names$name[match(ids, species_names$id)]
  check(!anyNA(result), paste("Missing full species name:", paste(ids[is.na(result)], collapse = ", ")))
  result
}
# Rename a plotting copy only: analysis trees and split matching retain their IDs.
named_for_plot <- function(tr) {
  tr$tip.label <- full_name(tr$tip.label)
  tr
}
categories <- c("Concordant", "Alternative 1", "Alternative 2", "Other discordance", "Non-decisive")
colors <- setNames(c("#0072B2", "#E69F00", "#009E73", "#AA4499", "#999999"), categories)
# Canonical unrooted split: use the smaller side, breaking equal-size ties by name.
split_key <- function(side, universe) {
  a <- sort(side, method = "radix")
  b <- sort(setdiff(universe, side), method = "radix")
  a <- paste(a, collapse = "|"); b <- paste(b, collapse = "|")
  paste(sort(c(a, b), method = "radix"), collapse = " // ")
}
descendants <- function(tr) {
  children <- split(tr$edge[, 2], tr$edge[, 1])
  descend <- function(n) {
    if (n <= Ntip(tr)) return(tr$tip.label[n])
    unlist(lapply(children[[as.character(n)]], descend), use.names = FALSE)
  }
  lapply(tr$edge[, 2], descend)
}
edge_keys <- function(tr) vapply(descendants(tr), split_key, "", universe = tr$tip.label)
read_stats <- function(path) read.delim(input(path), comment.char = "#", check.names = FALSE,
                                       na.strings = "NA", stringsAsFactors = FALSE)
save_base <- function(name, draw, width = 11, height = 8) {
  for (ext in c("pdf", "png")) {
    path <- file.path(output_dir, paste0(name, ".", ext))
    # Replace completed figures atomically, including cloud-placeholder outputs.
    temporary_path <- tempfile(pattern = ".figure_", tmpdir = output_dir, fileext = paste0(".", ext))
    if (ext == "pdf") pdf(temporary_path, width = width, height = height)
    else png(temporary_path, width = width, height = height, units = "in", res = 150)
    tryCatch(draw(), finally = dev.off())
    check(file.rename(temporary_path, path), paste("Could not replace figure:", path))
  }
  if (interactive()) draw()
}
save_csv <- function(x, name) write.csv(x, file.path(output_dir, paste0(name, ".csv")),
                                       row.names = FALSE, na = "NA")

# 2. Numbered species tree: inspect this before choosing a branch -----------
gene_stat <- read_stats("gcf.psc75.cf.stat")
site_stat <- read_stats("scf.psc75.cf.stat")
reference <- read.tree(input("gcf.psc75.cf.branch"))
site_reference <- read.tree(input("scf.psc75.cf.branch"))
check(identical(reference, site_reference), "Gene/site branch trees differ; investigate before joining.")
check(Ntip(reference) == 18L && !anyDuplicated(reference$tip.label), "Expected 18 unique reference taxa.")
invisible(full_name(reference$tip.label))
check(!anyDuplicated(gene_stat$ID) && identical(gene_stat$ID, site_stat$ID), "Invalid statistic IDs.")
ref_keys <- edge_keys(reference)
ref_ids <- rep(NA_integer_, nrow(reference$edge))
internal <- reference$edge[, 2] > Ntip(reference)
ref_ids[internal] <- as.integer(reference$node.label[reference$edge[internal, 2] - Ntip(reference)])
check(setequal(na.omit(ref_ids), gene_stat$ID), "Branch IDs do not match statistics.")
branch_lookup <- data.frame(ID = ref_ids[internal], split = ref_keys[internal])
display_tree <- root(unroot(reference), outgroup = outgroup_taxa, resolve.root = TRUE)
display_keys <- edge_keys(display_tree)
check(all(branch_lookup$split %in% display_keys), "A branch was lost during rerooting.")
save_csv(branch_lookup, "psc75_branch_id_splits")
draw_numbered <- function() {
  par(mar = c(3, 1, 4, 1))
  plot(named_for_plot(display_tree), use.edge.length = FALSE, show.node.label = FALSE,
       cex = .85, label.offset = .3, node.depth = 2)
  # Root split can appear twice; annotate it once.
  e <- match(branch_lookup$split, display_keys)
  labels <- paste0("ID ", branch_lookup$ID, " | ",
                   sprintf("%.1f%%", gene_stat$gCF[match(branch_lookup$ID, gene_stat$ID)]))
  edgelabels(labels, edge = e, frame = "none", adj = c(.5, -.5), cex = .65)
  title("PSC75 species tree: IQ-TREE branch ID | gCF")
  mtext(paste0("Cladogram; rooted on ", paste(full_name(outgroup_taxa), collapse = " + "),
               ". IDs identify branches."), side = 1, cex = .75)
}
save_base("psc75_numbered_tree", draw_numbered, 14, 10)

# 3. Select a branch, and extract its four groups ---------------------------
target_branch_id <- 23L  # EDIT after inspecting the numbered tree above.
prefix <- paste0("branch_", target_branch_id)
emit <- function(x, suffix) save_csv(x, paste0(prefix, "_", suffix))
selected_edge <- which(ref_ids == target_branch_id)
check(length(selected_edge) == 1L, "Select an existing IQ-TREE branch ID.")
parent <- reference$edge[selected_edge, 1]; child <- reference$edge[selected_edge, 2]
# IQ-TREE's Newick parser adds child neighbors in written order, then the parent.
# Gene groups: child neighbors first, then parent-side neighbors.
# Reference AB|CD, DF1 AC|BD, DF2 AD|BC. Site code reverses endpoint order,
# which preserves these same alternative splits.
# Sources: iqtree/iqtree2 tag v2.0.3, tree/mtree.cpp extractQuadSubtrees,
# tree/discordance.cpp computeGeneConcordance and computeSiteConcordance.
adj <- lapply(seq_len(Ntip(reference) + reference$Nnode), function(n) {
  c(reference$edge[reference$edge[, 1] == n, 2], reference$edge[reference$edge[, 2] == n, 1])
})
left <- setdiff(adj[[child]], parent); right <- setdiff(adj[[parent]], child)
check(length(left) == 2 && length(right) == 2, "Selected branch lacks four groups (root artifact or polytomy).")
component <- function(node, previous) {
  if (node <= Ntip(reference)) return(reference$tip.label[node])
  unlist(lapply(setdiff(adj[[node]], previous), component, previous = node), use.names = FALSE)
}
groups <- setNames(c(lapply(left, component, previous = child),
                     lapply(right, component, previous = parent)), LETTERS[1:4])
check(length(unlist(groups)) == 18 && !anyDuplicated(unlist(groups)), "Invalid surrounding groups.")
check(all(lengths(groups) > 0), "Empty surrounding group.")
emit(data.frame(group = rep(names(groups), lengths(groups)), taxon = unlist(groups, use.names = FALSE)), "groups")
focal <- gene_stat[gene_stat$ID == target_branch_id, ]
focal_site <- site_stat[site_stat$ID == target_branch_id, ]
summary_gene <- data.frame(category = categories[1:4],
  percent = as.numeric(focal[c("gCF", "gDF1", "gDF2", "gDFP")]),
  gene_trees = as.numeric(focal[c("gCF_N", "gDF1_N", "gDF2_N", "gDFP_N")]), decisive_trees = focal$gN)
summary_site <- data.frame(category = categories[1:3],
  percent = as.numeric(focal_site[c("sCF", "sDF1", "sDF2")]),
  mean_sites_per_quartet = as.numeric(focal_site[c("sCF_N", "sDF1_N", "sDF2_N")]),
  mean_decisive_sites_per_quartet = focal_site$sN, sampled_quartets = 100L)
check(abs(sum(summary_gene$percent) - 100) <= .03, "Gene percentages fail rounding check.")
check(all(is.na(summary_site$percent)) || abs(sum(summary_site$percent) - 100) <= .03,
      "Site percentages fail rounding check.")
emit(summary_gene, "gene_support"); emit(summary_site, "site_support")
print(summary_gene); print(summary_site)

# Build the three full trees from unchanged component subtrees, without lengths.
subnewick <- function(node, previous) {
  if (node <= Ntip(reference)) return(reference$tip.label[node])
  pieces <- vapply(setdiff(adj[[node]], previous), subnewick, "", previous = node)
  if (length(pieces) == 1) return(pieces)
  paste0("(", paste(pieces, collapse = ","), ")")
}
parts <- c(vapply(left, subnewick, "", previous = child),
           vapply(right, subnewick, "", previous = parent))
orders <- list(c(1,2,3,4), c(1,3,2,4), c(1,4,2,3))
make_topology <- function(parts, ord) read.tree(text = sprintf("((%s,%s),(%s,%s));",
                                                            parts[ord[1]], parts[ord[2]], parts[ord[3]], parts[ord[4]]))
full_trees <- lapply(orders, function(ord) make_topology(parts, ord))
expected_splits <- vapply(orders, function(ord) split_key(unlist(groups[ord[1:2]]), reference$tip.label), "")
for (i in 1:3) {
  check(setequal(full_trees[[i]]$tip.label, reference$tip.label), "Alternative lost taxa.")
  expected <- unique(c(setdiff(ref_keys, ref_keys[selected_edge]), expected_splits[i]))
  check(setequal(edge_keys(full_trees[[i]]), expected), "Alternative changed a non-focal split.")
}
group_colors <- setNames(c("#332288", "#337EA8", "#AA4455", "#117733"), names(groups))
draw_alternatives <- function(with_silhouettes = FALSE) {
  par(mfrow = c(1,3), mar = c(3, .5, 5, .5), oma = c(5,0,2,0))
  if (with_silhouettes) par(cex = 1)
  for (i in 1:3) {
    tr <- full_trees[[i]]
    # If the focal rearrangement breaks the outgroup clade, show an unrooted tree.
    if (is.monophyletic(tr, outgroup_taxa)) tr <- root(unroot(tr), outgroup_taxa, resolve.root = TRUE)
    else tr <- unroot(tr)
    # Descending node order: arrange daughter clades by their number of tips.
    tr <- ladderize(tr, right = TRUE)
    tip_groups <- vapply(tr$tip.label, function(t) names(groups)[vapply(groups, function(g) t %in% g, TRUE)], "")
    if (!with_silhouettes) {
      plot(named_for_plot(tr), use.edge.length = FALSE, show.node.label = FALSE, cex = .8,
           tip.color = group_colors[tip_groups], label.offset = .25)
    } else {
      # Reserve separate horizontal space for the tree, full names, and silhouettes.
      depth <- max(node.depth(tr, method = 2)) - 1
      plot(tr, use.edge.length = FALSE, node.depth = 2, show.tip.label = FALSE,
           show.node.label = FALSE, x.lim = c(0, depth / .46))
      positions <- get("last_plot.phylo", envir = get(".PlotPhyloEnv", asNamespace("ape")))
      tip_y <- positions$yy[seq_len(Ntip(tr))]
      label_x <- max(positions$xx) + .25
      text(label_x, tip_y, full_name(tr$tip.label), adj = c(0, .5),
           font = 3, cex = .8, col = group_colors[tip_groups])
      # Convert inches to plot units so images retain their aspect ratio on either device.
      x_per_in <- diff(par("usr")[1:2]) / par("pin")[1]
      y_per_in <- diff(par("usr")[3:4]) / par("pin")[2]
      label_right <- label_x + strwidth(full_name(tr$tip.label), font = 3, cex = .8)
      for (j in seq_len(Ntip(tr))) {
        icon <- silhouette_images[[tr$tip.label[j]]]
        if (is.null(icon)) next
        aspect <- dim(icon)[2] / dim(icon)[1]
        height_in <- min(.38, .62 / aspect)
        width_in <- height_in * aspect
        # Place each image just after its own label, with a constant physical gap.
        icon_left <- label_right[j] + .10 * x_per_in
        icon_right <- icon_left + width_in * x_per_in
        check(icon_right < par("usr")[2], "Silhouette exceeds panel width; increase figure width.")
        rasterImage(as.raster(icon), icon_left,
                    tip_y[j] - height_in*y_per_in/2, icon_right,
                    tip_y[j] + height_in*y_per_in/2, interpolate = TRUE)
      }
    }
    ed <- match(expected_splits[i], edge_keys(tr))
    edgelabels("*", edge = ed, frame = "none", col = colors[i], cex = 1.6)
    title(main = categories[i], col.main = colors[i], cex.main = 1, line = 3)
    mtext(sprintf("Genes: %s (%.2f%%)\nSites: %.2f%%", format(summary_gene$gene_trees[i], big.mark = ","),
                  summary_gene$percent[i], summary_site$percent[i]), side = 3, line = .3, cex = .75)
  }
  mtext(paste("Branch", target_branch_id, "- reference and alternative arrangements"), outer = TRUE, side = 3, cex = 1.15)
  mtext("* Focal split support, not support for the entire illustrated tree. Cladograms; no estimated alternative lengths.", outer = TRUE, side = 1, line = 1, cex = .75)
  mtext(sprintf("Other discordance: %s genes (%.2f%%); multiple arrangements, not a fourth tree.",
                format(focal$gDFP_N, big.mark = ","), focal$gDFP), outer = TRUE, side = 1, line = 2.4, cex = .8)
}
save_base(paste0(prefix, "_full_topologies"), draw_alternatives, 18, 10)
# Additional illustrated figure. Original SVG assets are never modified.
silhouette_files <- list.files(silhouette_dir, pattern = "[.]svg$", full.names = TRUE, ignore.case = TRUE)
if (length(silhouette_files)) {
  check(requireNamespace("rsvg", quietly = TRUE),
        "Install optional package rsvg to render the SVGs in phylopic/ (install.packages('rsvg')).")
  silhouette_names <- gsub("_", " ", sub("[.][sS][vV][gG]$", "", basename(silhouette_files)))
  silhouette_ids <- species_names$id[match(silhouette_names, species_names$name)]
  check(!anyNA(silhouette_ids) && !anyDuplicated(silhouette_ids),
        "Each SVG filename must uniquely match a full species name, with underscores for spaces.")
  # Rasterize at high resolution for base R PDF/PNG placement; preserve transparent backgrounds.
  silhouette_images <- setNames(lapply(silhouette_files, function(path) {
    bitmap <- rsvg::rsvg(path, height = 600)
    occupied <- bitmap[,,4] > .01
    check(any(occupied), paste("Empty SVG silhouette:", path))
    bitmap[range(which(rowSums(occupied) > 0))[1]:range(which(rowSums(occupied) > 0))[2],
           range(which(colSums(occupied) > 0))[1]:range(which(colSums(occupied) > 0))[2], , drop = FALSE]
  }), silhouette_ids)
  emit(data.frame(taxon = silhouette_ids, species = silhouette_names, svg_file = silhouette_files),
       "silhouette_sources")
  save_base(paste0(prefix, "_full_topologies_phylopic"),
            function() draw_alternatives(with_silhouettes = TRUE), 21, 11)
}
draw_groups <- function(cladogram = FALSE, clade_labels = NULL, names_on_tips = FALSE) {
  check(!names_on_tips || !is.null(clade_labels), "Tip clade names require clade labels.")
  if (!is.null(clade_labels)) {
    check(identical(names(clade_labels), names(groups)), "Clade labels must name groups A through D in order.")
  }
  layout(matrix(c(1,2,3,4,4,4), 2, 3, byrow = TRUE),
         heights = if (names_on_tips) c(5,1) else c(3,2))
  par(mar = c(1,1,4,1))
  for (i in 1:3) {
    tr <- make_topology(LETTERS[1:4], orders[[i]])
    # Use the same group as the display outgroup in all three cladograms.
    # This changes presentation only, not the focal unrooted split or its support.
    if (cladogram) tr <- root(unroot(tr), outgroup = "D", resolve.root = TRUE)
    if (cladogram && names_on_tips) {
      # Custom top-to-bottom order; rotate nodes without changing their splits.
      top_to_bottom <- list(c("D", "A", "B", "C"), c("D", "B", "A", "C"),
                            c("D", "A", "B", "C"))[[i]]
      original_splits <- sort(edge_keys(tr))
      tr <- rotateConstr(tr, rev(top_to_bottom))
      check(identical(sort(edge_keys(tr)), original_splits), "Tip rotation changed topology.")
    }
    tip_colors <- group_colors[tr$tip.label]
    if (names_on_tips) tr$tip.label <- unname(clade_labels[tr$tip.label])
    plot(tr, type = if (cladogram) "phylogram" else "unrooted",
         use.edge.length = FALSE, cex = if (names_on_tips) 1 else 1.5,
         x.lim = if (names_on_tips) c(0, 5.5) else NULL,
         tip.color = tip_colors)
    if (cladogram && names_on_tips) {
      plotted <- get("last_plot.phylo", envir = get(".PlotPhyloEnv", asNamespace("ape")))
      displayed <- tr$tip.label[order(plotted$yy[seq_len(Ntip(tr))], decreasing = TRUE)]
      check(identical(displayed, unname(clade_labels[top_to_bottom])),
            "Displayed clade order does not match the requested order.")
    }
    title(categories[i], col.main = colors[i])
    mtext(sprintf("Genes %.2f%% | Sites %.2f%%", summary_gene$percent[i], summary_site$percent[i]), side = 3, cex = .8)
  }
  par(mar = c(0,1,0,1)); plot.new()
  legend_y <- .97
  if (!names_on_tips) for (i in 1:4) {
    group_description <- if (is.null(clade_labels)) paste(full_name(groups[[i]]), collapse = ", ") else clade_labels[i]
    lines <- strwrap(paste0(names(groups)[i], ": ", group_description), width = 112)
    for (line in lines) {
      text(.02, legend_y, line, adj = c(0, 1), col = group_colors[i], cex = .9)
      legend_y <- legend_y - .085
    }
    legend_y <- legend_y - .035
  }
  note <- "Site counts are averages over 100 quartets; there is no fourth site category."
  if (cladogram) note <- paste(if (names_on_tips)
    "Display rooted on Outgroups; branch lengths have no scale." else
    "Display rooted on group D; branch lengths have no scale.", note, sep = "\n")
  text(.02, .02, note, adj = c(0, 0), cex = .8)
}
save_base(paste0(prefix, "_four_group_topologies"), draw_groups, 12, 7)
save_base(paste0(prefix, "_four_group_topologies_cladograms"),
          function() draw_groups(cladogram = TRUE), 12, 7)
# These clade names describe branch 23's groups specifically, not arbitrary branches.
if (target_branch_id == 23L) {
  clade_labels <- c(A = "Dibamidae", B = "Gekkota",
                    C = "All Remaining Squamates", D = "Outgroups")
  save_base(paste0(prefix, "_four_group_topologies_clade_names"),
            function() draw_groups(clade_labels = clade_labels), 12, 7)
  save_base(paste0(prefix, "_four_group_topologies_cladograms_clade_names"),
            function() draw_groups(cladogram = TRUE, clade_labels = clade_labels), 12, 7)
  save_base(paste0(prefix, "_four_group_topologies_cladograms_clade_names_on_tips"),
            function() draw_groups(cladogram = TRUE, clade_labels = clade_labels,
                                   names_on_tips = TRUE), 15, 6)
}

# 4. Recover and validate gene identities from the local Slurm log ----------
log_lines <- readLines(input("slurm-55932281-busco_phy.out"), warn = FALSE)
header <- grep("Identified [0-9]+ BUSCO sequences that are complete and single-copy in at least 4 species:", log_lines)
check(length(header) == 1L, "Expected exactly one gene-tree BUSCO list in log.")
gene_ids <- strsplit(log_lines[header + 1L], ",", fixed = TRUE)[[1]]
check(all(grepl("^[0-9]+at8509$", gene_ids)) && !anyDuplicated(gene_ids), "Malformed/duplicate gene-tree BUSCO IDs.")
gene_ids <- sort(gene_ids, method = "radix") # bytewise, not numerical sorting
count_lines <- grep("^[0-9]+at8509[[:space:]]+[0-9]+$", log_lines, value = TRUE)
counts <- read.table(text = count_lines, col.names = c("busco_gene_ID", "species"))
check(!anyDuplicated(counts$busco_gene_ID), "Repeated BUSCO species-count records in log.")
gene_trees <- read.tree(input("ALL.tree"))
check(inherits(gene_trees, "multiPhylo") && length(gene_trees) == length(gene_ids), "Tree count and log IDs disagree.")
observed_species <- vapply(gene_trees, Ntip, 0L)
check(identical(as.integer(observed_species), as.integer(counts$species[match(gene_ids, counts$busco_gene_ID)])),
      "Per-tree species counts disagree with sorted BUSCO log mapping.")
check(identical(gene_ids[c(7,8)], c("10022at8509", "10025at8509")), "Known entries 7/8 changed.")
# Exact Newick fixtures supplied by the user, verified against original records.
fixtures <- c(
"((LepNig:0.031980830,(ChaBot:0.017551522,(AriEle:0.006905174,VipLat:0.003472237)0.908:0.010427559)0.989:0.025099353)0.875:0.010103888,(CycPin:0.003722261,((CorCil:0.017630320,PleGil:0.017744709)0.854:0.006965072,(AnnSte:0.014170265,AspMar:0.017833472)0.739:0.003315927)0.305:0.003498130)0.694:0.000000005,((FurPar:0.026257941,(CroNil:0.023541459,(SphPun:0.019060963,PelSin:0.018267444)0.368:0.007706911)0.930:0.016040378)0.743:0.000000005,(EulEur:0.032901753,(EubMac:0.007008597,LepLis:0.027877697)0.714:0.006933632)0.764:0.004407885)0.773:0.000000005);",
"(((LepNig:0.124674449,(ChaBot:0.073100217,(AriEle:0.041298829,VipLat:0.027919295)0.864:0.013794934)0.746:0.025731271)0.985:0.060016964,((AnnSte:0.038117695,AspMar:0.082023825)0.813:0.013956646,(CycPin:0.064808738,FurPar:0.080685625)0.376:0.010323954)0.737:0.006681662)0.829:0.019938700,((DibSmi:0.038440114,AnePap:0.062324806)0.982:0.050060986,((EulEur:0.042496783,LepLis:0.043820096)0.851:0.017305586,(EubMac:0.038603327,CorCil:0.077711936)0.465:0.009004115)0.827:0.013491576)0.767:0.013068724,(PleGil:0.076317185,(SphPun:0.091285810,(CroNil:0.047126744,PelSin:0.079148418)0.844:0.032108280)0.984:0.052438052)0.291:0.016490886);"
)
for (i in 1:2) check(identical(gene_trees[[i+6]], read.tree(text = fixtures[i])), "Known tree fixture changed.")
coords <- read.table(input("gene_names.txt"), header = FALSE, sep = "", quote = "", comment.char = "",
                     col.names = c("busco_gene_ID", "scaffold", "start", "end", "mrna_ID"),
                     colClasses = c("character", "character", "numeric", "numeric", "character"), na.strings = c("NA", "."))
check(!anyNA(coords$busco_gene_ID) && !anyDuplicated(coords$busco_gene_ID), "Missing/duplicate coordinate BUSCO IDs.")
complete_location <- complete.cases(coords[c("scaffold", "start", "end")])
check(all(complete_location | (is.na(coords$scaffold) & is.na(coords$start) & is.na(coords$end))), "Partially missing coordinates.")
valid <- coords[complete_location, ]
check(all(is.finite(valid$start) & is.finite(valid$end) & valid$start >= 1 & valid$end >= valid$start &
          valid$start == floor(valid$start) & valid$end == floor(valid$end)), "Invalid 1-based inclusive intervals.")
joined <- coords[match(gene_ids, coords$busco_gene_ID), ]
genes <- data.frame(tree_index = seq_along(gene_ids), busco_gene_ID = gene_ids,
                    species = observed_species, joined[c("scaffold", "start", "end", "mrna_ID")], row.names = NULL)
genes$mapped <- complete.cases(genes[c("scaffold", "start", "end")])
check(all(vapply(gene_trees, function(t) "AnePap" %in% t$tip.label, TRUE) == genes$mapped),
      "AnePap presence disagrees with coordinate availability for this dataset.")
check(sum(genes$mapped) == 11046 && sum(!genes$mapped) == 224, "Unexpected mapping totals for this PSC75 dataset.")
annotation_only <- coords[!coords$busco_gene_ID %in% gene_ids, ]
check(identical(annotation_only$busco_gene_ID, "19112at8509"), "Annotation-only records changed.")
emit(genes[c("tree_index", "busco_gene_ID", "species")], "tree_id_mapping")
emit(annotation_only, "annotation_without_tree")

# 5. Classify every tree and reconcile against IQ-TREE ----------------------
message("Classifying ", length(gene_trees), " trees for branch ", target_branch_id, "...")
classify <- function(tr) {
  check(!anyDuplicated(tr$tip.label) && all(tr$tip.label %in% reference$tip.label), "Duplicate or unexpected gene-tree taxa.")
  observed <- lapply(groups, intersect, y = tr$tip.label)
  if (any(lengths(observed) == 0)) return(categories[5])
  # Integer bit masks encode splits exactly for this 18-taxon reference.
  # Compute descendants once per node rather than sorting taxon strings per edge.
  weights <- setNames(2^(seq_along(reference$tip.label)-1), reference$tip.label)
  children <- split(tr$edge[,2], tr$edge[,1])
  masks <- numeric(Ntip(tr) + tr$Nnode)
  masks[seq_len(Ntip(tr))] <- weights[tr$tip.label]
  descend_mask <- function(n) {
    if (masks[n] == 0) masks[n] <<- sum(vapply(children[[as.character(n)]], descend_mask, 0))
    masks[n]
  }
  root_node <- setdiff(tr$edge[,1], tr$edge[,2])[1]
  total <- descend_mask(root_node)
  edge_masks <- masks[tr$edge[,2]]
  keys <- pmin(edge_masks, total-edge_masks)
  supports <- vapply(orders, function(ord) {
    side <- sum(weights[unlist(observed[ord[1:2]])])
    min(side, total-side) %in% keys
  }, TRUE)
  check(sum(supports) <= 1L, "Tree supports incompatible focal splits.")
  if (any(supports)) categories[which(supports)] else categories[4]
}
# Synthetic checks distinguish the two alternatives and missing-group handling.
check(identical(vapply(full_trees, classify, ""), categories[1:3]), "Synthetic topology classification failed.")
missing_group_tree <- drop.tip(full_trees[[1]], groups[[1]])
check(classify(missing_group_tree) == "Non-decisive", "Missing-group classification failed.")
genes$category <- vapply(gene_trees, classify, "")
actual <- as.integer(table(factor(genes$category, levels = categories)))
check(identical(actual[1:4], as.integer(summary_gene$gene_trees)),
      paste("Classification differs from IQ-TREE:", paste(actual[1:4], collapse = "/")))
check(sum(actual[1:4]) == focal$gN, "Decisive denominator mismatch.")
if (target_branch_id == 23L) {
  check(identical(actual[1:4], c(2499L,2166L,2447L,3868L)), "Branch 23 regression failed.")
  check(identical(summary_site$percent, c(35.36,32.06,32.58)), "Branch 23 site regression failed.")
}
emit(genes, "genes"); emit(genes[!genes$mapped, ], "trees_without_coordinates")

# 6. Aggregate by physical window and scaffold -----------------------------
window_index <- function(midpoint) floor((midpoint - 1) / window_bp)
check(identical(window_index(c(1, window_bp, window_bp+1)), c(0,0,1)), "Window boundary regression failed.")
mapped <- genes[genes$mapped, ]
mapped$midpoint <- (mapped$start + mapped$end) / 2
mapped$window <- window_index(mapped$midpoint)
scaffolds <- unique(mapped$scaffold)
scaffolds <- scaffolds[order(suppressWarnings(as.numeric(sub("^scaffold_", "", scaffolds))), scaffolds, na.last = TRUE)]
aggregate_rows <- function(d, scaffold, window = NA_real_) {
  n <- as.integer(table(factor(d$category, levels = categories)))
  decisive <- sum(n[1:4])
  data.frame(scaffold = scaffold, window = window, category = categories,
             count = n, decisive = decisive, total_genes = sum(n),
             proportion = c(if (decisive > 0) n[1:4]/decisive else rep(NA_real_,4), NA_real_))
}
windows <- do.call(rbind, lapply(scaffolds, function(s) {
  d <- mapped[mapped$scaffold == s, ]
  # Include the observed coordinate envelope; empty intervening windows are retained.
  ws <- seq(window_index(min(d$start)), window_index(max(d$end)))
  do.call(rbind, lapply(ws, function(w) aggregate_rows(d[d$window == w, ], s, w)))
}))
windows$start <- windows$window * window_bp + 1
windows$end <- (windows$window + 1) * window_bp
windows$midpoint_mb <- (windows$start + windows$end) / 2e6
scaffold_summary <- do.call(rbind, lapply(scaffolds, function(s) aggregate_rows(mapped[mapped$scaffold == s, ], s)))
check(sum(windows$count) == nrow(mapped) && sum(scaffold_summary$count) == nrow(mapped), "Aggregation lost/duplicated genes.")
for (s in scaffolds) for (cat in categories) {
  check(sum(windows$count[windows$scaffold == s & windows$category == cat]) ==
          sum(mapped$scaffold == s & mapped$category == cat), "Window category totals disagree.")
}
emit(windows, "windows"); emit(scaffold_summary, "scaffolds")
emit(data.frame(status = c("Mapped trees", "Unmapped trees", "Annotations without tree"),
                count = c(sum(genes$mapped),sum(!genes$mapped),nrow(annotation_only))), "mapping_summary")

# 7. Plot scaffold windows with aligned sampling-count tracks --------------
plot_theme <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(),
  legend.position = "bottom", strip.background = element_rect(fill = "#F0F3F5"),
  plot.title = element_text(face = "bold"))
# Grid viewports keep count panels directly below the corresponding support panels.
save_pair <- function(name, top, bottom, width = 13, height = 10) {
  draw <- function() {
    a <- ggplotGrob(top); b <- ggplotGrob(bottom)
    a$widths <- b$widths <- grid::unit.pmax(a$widths, b$widths)
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(2,1, heights = c(.59,.41))))
    grid::pushViewport(grid::viewport(layout.pos.row = 1)); grid::grid.draw(a); grid::popViewport()
    grid::pushViewport(grid::viewport(layout.pos.row = 2)); grid::grid.draw(b); grid::popViewport(2)
  }
  save_base(name, draw, width, height)
}
page_groups <- split(scaffolds, ceiling(seq_along(scaffolds)/scaffolds_per_page))
for (page in seq_along(page_groups)) {
  ss <- page_groups[[page]]
  d <- windows[windows$scaffold %in% ss, ]
  d$scaffold <- factor(d$scaffold, levels = ss)
  d$category <- factor(d$category, levels = categories)
  # Same facet layout and x ranges on both tracks, including empty windows.
  top <- ggplot(d[d$category != "Non-decisive", ], aes(midpoint_mb, proportion, fill = category)) +
    geom_col(width = window_bp/1e6, na.rm = TRUE) + facet_wrap(~scaffold, ncol = 3, scales = "free_x") +
    scale_fill_manual(values = colors, limits = categories[1:4], drop = FALSE) +
    coord_cartesian(ylim = c(0,1)) + scale_y_continuous(breaks = seq(0,1,.25), labels = function(x) paste0(100*x,"%")) +
    labs(title = paste("Branch", target_branch_id, "| Gene-tree support along", full_name("AnePap"), "scaffolds"),
         subtitle = paste(window_bp/1e6, "Mb windows; midpoint assignment; observed coordinate coverage only"),
         x = NULL, y = "Fraction of decisive genes", fill = NULL) + plot_theme
  count_d <- d[!duplicated(d[c("scaffold", "window")]), ]
  cnt <- rbind(transform(count_d, status = "Decisive", n = decisive),
               transform(count_d, status = "Non-decisive", n = total_genes-decisive))
  bottom <- ggplot(cnt, aes(midpoint_mb, n, fill = status)) + geom_col(width = window_bp/1e6) +
    facet_wrap(~scaffold, ncol = 3, scales = "free_x") +
    scale_fill_manual(values = c("Decisive" = "#455A64", "Non-decisive" = "#CCCCCC")) +
    labs(x = "Scaffold position (Mb)", y = "Gene count", fill = NULL,
         caption = "Blank support windows have no decisive genes. Scaffold ends and unsampled terminal regions are unknown.") + plot_theme
  save_pair(paste0(prefix, "_windows_page_", page), top, bottom)
}
scaffold_summary$scaffold <- factor(scaffold_summary$scaffold, levels = scaffolds)
scaffold_summary$category <- factor(scaffold_summary$category, levels = categories)
top <- ggplot(subset(scaffold_summary, category != "Non-decisive"), aes(scaffold, proportion, fill = category)) +
  geom_col(na.rm = TRUE) + scale_fill_manual(values = colors, limits = categories[1:4], drop = FALSE) +
  geom_text(aes(group = category,
                label = ifelse(is.na(proportion), NA_character_, sprintf("%.2f%%", 100 * proportion)),
                colour = ifelse(category == "Alternative 1", "black", "white")),
            position = position_stack(vjust = .5), size = 2.6, fontface = "bold", na.rm = TRUE) +
  scale_colour_identity() +
  coord_cartesian(ylim = c(0,1)) + scale_y_continuous(breaks = seq(0,1,.25), labels = function(x) paste0(100*x,"%")) +
  labs(title = paste("Branch",target_branch_id,"| Support by", full_name("AnePap"), "scaffold"),
       subtitle = "Each bar summarizes mapped decisive genes; scaffold labels are categorical.",
       x = NULL, y = "Fraction of decisive genes", fill = NULL) + plot_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
d <- scaffold_summary[!duplicated(scaffold_summary$scaffold), ]
cnt <- rbind(transform(d, status = "Decisive", n = decisive), transform(d, status = "Non-decisive", n = total_genes-decisive))
bottom <- ggplot(cnt, aes(scaffold, n, fill = status)) + geom_col() +
  scale_fill_manual(values = c("Decisive" = "#455A64", "Non-decisive" = "#CCCCCC")) +
  labs(x = NULL, y = "Gene count", fill = NULL) + plot_theme + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_pair(paste0(prefix, "_scaffold_summary"), top, bottom, 13, 9)

# 8. Provenance and interpretation -----------------------------------------
writeLines(c(paste("Branch:", target_branch_id), paste("Window bp:", window_bp),
  "Tree IDs: gene-tree list from Slurm log, sorted bytewise to match shell filename expansion.",
  "Ordering checked by all taxon counts, AnePap presence, and exact supplied entries 7/8.",
  "Support classifies focal splits, not whole gene-tree topologies. Input support labels are not used to collapse branches.",
  "Non-decisive trees lack at least one surrounding taxon group; excluded from support denominators.",
  "Gene counts include unmapped trees globally; genome plots include mapped trees only.",
  "Site counts are means over 100 quartets, not unique alignment-site counts.",
  "Scaffold positions are 1-based inclusive; plots show observed coverage, not assembly lengths.",
  "IQ-TREE v2.0.3 sources: https://github.com/iqtree/iqtree2/blob/v2.0.3/tree/discordance.cpp",
  "https://github.com/iqtree/iqtree2/blob/v2.0.3/tree/mtree.cpp",
  capture.output(sessionInfo())), file.path(output_dir, paste0(prefix, "_analysis_notes.txt")))
message("Validated and saved outputs to ", normalizePath(output_dir))
