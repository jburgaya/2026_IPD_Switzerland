#!/usr/bin/env Rscript
# Clades and subclades on Gubbins phylogenies, with bootstrap support.
# Rscript check_clades.R --dir DIR [--outdir OUT] [--nboot 100] [--minsupport 70] [--cores 4] [--seed 1]
# DIR/<cluster>/ holds gubbins.final_tree.tre and gubbins.filtered_polymorphic_sites.fasta.
# OUT (default DIR/../../out/clades): clades_summary.tsv, clades_tips.tsv, <cluster>.pdf

suppressPackageStartupMessages({ library(ape); library(cluster); library(parallel) })
`%||%` <- function(x, y) if (is.null(x)) y else x

P <- list(kmax = 10, minsize = 2, tol = 0.02,      # clades: k <= 10, >= 2 tips, k tolerance
          subkmax = 6, subminsize = 3,             # subclades: k <= 6, >= 3 tips
          width = 183, height = 140,               # figure, mm (Nature double column)
          tree = "gubbins.final_tree.tre", aln = "gubbins.filtered_polymorphic_sites.fasta")
args <- commandArgs(TRUE)
arg  <- function(k, default) { i <- match(paste0("--", k), args); if (is.na(i)) default else args[i + 1] }
dir    <- normalizePath(arg("dir", stop("--dir is required")))
outdir <- arg("outdir", file.path(dir, "..", "..", "out", "clades"))
nboot  <- as.integer(arg("nboot", 100)); minsup <- as.numeric(arg("minsupport", 70))
cores  <- as.integer(arg("cores", 4))
dir.create(outdir, FALSE, TRUE)
RNGkind("L'Ecuyer-CMRG"); set.seed(as.integer(arg("seed", 1)))

### - partitioning - ###
prep <- function(tr) {                      
  tr <- collapse.singles(tr); tr$edge.length <- pmax(tr$edge.length, 0)
  ladderize(phangorn::midpoint(tr), right = FALSE)
}
tips_below <- function(tr) {                
  b <- c(as.list(tr$tip.label), vector("list", tr$Nnode))
  e <- reorder(tr, "postorder")$edge
  for (i in seq_len(nrow(e))) b[[e[i, 1]]] <- c(b[[e[i, 1]]], b[[e[i, 2]]])
  b
}

# Top-down split into monophyletic groups: repeatedly split one group at its MRCA into
# daughter subtrees (daughters < minsize tips are left ungrouped and the walk continues
# down the larger one), choosing the split with the highest mean silhouette width on
# patristic distances. k = smallest k with silhouette within `tol` of the best.
split_tree <- function(tr, kmax, minsize, tol, prefix) {
  nt <- Ntip(tr); below <- tips_below(tr); D <- cophenetic(tr)[tr$tip.label, tr$tip.label]
  kids <- split(tr$edge[, 2], tr$edge[, 1])
  cut <- function(n) {
    if (n <= nt) return(NULL)
    ch <- kids[[as.character(n)]]; big <- ch[lengths(below[ch]) >= minsize]
    if (length(big) >= 2) big else if (length(big)) cut(big)
  }
  lab <- function(nodes) { l <- setNames(integer(nt), tr$tip.label)
    for (i in seq_along(nodes)) l[below[[nodes[i]]]] <- i; l }
  sil <- function(nodes) { l <- lab(nodes); x <- l > 0
    mean(silhouette(l[x], as.dist(D[x, x]))[, 3]) }
  nodes <- nt + 1; path <- list()
  for (kk in seq(2, length.out = max(0, min(kmax, nt - 1) - 1))) {
    cand <- Filter(function(x) length(x) <= kk, lapply(seq_along(nodes), function(j) {
      s <- cut(nodes[j]); if (length(s)) c(nodes[-j], s) }))
    cand <- Filter(length, cand)
    if (!length(cand)) break
    s <- sapply(cand, sil); nodes <- cand[[which.max(s)]]
    path[[length(path) + 1]] <- list(k = length(nodes), nodes = nodes, sil = max(s))
  }
  if (!length(path)) return(NULL)
  ss <- sapply(path, `[[`, "sil"); best <- path[[which(ss >= max(ss) - tol)[1]]]
  g <- lab(best$nodes); g <- g[g > 0]
  ord <- rank(tapply(match(names(g), rev(tr$tip.label[tr$edge[tr$edge[, 2] <= nt, 2]])), g, min))
  list(groups = split(names(g), paste0(prefix, ord[as.character(g)])), sil = best$sil)
}

# clades, then candidate subclades within every clade
partition <- function(tr) {
  sp <- split_tree(tr, P$kmax, P$minsize, P$tol, "C")
  clades <- sp$groups %||% list(C1 = tr$tip.label)
  groups <- clades; parent <- setNames(rep(NA, length(clades)), names(clades))
  sil <- setNames(rep(sp$sil %||% NA, length(clades)), names(clades))
  for (cl in names(clades)) {
    if (length(clades[[cl]]) < 2 * P$subminsize) next
    s <- split_tree(extract.clade(tr, getMRCA(tr, clades[[cl]])), P$subkmax, P$subminsize, 0,
                    paste0(cl, "."))
    if (is.null(s)) next
    groups <- c(groups, s$groups)
    parent[names(s$groups)] <- cl; sil[names(s$groups)] <- s$sil
  }
  list(groups = groups, parent = parent, sil = sil)
}

# bootstrap: NJ trees on SNP distances from resampled alignment columns. Per group:
#   node      = % of replicates in which the group is monophyletic (classic node support)
#   partition = % of replicates in which the procedure defines exactly this group
bootstrap_support <- function(groups, aln) {
  key <- function(g) vapply(g, function(x) paste(sort(x), collapse = ","), "")
  reps <- mclapply(seq_len(nboot), function(i) {
    tr <- prep(nj(dist.dna(aln[, sample(ncol(aln), replace = TRUE)], "N", pairwise.deletion = TRUE)))
    cbind(node = vapply(groups, function(g) length(g) == 1 || is.monophyletic(tr, g), TRUE),
          partition = key(groups) %in% key(partition(tr)$groups))
  }, mc.cores = cores)
  if (any(vapply(reps, inherits, TRUE, "try-error"))) stop("bootstrap replicate failed")
  100 * Reduce(`+`, reps) / nboot
}

### - plot - ###
shade <- function(col, f) { x <- col2rgb(col)[, 1] / 255
  x <- if (f < 0) x * (1 + f) else x + (1 - x) * f; rgb(x[1], x[2], x[3]) }
draw <- function(tree, groups, parent, bs, file, title) {
  cl <- names(groups)[is.na(parent)]; sub <- names(groups)[!is.na(parent)]
  cols <- setNames(rep_len(c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9"),
                           length(cl)), cl)                            
  for (c in unique(parent[sub])) { s <- sub[parent[sub] == c]
    cols[s] <- sapply(seq(-0.5, 0.5, length.out = length(s)), function(f) shade(cols[[c]], f)) }
  of <- function(g) { x <- setNames(rep(NA, Ntip(tree)), tree$tip.label)
    x[unlist(groups[g])] <- rep(g, lengths(groups[g])); x }
  tip_grp <- ifelse(is.na(of(sub)), of(cl), of(sub))
  below <- tips_below(tree)
  ecol <- sapply(tree$edge[, 2], function(n) {  
    for (g in list(of(sub), of(cl))) { u <- unique(g[below[[n]]])
      if (length(u) == 1 && !is.na(u)) return(cols[[u]]) }
    "black" })
  N <- Ntip(tree); H <- max(node.depth.edgelength(tree))
  labels <- (P$height - 6) / (1.06 * N) >= 1.8  
  cairo_pdf(file, P$width / 25.4, P$height / 25.4)
  layout(matrix(1:2, 1), widths = c(0.66, 0.34))
  par(ps = 7, mar = c(0.5, 0.5, 0.5, 0), lend = 1)
  plot(tree, edge.color = ecol, edge.width = 1.1, show.tip.label = labels, cex = 5 / 7,
       tip.color = ifelse(is.na(tip_grp), "grey50", cols[tip_grp]),
       label.offset = 0.01 * H, y.lim = c(-0.06 * N, N + 0.5))
  if (!labels) tiplabels(pch = 16, cex = 0.3, col = ifelse(is.na(tip_grp), "grey50", cols[tip_grp]))
  for (g in names(groups)[lengths(groups) > 1]) { 
    n <- getMRCA(tree, groups[[g]])
    nodelabels(node = n, pch = if (is.na(parent[g])) 21 else 24, bg = cols[[g]], lwd = 0.5,
               cex = if (is.na(parent[g])) 0.9 else 0.75)
    nodelabels(sprintf("%.0f/%.0f", bs[g, 1], bs[g, 2]), n, frame = "none", adj = c(1.1, -0.45), cex = 5 / 7)
  }
  p <- pretty(c(0, H / 4)); len <- max(p[p > 0 & p <= H / 4]); y <- -0.035 * N   # scale bar
  segments(0, y, len, y); segments(c(0, len), y - 0.008 * N, c(0, len), y + 0.008 * N)
  text(len / 2, y, paste(len, "point substitutions"), pos = 1, offset = 0.35)
  par(mar = c(0.5, 0, 0.5, 0.5)); plot.new()
  ord <- unlist(lapply(cl, function(c) c(c, sub[parent[sub] %in% c])))
  txt <- sprintf("%s%s (n = %d), BS %.0f/%.0f", ifelse(is.na(parent[ord]), "", "    "), ord,
                 lengths(groups[ord]), bs[ord, 1], bs[ord, 2])
  lcol <- unname(cols[ord])
  if (any(is.na(tip_grp))) { txt <- c(txt, sprintf("%d tips in no clade", sum(is.na(tip_grp)))); lcol <- c(lcol, "grey50") }
  key <- c("", "clade MRCA", if (length(sub)) "subclade MRCA")
  legend("topleft", bty = "n", y.intersp = 1.15, seg.len = 1.5, title = title, title.adj = 0,
         legend = c(txt, key), col = c(lcol, NA, "black", "black")[seq_along(c(txt, key))],
         lwd = c(rep(2, length(txt)), rep(NA, length(key))),
         pch = c(rep(NA, length(txt)), NA, 21, 24)[seq_along(c(txt, key))], pt.bg = "grey80")
  mtext(sprintf("BS node/partition: %% of %d replicates monophyletic / re-identified", nboot),
        1, -1.4, adj = 0, cex = 5 / 7)
  mtext(bquote("Subclades: second split within a clade, shown if partition BS" >= .(minsup) * "%"),
        1, -0.5, adj = 0, cex = 5 / 7)
  invisible(dev.off())
}

### - run - ###
analyse <- function(d) {
  name <- basename(d)
  tree <- prep(read.tree(file.path(d, P$tree)))
  aln  <- read.dna(file.path(d, P$aln), "fasta", as.matrix = TRUE)
  if (!all(tree$tip.label %in% rownames(aln))) stop("tree tips missing from ", P$aln)
  pt <- partition(tree)
  bs <- bootstrap_support(pt$groups, aln[tree$tip.label, ])
  keep <- is.na(pt$parent) | bs[, "partition"] >= minsup   # subclades: reproducible partition
  stopifnot(all(sapply(pt$groups, function(g) length(g) == 1 || is.monophyletic(tree, g))))
  draw(tree, pt$groups[keep], pt$parent[keep], bs[keep, , drop = FALSE], file.path(outdir, paste0(name, ".pdf")),
       sprintf("%s (%d tips, midpoint-rooted)", name, Ntip(tree)))
  cat(sprintf("%-12s %4d tips  %d clades, %d/%d subclades retained\n", name, Ntip(tree),
              sum(is.na(pt$parent)), sum(keep & !is.na(pt$parent)), sum(!is.na(pt$parent))))
  tip_of <- function(sel) { x <- setNames(rep(NA, Ntip(tree)), tree$tip.label)
    g <- pt$groups[sel]; x[unlist(g)] <- rep(names(g), lengths(g)); x }
  list(summary = data.frame(cluster = name, level = ifelse(is.na(pt$parent), "clade", "subclade"),
                            group = names(pt$groups), parent = pt$parent,
                            n_tips = lengths(pt$groups), silhouette = round(pt$sil, 3),
                            bs_node = round(bs[, "node"]), bs_partition = round(bs[, "partition"]),
                            retained = keep),
       tips = data.frame(cluster = name, tip = tree$tip.label,
                         clade = tip_of(is.na(pt$parent)), subclade = tip_of(keep & !is.na(pt$parent))))
}
dirs <- dirname(Sys.glob(file.path(dir, "*", P$tree)))
dirs <- dirs[order(as.numeric(gsub("\\D", "", basename(dirs))))]
res <- Filter(Negate(is.null), lapply(dirs, function(d) tryCatch(analyse(d),
  error = function(e) { message(basename(d), " skipped: ", conditionMessage(e)); NULL })))
for (t in c("summary", "tips"))
  write.table(do.call(rbind, lapply(res, `[[`, t)), file.path(outdir, paste0("clades_", t, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE, na = "")
cat("Output:", normalizePath(outdir), "\n")
