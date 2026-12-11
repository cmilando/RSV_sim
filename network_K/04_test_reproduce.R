# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# TEST: the K-group sampler reproduces the Z-only code in 06_runIt.R
#
# Run from the repo root:  Rscript network_K/04_test_reproduce.R
#
# For each setting the population is rebuilt from scratch and the seed is
# reset, then:
#   OLD: functions from 04_network2.R + 06_set_Contacts.R, build from 06_runIt.R
#   NEW: K = 2 (Z = group 1, M = group 2 left empty), person_order = "id",
#        block_order = "fixed" (no extra RNG draws)
# The undirected edge sets must be identical(). Old and new graphs are also
# plotted side by side in network_K/figures/reproduce_06_runIt.pdf.
#
# 06_runIt.R calls sample(1:Npeople) while creating zlist; the NEW run makes
# the same draw so both samplers start from the same RNG state.
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

suppressPackageStartupMessages(library(igraph))
pdf(NULL)  # 06_runIt.R ends with a plot; send it nowhere

# ---- OLD code: only the function definitions from 04_network2.R ------------
# (its bottom half runs 100 builds with Sys.sleep, so it is not sourced whole)
old_env <- new.env()
for (ex in parse("04_network2.R")) {
  if (is.call(ex) && as.character(ex[[1]]) %in% c("<-", "=") &&
      is.call(ex[[3]]) && identical(ex[[3]][[1]], as.name("function"))) {
    eval(ex, envir = old_env)
  }
}
sys.source("06_set_Contacts.R", envir = old_env)

run_old <- function(zPois, mPois, seed) {
  e <- old_env
  e$Npeople <- length(zPois)
  e$zPois <- zPois
  e$mPois <- mPois
  e$verbose <- FALSE
  set.seed(seed)
  sys.source("06_runIt.R", envir = e)        # sets rho_boost = 10000 itself
  ed <- e$get_edges(e$zlist)
  ed <- ed[ed$from < ed$to, c("from", "to")]  # undirected, drop self-loops
  ed <- unique(ed[order(ed$from, ed$to), ])
  rownames(ed) <- NULL
  list(edges = ed, rho_boost = e$rho_boost, rho_baseline = e$rho_baseline)
}

# ---- NEW code -------------------------------------------------------------
source("network_K/00_people.R")
source("network_K/01_sampler.R")

run_new <- function(zPois, seed, rho_baseline, rho_boost) {
  N <- length(zPois)
  group  <- rep(1L, N)                   # everyone is Z
  target <- cbind(Z = zPois, M = 0L)     # no M ties (M not built in 06_runIt)
  net <- build_people(group, target, K = 2)
  set.seed(seed)
  invisible(sample(1:N))                 # mirror zlist creation in 06_runIt.R
  build_network(net, rho_baseline = rho_baseline, rho_boost = rho_boost,
                person_order = "id", block_order = "fixed")
  ed <- get_edges_K(net)[, c("from", "to")]
  list(edges = ed, net = net)
}

# ---- settings -------------------------------------------------------------
settings <- list(
  list(name = "regular 2",   N = 20,  deg = function(N) rep(2, N)),
  list(name = "regular 3",   N = 20,  deg = function(N) rep(3, N)),
  list(name = "Pois(1.5)",   N = 20,  deg = function(N) rpois(N, 1.5)),
  list(name = "{2,3,4}",     N = 21,  deg = function(N) sample(2:4, N, TRUE)),
  list(name = "regular 3",   N = 200, deg = function(N) rep(3, N)),
  list(name = "Pois(3)",     N = 200, deg = function(N) rpois(N, 3))
)
seeds <- c(12245, 12246, 1, 2, 3)

res <- list()
graphs <- list()
for (s in settings) for (seed in seeds) {
  set.seed(seed + 1000)                  # degree draws, separate from build
  zPois <- s$deg(s$N)
  mPois <- rep(1, s$N)

  old <- run_old(zPois, mPois, seed)
  new <- run_new(zPois, seed, old$rho_baseline, old$rho_boost)

  same <- identical(old$edges, new$edges)
  res[[length(res) + 1]] <- data.frame(
    setting = s$name, N = s$N, seed = seed,
    edges_old = nrow(old$edges), edges_new = nrow(new$edges),
    identical = same
  )
  graphs[[length(graphs) + 1]] <- list(
    title = sprintf("%s, N = %d, seed = %d", s$name, s$N, seed),
    N = s$N, old = old$edges, new = new$edges, same = same
  )
}
res <- do.call(rbind, res)
print(res, row.names = FALSE)

# ---- PLOTS: old vs new, side by side --------------------------------------
# Each graph gets its OWN layout, computed with the same layout seed. If the
# edge sets are identical the two pictures are identical; edges present in
# only one of the two graphs are drawn in red.
plot_compare <- function(gr, layout_seed = 123) {
  key <- function(e) paste(e$from, e$to)
  only_old <- !(key(gr$old) %in% key(gr$new))
  only_new <- !(key(gr$new) %in% key(gr$old))
  vsize <- if (gr$N > 50) 3 else 8
  draw <- function(e, only, label) {
    g <- graph_from_data_frame(e, directed = FALSE,
                               vertices = data.frame(name = seq_len(gr$N)))
    set.seed(layout_seed)
    plot(g, layout = layout_with_fr(g), vertex.size = vsize,
         vertex.label = if (gr$N > 50) NA else V(g)$name,
         vertex.label.cex = 0.7, vertex.color = "tomato",
         edge.color = ifelse(only, "red", "black"),
         edge.width = ifelse(only, 3, 1.5),
         main = sprintf("%s: %d edges", label, nrow(e)))
  }
  par(mfrow = c(1, 2), mar = c(0, 0, 3, 0), oma = c(0, 0, 2, 0))
  draw(gr$old, only_old, "OLD (06_runIt.R)")
  draw(gr$new, only_new, "NEW (network_K)")
  mtext(sprintf("%s  --  identical: %s", gr$title, gr$same),
        outer = TRUE, cex = 1.1, font = 2,
        col = if (gr$same) "black" else "red")
}

dev.off()  # close the pdf(NULL) device used while sourcing 06_runIt.R
dir.create("network_K/figures", showWarnings = FALSE)
pdf_file <- "network_K/figures/reproduce_06_runIt.pdf"
pdf(pdf_file, width = 12, height = 6.5)
for (gr in graphs) plot_compare(gr)
dev.off()
cat("\nOld vs new plots (one page per run):", pdf_file, "\n")

# in RStudio, also show the small ones on screen:
#   for (gr in graphs) if (gr$N <= 50) { plot_compare(gr); readline("next> ") }

stopifnot(all(res$identical))
cat("\nAll", nrow(res), "runs identical to 06_runIt.R\n")
