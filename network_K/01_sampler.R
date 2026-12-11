# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# K-GROUP CLUSTERED CONTACT SAMPLER
#
# Generalizes 06_set_Contacts.R (Z/M) to K groups. Every safety check of the
# Z/M version is kept:
#
#   Z/M check                         K-group equivalent
#   CHECK 1 full -> return            all(remaining[i, ] <= 0) -> return
#   remove self                       setdiff(..., c(i, ...))
#   remove current contacts           setdiff(..., contacts[[h]])
#   remove full people                remaining[cand, g] > 0
#   [-remX] with empty remX           not needed (logical filtering)
#   no candidates -> NULL, no recurse n_added == 0 -> no recursion
#   candidates <= slots -> take all   same branch
#   sample()                          sample.int() (single-number trap)
#   unique() in setContact            kept
#
# The recursion of the original (set_contacts(yi) for each contact) is run
# with an explicit stack so large populations do not overflow R's stack. The
# visiting order is exactly the same as the recursive version.
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

# add an undirected tie i -- j and update open slots
setContact <- function(net, i, j) {
  stopifnot(length(i) == 1, length(j) == 1, i != j)
  pi_ <- net$people[[i]]
  pj_ <- net$people[[j]]
  gi <- pi_$group
  gj <- pj_$group

  if (j %in% pi_$contacts[[gj]]) return(invisible(FALSE))  # already a contact

  pi_$contacts[[gj]] <- unique(c(pi_$contacts[[gj]], j))
  pj_$contacts[[gi]] <- unique(c(pj_$contacts[[gi]], i))

  net$remaining[i, gj] <- net$remaining[i, gj] - 1
  net$remaining[j, gi] <- net$remaining[j, gi] - 1
  invisible(TRUE)
}

# rho_boost may be a scalar or a K x K matrix (row = my group, col = block h)
as_boost_matrix <- function(rho_boost, K) {
  if (length(rho_boost) == 1) return(matrix(rho_boost, K, K))
  stopifnot(is.matrix(rho_boost), all(dim(rho_boost) == K))
  rho_boost
}

# -----------------------------------------------------------------------------
# fill person i's open slots (one pass over the K blocks).
# returns the number of ties added (0 means: do not recurse)
#
#   freeze_nn   = TRUE : neighbor-of-neighbor counts are computed once, before
#                        the block loop (contacts added in earlier blocks of
#                        this call do not feed the boost of later blocks)
#   block_order = "random" : blocks in random order (uses the RNG)
#                 "fixed"  : 1..K (no RNG; needed to reproduce 06_runIt.R)
# -----------------------------------------------------------------------------
fill_person <- function(net, i, rho_baseline, rho_boost,
                        block_order = c("random", "fixed"),
                        freeze_nn = TRUE, verbose = FALSE) {
  block_order <- match.arg(block_order)
  p <- net$people[[i]]
  g <- p$group
  K <- net$K

  # CHECK 1 -- already full in every group
  if (all(net$remaining[i, ] <= 0)) {
    if (verbose) cat("already full -- next!\n")
    return(0L)
  }

  nn_of <- function() {
    my_contacts <- unlist(p$contacts)
    if (is.null(my_contacts)) return(NULL)
    unlist(lapply(my_contacts, function(j) unlist(net$people[[j]]$contacts)))
  }
  if (freeze_nn) nn <- nn_of()

  blocks <- if (block_order == "random") sample.int(K) else seq_len(K)
  n_added <- 0L

  for (h in blocks) {

    need <- net$remaining[i, h]
    if (need <= 0) next

    ## STEPS 1-2: group-h candidates, not me, not already my contact
    cand <- setdiff(net$ids_in_group[[h]], c(i, p$contacts[[h]]))

    ## (layers) not already my contact in another setting layer
    if (!is.null(net$exclude)) cand <- setdiff(cand, net$exclude[[i]])

    ## (venues) only people in my venue (household, school, workplace);
    ## no venue (NA) means no candidates
    if (!is.null(net$venue)) {
      v <- net$venue[i]
      cand <- if (is.na(v)) integer(0) else cand[which(net$venue[cand] == v)]
    }

    ## STEP 3: drop anyone with no room left toward my group
    cand <- cand[net$remaining[cand, g] > 0]

    if (length(cand) == 0) next

    ## weights: baseline + boost per shared contact
    w <- rep(rho_baseline, length(cand))
    if (!freeze_nn) nn <- nn_of()
    if (!is.null(nn)) {
      if (verbose) cat("updating neighbor-of-neighbor probabilities\n")
      w <- w + rho_boost[g, h] * as.integer(table(factor(nn, levels = cand)))
    }

    ## STEP 4: sample
    if (length(cand) <= need) {
      if (verbose) cat("one possible choice\n")
      to_add <- cand
    } else {
      if (verbose) cat("many choices\n")
      to_add <- cand[sample.int(length(cand), size = need, prob = w)]
    }

    if (verbose) cat(i, "-", to_add, "\n")
    for (j in to_add) setContact(net, i, j)
    n_added <- n_added + length(to_add)
  }

  n_added
}

# -----------------------------------------------------------------------------
# set_contacts(i): fill i, then (only if something was added) visit each of
# i's contacts, depth first. Same order as the recursive original.
# -----------------------------------------------------------------------------
set_contacts <- function(net, i, ...) {

  if (fill_person(net, i, ...) == 0) return(invisible(NULL))

  # stack of frames; each frame = contacts still to visit for one person
  stack_ids <- list(unlist(net$people[[i]]$contacts))
  stack_pos <- 1L

  while (length(stack_ids) > 0) {
    top <- length(stack_ids)
    if (stack_pos[top] > length(stack_ids[[top]])) {
      stack_ids[[top]] <- NULL
      stack_pos <- stack_pos[-top]
      next
    }
    yi <- stack_ids[[top]][stack_pos[top]]
    stack_pos[top] <- stack_pos[top] + 1L

    if (fill_person(net, yi, ...) > 0) {
      stack_ids[[top + 1]] <- unlist(net$people[[yi]]$contacts)
      stack_pos[top + 1] <- 1L
    }
  }
  invisible(NULL)
}

# -----------------------------------------------------------------------------
# build the whole network
#   person_order = "random" : outer loop in random order (less order bias)
#                  "id"     : 1..N (as in 06_runIt.R)
# -----------------------------------------------------------------------------
build_network <- function(net, rho_baseline = 1, rho_boost = 0,
                          person_order = c("random", "id"),
                          block_order = c("random", "fixed"),
                          freeze_nn = TRUE, verbose = FALSE) {
  person_order <- match.arg(person_order)
  block_order  <- match.arg(block_order)
  rho_boost    <- as_boost_matrix(rho_boost, net$K)

  ids <- if (person_order == "random") sample.int(net$N) else seq_len(net$N)
  for (i in ids) {
    if (verbose) cat("*********\nID: ", i, "\n")
    set_contacts(net, i, rho_baseline = rho_baseline, rho_boost = rho_boost,
                 block_order = block_order, freeze_nn = freeze_nn,
                 verbose = verbose)
  }
  invisible(net)
}

# undirected edge list (i < j) with groups
get_edges_K <- function(net) {
  from <- integer(0); to <- integer(0)
  for (p in net$people) {
    js <- unlist(p$contacts)
    js <- js[js > p$id]
    from <- c(from, rep(p$id, length(js)))
    to   <- c(to, js)
  }
  e <- data.frame(from = from, to = to)
  e <- e[order(e$from, e$to), , drop = FALSE]
  rownames(e) <- NULL
  e$g_from <- net$group[e$from]
  e$g_to   <- net$group[e$to]
  e
}
