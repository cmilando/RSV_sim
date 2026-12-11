set_contacts <- function(zi) {

  # ******
  # zi = 1
  # ******

  this_obj = zlist[[zi]]

  # CHECK 1 -- this object has no current connections
  if(this_obj$nZ - length(this_obj$contactZ) == 0) {
    if(verbose) cat("already full -- next!\n")
    return(NULL)
  }

  # now what happens when you go to 2
  # sample from all numbers, with a higher probability
  # of numbers you're connected to
  # this higher probability is the degree of connectivity
  # other rules: can't choose yourself, can't choose your other contact
  zIDs = zIDs_baseline
  probs = probs_baseline

  ## -- STEP 1 --
  ## then remove self
  remX = which(zIDs == this_obj$id)
  zIDs <- zIDs[-remX]
  probs <- probs[-remX]

  ## -- STEP 2 --
  ## then add current connections of people I'm connected to
  ## need to update this to be recursive
  ## then remove any of my current connections
  # so you who are you current connected to
  if(!is.null(zlist[[this_obj$id]]$contactZ)) {

    if(verbose) cat("updating neighbor-of-neighbor probabilities\n")

    # updated tp be DIFFERENTIAL
    # everyone my contacts are connected to (one entry per shared contact)
    nn <- unlist(lapply(this_obj$contactZ, function(j) zlist[[j]]$contactZ))

    # how many of my contacts each person shares with me
    shared <- table(nn)   # names = ids (as character), values = shared count

    # checking the vectorized version
    probs_vec <- probs + rho_boost * as.integer(table(factor(nn, levels = zIDs)))

    # find those people in the current candidate list
    for(si in 1:length(shared)) {
      rr = which(zIDs == names(shared)[si])
      rv = as.integer(shared[si])
      probs[rr] <- probs[rr] + rho_boost * rv
    }

    # make sure they are the same
    stopifnot(isTRUE(all.equal(probs, probs_vec)))

    # and who to remove
    if(verbose) cat("removing 1st-neighbor probabilities\n")
    remX = which(zIDs %in% zlist[[this_obj$id]]$contactZ)
    zIDs <- zIDs[-remX]
    probs <- probs[-remX]

  }

  ## -- STEP 3 --
  ## remove anyone who is "full"
  to_remove = c()
  for(xi in 1:length(zlist)) {
    if(length(zlist[[xi]]$contactZ) == zlist[[xi]]$nZ) {
      to_remove = c(to_remove, xi)
    }
  }
  # intersect with current list
  to_remove <- intersect(zIDs, to_remove)

  if(length(to_remove) > 0) {
    if(verbose) cat("removing some who are full\n")
    remX = which(zIDs %in% to_remove)
    zIDs <- zIDs[-remX]
    probs <- probs[-remX]
  }

  ## -- STEP 4 --
  if(length(zIDs) > 0) {

    if(verbose) cat("Sampling...\n")

    if(length(zIDs) <=  (this_obj$nZ - length(this_obj$contactZ))) {

      if(verbose)  cat("one possible choice\n")
      to_add <- zIDs

    } else {
      if(verbose) cat("many choices\n")

      sz = this_obj$nZ - length(this_obj$contactZ)

      to_add <- sample(zIDs, size = sz, prob = probs)

    }

    if(verbose) cat(to_add, "\n")

    for(tt in 1:length(to_add)) {
      if(verbose) cat(zi, "-", to_add[tt], "\n")
      setContact(this_obj, zlist, type_to_add = "Z", id_to_add = to_add[tt])
    }

  } else {
    return(NULL)
  }

  ## then call again on each contact you have
  for(yi in this_obj$contactZ) {
    set_contacts(yi)
  }
}
