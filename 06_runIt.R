# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# CREATE POPULATIONS
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

zlist <- vector("list", Npeople)
for(i in 1:Npeople) {

  obj = new.env()
  structure(obj, class = "Person")

  obj$id = i
  obj$type = "Z"
  obj$nZ = zPois[i]  # number of Z contacts for this person
  obj$nM = mPois[i]  # number of M contacts for this person
  obj$contactZ = c()
  obj$contactM = c()

  zlist[[i]] = obj
}

zlist[[1]]$nZ


mlist <- vector("list", Npeople)

for(i in 1:Npeople) {

  obj = new.env()
  structure(obj, class = "Person")

  obj$id = i
  obj$type = "M"
  obj$nZ = zPois[i]  # number of Z contacts for this person
  obj$nM = mPois[i]  # number of M contacts for this person
  obj$contactZ = c()
  obj$contactM = c()

  mlist[[i]] = obj
}

mlist[[1]]


# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# SET RHO
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

# baseline
rho_baseline = 1

# this is the amount of connectivity -- PER CONNECTION
rho_boost = 10000

# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# SAMPLE CONTACTS
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

zIDs_baseline = 1:Npeople # all of them
probs_baseline <- rep(rho_baseline, times = Npeople)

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

    # THIS NEEDS TO BE DIFFERENTIAL
    # or a frequency table or something
    # and who to really elevate
    current_z_wrap(zlist[[this_obj$id]], "Z")
    rr <- which(zIDs %in% current_z_wrap(zlist[[this_obj$id]], "Z"))
    probs[rr] <- probs[rr] + rho_boost

    if(verbose) cat("removing 1st-neighbor probabilities\n")
    # and who to remove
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

for(zi in 1:length(zlist)) {

  if(verbose) cat("*********\n")
  if(verbose) cat("ID: ", zi, "\n")

  set_contacts(zi)

}

# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# PLOT
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

plot_graph(get_edges(zlist))
