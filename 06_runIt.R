# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# CREATE POPULATIONS
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

zlist <- vector("list", Npeople)

for(i in sample(1:Npeople)) {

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
