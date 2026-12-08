
# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# CLASS AND METHODS
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

Person <- function() {
  x = list(
    "id" = c(),
    "type" = c(),
    "contactZ" = c(),
    "contactM" = c()
  )
  structure(x, class = "Person")
}

print.Person <- function(x, ...) {
  cat(paste0("<`Person` ", x$id, ": ",x$type ," >\n"))
  invisible(x)
}

setContact <- function(obj, type_to_add, id_to_add) {

  if(type_to_add == "Z") {
    return(unique(c(obj$contactZ, id_to_add)))
  }

  if(type_to_add == "M") {
    return(unique(c(obj$contactM, id_to_add)))
  }

}

current_connections = function(i, type = "Z") {
  if(type == "Z") return(c(zlist[[i]]$contactZ1, zlist[[i]]$contactZ2))
  if(type == "M") return(c(zlist[[i]]$contactM))
}


# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# CREATE POPULATIONS
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

# needs to be sufficiently large
Npeople <- 50

zlist <- vector("list", Npeople)
for(i in 1:Npeople) {
  zlist[[i]] = Person()
  zlist[[i]]$id = i
  zlist[[i]]$type = "Z"
}

zlist[[1]]

mlist <- vector("list", Npeople)
for(i in 1:Npeople) {
  mlist[[i]] = Person()
  mlist[[i]]$id = i
  mlist[[i]]$type = "M"
}

mlist[[1]]


# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# SET RHO
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

# this is the amount of connectivity
rho = 0.7

# a function of the contact matrix
# i think this roughly the number of networks that form
# and you then can get the average network size from this
N_nucleii = 4


# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# SET NUCLEI
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

# *************
# ==== z1 =====
# *************

# choose a nucleus, aka a seed
# this is totally random
# but the number of seeds is reflective of the
# average number of contacts summed ?? but this has some double counting
#
zlist[[1]]$contactZ <- setContact(zlist[[1]],
                                  type_to_add = "Z",
                                  id_to_add = c(2, 3))

zlist[[1]]$contactM <- setContact(zlist[[1]],
                                  type_to_add = "M",
                                  id_to_add = c(1))

zlist[[1]]$contactZ
zlist[[1]]$contactM


## finish the other pairs
## there is a better way to do this with pass by reference
zlist[[2]]$contactZ <- setContact(zlist[[2]],
                                  type_to_add = "Z",
                                  id_to_add = c(1))

zlist[[3]]$contactZ <- setContact(zlist[[3]],
                                  type_to_add = "Z",
                                  id_to_add = c(1))

mlist[[1]]$contactZ <- setContact(mlist[[1]],
                                  type_to_add = "Z",
                                  id_to_add = c(1))

zlist[[2]]$contactZ
zlist[[3]]$contactZ


# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# SAMPLE TO FIND THE REST
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

# *************
# ==== z2 =====
# *************

# now what happens when you go to 2
# sample from all numbers, with a higher probability
# of numbers you're connected to
# this higher probability is the degree of connectivity
# other rules: can't choose yourself, can't choose your other contact
set.seed(1234)

zIDs = 1:10 # all of them

## -- STEP 1 --
## then add current connections of people I'm connected to


rr <- which(zIDs %in% current_connections(zlist[[2]]$contactZ1))
zIDs[rr]
probs[rr] = probs[rr] + rho
probs

## -- STEP 2 --
## then remove self
rho_baseline = 0.1
self_id = 2
zIDs <- zIDs[zIDs != self_id]
probs <- rep(rho_baseline, times = length(zIDs))

## -- STEP 3 --
## then remove any of my current connections


## -- STEP 4 --
## if any are left, sample these

