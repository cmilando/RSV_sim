# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# Creating cliques within networks
#
# TODO: I dont think I'm capping the search by nZ yet
#       Right because look at 8. so it needs to take those out as well.
#
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

library(igraph)

# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# CLASS AND METHODS
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

print.Person <- function(x, ...) {
  cat(paste0("<`Person` ", x$id, ": ",x$type ," \n"))
  cat(paste0("  `Z contacts`: ", x$contactZ," \n"))
  cat(paste0("  `M contacts`: ", x$contactM,">\n"))
  invisible(x)
}

setContact <- function(obj, xlist, type_to_add, id_to_add) {

  stopifnot(
    length(id_to_add) == 1,
    "Person" %in% class(obj),
    type_to_add %in% c('Z', 'M')
  )

  # Add forward direction
  if(type_to_add == "Z") {
    obj$contactZ <- unique(c(obj$contactZ, id_to_add))
  }

  if(type_to_add == "M") {
    obj$contactM <- unique(c(obj$contactM, id_to_add))
  }

  # add reverse
  obj2 = xlist[[id_to_add]]

  if(obj$type == 'Z') {
    obj2$contactZ <- unique(c(obj2$contactZ, obj$id))
  }

  if(obj$type == 'M') {
    obj2$contactM <- unique(c(obj2$contactM, obj$id))
  }

  #
  invisible(NULL)

}

# recursive function to find all connections of those I am connected to
# does it matter how close the connection is? lets see, lets start with no
current_z_connections = function(obj, xlist, curr_list = c()) {

  # cat("< obj :", obj$id, ",", curr_list, " >\n")

  for(zi in 1:length(obj$contactZ)) {

    rr <- obj$contactZ[zi]

    if(!(rr %in% curr_list)) {

      curr_list = c(curr_list, rr)

      curr_list = current_z_connections(xlist[[rr]],
                                        xlist, curr_list)

    }

  }

  return(curr_list)

}

current_z_wrap = function(obj, xlist, curr_list = c()) {

  if(is.null(obj$contactZ)) return(NULL)

  curr_list = current_z_connections(obj, zlist)

  # removes self
  rr <- which(curr_list != obj$id)
  curr_list <- curr_list[rr]

  # remove current contacts
  rr <- which(!(curr_list %in% obj$contactZ))
  curr_list <- curr_list[rr]

  return(curr_list)

}

# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# GRAPH the network
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////


plot_graph <- function() {

  # Extract edges from zlist
  edges <- do.call(rbind, lapply(zlist, function(x) {

    if (length(x$contactZ) == 0) return(NULL)

    data.frame(
      from = x$id,
      to = x$contactZ
    )

  }))

  # Create graph
  g <- graph_from_data_frame(
    edges,
    directed = FALSE,
    vertices = data.frame(
      name = sapply(zlist, function(x) x$id)
    )
  )

  # simplify
  g <- simplify(g, remove.multiple = TRUE, remove.loops = TRUE)

  # Plot
  lay <- layout_with_graphopt(
    g,
    niter = 1000,
    charge = 0.4,        # Increase repulsion (default 0.001)
    spring.length = 10,   # Increase preferred edge length
    spring.constant = 1
  )

  plot(
    g,
    lay = lay,
    vertex.size = 12,
    vertex.label = V(g)$name,
    vertex.label.cex = 0.7,
    vertex.color = "tomato",
    edge.color = "black",
    edge.width = 5,
    layout = layout_with_fr(g)
  )
}

# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# CREATE POPULATIONS
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

# needs to be sufficiently large
Npeople <- 10

# this is sortof of wherethe contact matrix comes in
# zPois <- sample(c(2, 3), size = Npeople, replace = T)
zPois = rep(2, times = Npeople)
# mPois <- sample(c(1, 2), size = Npeople, replace = T)
mPois = rep(1, times = Npeople)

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

# this is the amount of connectivity
rho_boost = 10000

# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# SAMPLE CONTACTS
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

# sampling happens
set.seed(12223)

for(zi in 1:length(zlist)) {

  # ******
  # zi = 1
  # ******
  cat("*********\n")
  cat("ID: ", zi, "\n")


  this_obj = zlist[[zi]]

  #
  if(this_obj$nZ - length(this_obj$contactZ) == 0) {
    cat("already full -- next!\n")
    next
  }

  # now what happens when you go to 2
  # sample from all numbers, with a higher probability
  # of numbers you're connected to
  # this higher probability is the degree of connectivity
  # other rules: can't choose yourself, can't choose your other contact

  zIDs = 1:Npeople # all of them
  probs <- rep(rho_baseline, times = length(zIDs))
  probs

  ## -- STEP 1 --
  ## then remove self
  remX = which(zIDs == this_obj$id)
  zIDs <- zIDs[-remX]
  probs <- probs[-remX]
  zIDs
  probs

  ## -- STEP 2 --
  ## then add current connections of people I'm connected to
  ## need to update this to be recursive
  ## then remove any of my current connections
  # so you who are you current connected to
  zlist[[this_obj$id]]$contactZ

  if(!is.null(zlist[[this_obj$id]]$contactZ)) {
    cat("updating some probabilities\n")
    #
    # and who to really elevate
    current_z_wrap(zlist[[this_obj$id]], "Z")
    rr <- which(zIDs %in% current_z_wrap(zlist[[this_obj$id]], "Z"))
    rr
    probs[rr] <- probs[rr] + rho_boost
    probs

    # and who to remove
    remX = which(zIDs %in% zlist[[this_obj$id]]$contactZ)
    zIDs <- zIDs[-remX]
    probs <- probs[-remX]
    zIDs
    probs

  }

  ## -- STEP 3 --
  ## remove anyone who is "full"
  to_remove = c()
  for(xi in 1:length(zlist)) {
    if(length(zlist[[xi]]$contactZ) == zlist[[xi]]$nZ) {
      to_remove = c(to_remove, xi)
    }
  }
  if(length(to_remove) > 0) {
    cat("removing some who are full\n")
    remX = which(zIDs %in% to_remove)
    zIDs <- zIDs[-remX]
    probs <- probs[-remX]
    zIDs
    probs
  }

  ## -- STEP 4 --
  ## if any are left, sample these
  # now loop through, each person should have
  # 2+- Z contacts
  # and 1+- M contacts
  # continue = TRUE
  # sample_iter = 1
  # while(continue) {
  #
  #   cat("Sample Iter:", sample_iter, "\n")
  #
  #   # sample
  #   to_add <- sample(zIDs, size = this_obj$nZ, prob = probs)
  #
  #   # are any of these full?
  #   ok_to_add = rep(TRUE, times = length(to_add))
  #   for(sampleZi in 1:length(to_add)) {
  #     check_obj = zlist[[to_add[sampleZi]]]
  #     if(length(check_obj$contactZ) >= check_obj$nZ) {
  #       ok_to_add[sampleZi] = FALSE
  #     }
  #   }
  #   if(all(ok_to_add) == TRUE) {
  #     continue = FALSE
  #   } else {
  #     sample_iter = sample_iter + 1
  #   }
  # }

  zIDs

  if(length(zIDs) > 0) {

    cat("Sampling...\n")

    if(length(zIDs) <=  (this_obj$nZ - length(this_obj$contactZ))) {
      cat("one possible choice\n")
      to_add <- zIDs

    } else {
      cat("many choices\n")

      to_add <- sample(zIDs,
                       size = this_obj$nZ - length(this_obj$contactZ),
                       prob = probs)
    }

    cat(to_add, "\n")

    for(tt in 1:length(to_add)) {
      cat(zi, "-", to_add[tt], "\n")
      setContact(this_obj, zlist, type_to_add = "Z", id_to_add = to_add[tt])
    }

  }

  # plot
  # plot_graph()

}

plot_graph()
