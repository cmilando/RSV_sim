# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# Creating cliques within networks
#
# TODO: do you need to change the loop order to also be a chain?
#
#
# Observations:
#   -- so far it just seems like the 2 is working, not 3
#
# Next Steps:
#   -- Getting M and Z in the picture
#   -- generalize to multiple age groups
#   -- structural uncertainy analysis
#   -- Jan 12 soceity for decision-making abstract -- https://smdm.org/annual-meeting/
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

get_edges <- function(xlist) {
  # Extract edges from zlist
  edges <- do.call(rbind, lapply(xlist, function(x) {

    if (length(x$contactZ) == 0) {
      data.frame(
        from = x$id,
        to = x$id
      )
    } else {
      data.frame(
        from = x$id,
        to = x$contactZ
      )
    }



  }))
  return(edges)
}

plot_graph <- function(edges) {

  # Create graph
  g <- graph_from_data_frame(
    edges,
    directed = FALSE
    # vertices = data.frame(
    #   name = sapply(xlist, function(x) x$id)
    # )
  )

  # simplify
  g <- simplify(g, remove.multiple = TRUE, remove.loops = TRUE)

  # Plot
  # lay <- layout_with_graphopt(
  #   g,
  #   niter = 1000,
  #   charge = 0.4,        # Increase repulsion (default 0.001)
  #   spring.length = 10,   # Increase preferred edge length
  #   spring.constant = 1
  # )

  # rglplot(g)

  plot(
    g,
    #lay = lay,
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
# POPULATION PARAMS
#
# good results right now for 10 - 2 - 12245
# good results right now for 12 - 3 - 12245
# -----> plotting the graph changes it because it has a seed that shifts things
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

# needs to be sufficiently large
Npeople <- 12

# this is sortof of wherethe contact matrix comes in

# zPois <- sample(c(2, 3), size = Npeople, replace = T)
zPois = rep(3, times = Npeople)
# zPois = c(3, 3, rep(2, times = Npeople - 2))
# zPois <- sample(c(2, 3), size = Npeople, replace = T)

# mPois <- sample(c(1, 2), size = Npeople, replace = T)
mPois = rep(1, times = Npeople)

# sampling happens
set.seed(12245)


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

# this is the amount of connectivity
rho_boost = 10000

# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# SAMPLE CONTACTS
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////


set_contacts <- function(zi) {

  # ******
  # zi = 1
  # ******

  this_obj = zlist[[zi]]

  #
  if(this_obj$nZ - length(this_obj$contactZ) == 0) {
    cat("already full -- next!\n")
    return(NULL)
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
    remX
    zIDs <- zIDs[-remX]
    probs <- probs[-remX]
    zIDs
    probs
    cbind(zIDs, probs)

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
  to_remove

  if(length(to_remove) > 0) {
    cat("removing some who are full\n")
    remX = which(zIDs %in% to_remove)
    remX
    zIDs <- zIDs[-remX]
    probs <- probs[-remX]
    zIDs
    probs
    cbind(zIDs, probs)
  }

  ## -- STEP 4 --
  zIDs

  if(length(zIDs) > 0) {

    cat("Sampling...\n")

    if(length(zIDs) <=  (this_obj$nZ - length(this_obj$contactZ))) {

      cat("one possible choice\n")
      to_add <- zIDs

    } else {
      cat("many choices\n")

      sz = this_obj$nZ - length(this_obj$contactZ)

      to_add <- sample(zIDs, size = sz, prob = probs)

    }

    cat(to_add, "\n")

    for(tt in 1:length(to_add)) {
      cat(zi, "-", to_add[tt], "\n")
      setContact(this_obj, zlist, type_to_add = "Z", id_to_add = to_add[tt])
    }

  }

  ## then call again on each contact you have
  for(yi in this_obj$contactZ) {
    set_contacts(yi)
  }
}

for(zi in 1:length(zlist)) {

  cat("*********\n")
  cat("ID: ", zi, "\n")

  set_contacts(zi)

}

# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# PLOT
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

# Initialize layout (run once)
g0 <- graph_from_data_frame(get_edges(zlist), directed = FALSE)
g0 <- simplify(g0, remove.multiple = TRUE, remove.loops = TRUE)

set.seed(123)
graph_layout <- layout_with_fr(g0, niter = 1000)

# Save vertex IDs alongside coordinates
rownames(graph_layout) <- V(g0)$name


plot_graph <- function(edges, graph_layout) {

  g <- graph_from_data_frame(edges, directed = FALSE)
  g <- simplify(g, remove.multiple = TRUE, remove.loops = TRUE)

  # Match existing coordinates to vertex IDs
  lay <- graph_layout[V(g)$name, , drop = FALSE]

  plot(
    g,
    layout = lay,
    vertex.size = 12,
    vertex.label = V(g)$name,
    vertex.label.cex = 0.7,
    vertex.color = "tomato",
    edge.color = "black",
    edge.width = 5
  )
}

plot_graph(get_edges(zlist), graph_layout)
