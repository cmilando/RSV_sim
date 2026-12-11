# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# Creating cliques within networks
#
#
# Observations:
#   -- seems like if its a regular number, clusters form. otherwise its a network
#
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

    # *** TO INCREASE THE FREQUENCY I THINK YOU HAVE TO ADJUST THIS ***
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
# good results right now for 20 - 3 - 12245
# and good results for 21 - 3, 4, 3 - 12246
# -----> this is the behavior that i want every time. why doesn't it **left off here
# -----> i think because the more connections you have with it, the stronger the number should be
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

# needs to be sufficiently large
Npeople <- 27

# this is sortof of wherethe contact matrix comses in

# zPois <- sample(c(2, 3), size = Npeople, replace = T)
zPois = rep(10, times = Npeople)
#zPois = rpois(Npeople, 10) + 1
# zPois = c(3, 3, 3, rep(3, times = Npeople - 3))
# zPois <- sample(c(2, 3,4), size = Npeople, replace = T)
zPois

# *****************
# AND THE NUMBER OF CLIQUES IS NOW
Npeople / (mean(zPois) + 1)
# *****************

# mPois <- sample(c(1, 2), size = Npeople, replace = T)
mPois = rep(1, times = Npeople)

# sampling happens
set.seed(12245)

# print out statements?
verbose = FALSE

# run it
for(runi in 1:100) {
  source("06_runIt.R")
  Sys.sleep(1)
}


