# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# Creating cliques within networks
#
#
# Observations:
#   -- seems like if its a regular number, clusters form. otherwise its a network
#   -- would be good to test that this actually represents the contact matrix
#      that you put in
#
# Next Steps:
#   -- generalize to multiple age groups
#   -- structural uncertainy analysis
#   -- Jan 12 soceity for decision-making abstract
#
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

library(igraph)
library(ggplot2)

source("06_set_Contacts.R")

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
  )

  # simplify
  g <- simplify(g, remove.multiple = TRUE, remove.loops = TRUE)

  plot(
    g,
    #lay = lay,
    # vertex.size = 12,
    vertex.size = 5,
    # vertex.label = V(g)$name,
    vertex.label = NA,
    # vertex.label.cex = 0.7,
    vertex.color = "tomato",
    edge.color = "black",
    # edge.width = 5,
    edge.width = 2,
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
Npeople <- 20

# this is sortof of wherethe contact matrix comses in

# zPois <- sample(c(2, 3), size = Npeople, replace = T)
# zPois = rep(3, times = Npeople)
zPois = rpois(Npeople, 1.5)
# zPois = c(3, 3, 3, rep(3, times = Npeople - 3))
# zPois <- sample(c(2, 3,4), size = Npeople, replace = T)
ggplot(data.frame(zPois)) + geom_histogram(aes(x = factor(zPois)),
                                           stat = 'count')

# *****************
# AND THE NUMBER OF CLIQUES IS NOW
# only if its regular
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
  Sys.sleep(2)
}


