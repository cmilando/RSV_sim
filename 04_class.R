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
