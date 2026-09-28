LSMdist = function(object, type = c("person-item", "person-person", "item-item", "all")) {
  type = match.arg(type)

  if (!inherits(object, "LSMfit"))
    stop("object should be an object of class LSMfit, as returned by LSMfit()")

  z = as.matrix(object$z)
  w = as.matrix(object$w)

  # Euclidean distance between every row of A and every row of B, computed
  # via ||a-b||^2 = ||a||^2 + ||b||^2 - 2*a.b (vectorized, no explicit
  # double loop). Kept as a separate function per distance type, rather
  # than combining z and w into one matrix and calling stats::dist() on
  # it, because that would also materialize the N x N person-person
  # block even when only the (typically much smaller) N x nit
  # person-item distances are wanted.
  cross_dist = function(A, B) {
    sq_A = rowSums(A^2)
    sq_B = rowSums(B^2)
    D2 = outer(sq_A, sq_B, "+") - 2 * A %*% t(B)
    sqrt(pmax(D2, 0))  # guard against tiny negative values from rounding
  }

  person_item   = function() cross_dist(z, w)
  person_person = function() as.matrix(stats::dist(z, method = "euclidean"))
  item_item     = function() as.matrix(stats::dist(w, method = "euclidean"))

  if (type == "person-item")   return(person_item())
  if (type == "person-person") return(person_person())
  if (type == "item-item")     return(item_item())
  if (type == "all")
    return(list(person_item = person_item(), person_person = person_person(),
                item_item = item_item()))
}
