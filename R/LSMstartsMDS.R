LSMstartsMDS = function(X, ndim_z, J, nc, silent = TRUE) {
  N = nrow(X)
  nit0 = ncol(X)

  logit    = function(p) log(p / (1 - p))
  invlogit = function(x) 1 / (1 + exp(-x))

  if (!all(nc == 2)) {
    X2 = matrix(, N, sum(nc - 1))
    dummy0 = rep(0, max(nc - 1))
    for (p in 1:N) for (i in 1:nit0) if (!is.na(X[p, i])) {
      dummy1 = dummy0[1:(nc[i] - 1)]
      if (X[p, i] > 0) dummy1[seq(1, X[p, i])] = 1
      if (i > 1) X2[p, (sum(nc[1:(i - 1)] - 1) + 1):(sum(nc[1:i] - 1))] = dummy1
      if (i == 1) X2[p, 1:(nc[i] - 1)] = dummy1
    }
  } else {
    X2 = X
  }
  nit = ncol(X2)

  eps = 0.25
  p_row = (rowMeans(X2, na.rm = TRUE) * nit + eps) / (nit + 2 * eps)
  p_col = (colMeans(X2, na.rm = TRUE) * N   + eps) / (N   + 2 * eps)
  p_all = (mean(X2, na.rm = TRUE) * N * nit + eps) / (N * nit + 2 * eps)

  mu = logit(p_all)
  theta0_full = logit(p_row) - mu
  b0_full     = logit(p_col) - mu

  fitted = invlogit(mu + outer(theta0_full, b0_full, "+"))

  R = (X2 - fitted) / (fitted * (1 - fitted))
  R = pmin(pmax(R, -3), 3)
  R[is.na(R)] = 0

  A = -0.5 * R^2
  B = A - matrix(rowMeans(A), N, nit) - matrix(colMeans(A), N, nit, byrow = TRUE) + mean(A)

  sv = svd(B, nu = ndim_z, nv = ndim_z)
  sqrt_d = sqrt(sv$d[1:ndim_z])
  z0 = sv$u %*% diag(sqrt_d, ndim_z, ndim_z)
  w0_full = sv$v %*% diag(sqrt_d, ndim_z, ndim_z)


  w0 = matrix(, nit0, ndim_z)
  for (i in 1:nit0) {
    cols = which(J[i, ] == 1)
    w0[i, ] = colMeans(w0_full[cols, , drop = FALSE])
  }

  if (ndim_z > 1) {
    rot = LSMrotate(z0, w0, method = "echelon")
    z0 = rot$zt
    w0 = rot$wt
  }

  dist = 0
  for (s in 1:ndim_z) dist = dist + kronecker(matrix(z0[, s]), t(matrix(w0[, s])), FUN = "-")^2
  b0 = matrix(b0_full + apply(sqrt(dist), 2, mean) %*% J)

  list(theta0 = matrix(theta0_full), b0 = b0, z0 = z0, w0 = w0)
}
