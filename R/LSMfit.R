LSMfit = function (X, ndim_z, penalty = NULL, C = NULL, starts = "default",
    tol = 0.001, silent = FALSE)
{
    if ((!is.null(penalty)) & (!is.null(C)))
        warning("you are combining the penalized and constraint approaches which is possible in principle, but may cause unexpected model behaviour.")
    if (is.null(penalty) & is.null(C)) {
        penalty = 1
        C = 0
    }
    if (is.null(penalty) & (!is.null(C))) {
        penalty = -1
        if (C <= 0)
            stop("C should larger than 0")
    }
    if ((!is.null(penalty)) & is.null(C))
        C = 0
    if (!is.matrix(X))
        stop("X should be a matrix")
    N = nrow(X)
    nit = nit0 = ncol(X)
    if (!all(apply(X, 2, min, na.rm = TRUE) == rep(0, nit)))
        stop("data should be coded so that the lowest score is 0 for each item")
    nc = apply(X, 2, max, na.rm = TRUE) + 1
    if (!all(nc == rep(2, nit)))
        GRM = TRUE
    else GRM = FALSE
    J = matrix(0, nit0, sum(nc - 1))
    for (i in 1:nit0) for (c in 1:(nc[i] - 1)) {
        if (i == 1)
            J[i, c] = 1
        if (i > 1)
            J[i, sum(nc[1:(i - 1)] - 1) + c] = 1
    }
    J0 = matrix(0, nit0, sum(nc - 1))
    for (i in 1:nit0) {
        if (i == 1)
            J0[i, 1] = 1
        if (i > 1)
            J0[i, sum(nc[1:(i - 1)] - 1) + 1] = 1
    }

    # LSMstartsML/LSMstarts must be called on the ORIGINAL (un-expanded) X:
    # they infer the number of items from ncol(X), so calling them after
    # the GRM expansion below (which turns X into a wider matrix of dummy
    # columns) makes them build w0 with the wrong number of rows, which
    # then breaks t(J) %*% w0 in run_once() for any polytomous item.
    # X_starts is kept aside, un-expanded, specifically for that purpose;
    # X itself is reassigned to the expanded version for the actual model
    # fitting below.
    X_starts = X

    # The GRM (polytomous) expansion of X only depends on the data, not on
    # the starting values, so it is done once, up front, rather than
    # inside the starting-value search logic below.
    if (GRM) {
        X2 = matrix(, N, sum(nc - 1))
        dummy0 = dummy1 = rep(0, max(nc - 1))
        for (p in 1:N) for (i in 1:nit) if (!is.na(X[p, i])) {
            dummy1 = dummy0[1:(nc[i] - 1)]
            if (X[p, i] > 0)
                dummy1[seq(1, X[p, i])] = 1
            if (i > 1)
                X2[p, (sum(nc[1:(i - 1)] - 1) + 1):(sum(nc[1:i] -
                  1))] = dummy1
            if (i == 1)
                X2[p, 1:(nc[i] - 1)] = dummy1
        }
        nit0 = ncol(X)
        nit = ncol(X2)
        X = X2
    }
    U = (!is.na(X)) * 1
    X[is.na(X)] = 0

    # Runs a single JML fit from a given starts0 list (theta0/b0/z0/w0, in
    # the format returned by LSMstarts()/LSMstartsML()) at a given
    # tolerance, and returns the fitted object, its log-likelihood, and
    # its results re-expressed as a starts0-format list so it can be fed
    # back in as starting values for a subsequent (e.g. stricter) fit.
    run_once = function(starts0, tol, silent) {
        z0 = c()
        w0 = c()
        for (s in 1:ndim_z) {
            z0 = cbind(z0, -1, starts0$z0[, s])
            w0 = cbind(w0, starts0$w0[, s], 1)
        }
        theta0 = cbind(1, starts0$theta0)
        b0 = cbind(starts0$b0, 1)
        if (ndim_z == 0) {
            z0 = cbind(-1, matrix(0, N))
            w0 = cbind(matrix(0, nit0), 1)
        }
        if (GRM)
            w0 = t(J) %*% w0
        if (C == 0)
            resLSM = (fitModel(theta0, b0, z0, w0, ndim_z, penalty,
                C, X, U, J, J0, N, nit, nit0, nc, tol = tol, silent = silent))
        if (C != 0)
            resLSM = (fitModel_C(theta0, b0, z0, w0, ndim_z, penalty,
                C, X, U, J, J0, N, nit, nit0, nc, tol = tol, silent = silent))
        if (ndim_z > 0) {
            z = resLSM$z[, seq(2, ndim_z * 2, 2)]
            w = resLSM$w[, seq(1, ndim_z * 2, 2)]
        }
        if (ndim_z == 0) {
            z = matrix(0, N)
            w = matrix(0, nit)
        }
        if (GRM)
            w = J0 %*% w
        as_starts = list(theta0 = matrix(resLSM$theta[, 2]), b0 = matrix(resLSM$b[,
            1]), z0 = as.matrix(z), w0 = as.matrix(w))
        list(resLSM = resLSM, z = z, w = w, as_starts = as_starts,
            logL = resLSM$logLik)
    }

    # Tries k random starting sets (each fit to a loose tolerance of 1)
    # and returns the as_starts-format result of whichever attains the
    # highest log-likelihood.
    search_random_starts = function(k, silent) {
        best_logL = -Inf
        best_starts = NULL
        for (s in 1:k) {
            cand0 = LSMstarts(X_starts, ndim_z, J, nc, random = TRUE, silent = TRUE)
            cand_fit = run_once(cand0, tol = 1, silent = TRUE)
            if (!silent)
                cat("random start", s, "of", k, "- log-likelihood:",
                  cand_fit$logL, "\n")
            if (cand_fit$logL > best_logL) {
                best_logL = cand_fit$logL
                best_starts = cand_fit$as_starts
            }
        }
        if (!silent)
            cat("\n")
        best_starts
    }

    # Evaluates expr (a call generating starting values, e.g. LSMstartsML(...))
    # and treats it as having "failed" if it raises the package's own
    # "Issues in fitting..." warning (its internal signal that the
    # underlying factor model could not be fit reliably) or any error.
    # Returns NULL on failure, so the caller can move on to the next
    # method in the cascade, instead of silently accepting the internal
    # single-random-start fallback that LSMstartsML/LSMstarts would
    # otherwise substitute in.
    attempt_starts = function(expr) {
        tryCatch({
            withCallingHandlers(
                expr,
                warning = function(w) {
                    if (grepl("Issues in fitting", conditionMessage(w))) {
                        stop("__starts_attempt_failed__")
                    }
                }
            )
        }, error = function(e) NULL)
    }

    t0 = Sys.time()

    if (is.list(starts)) {
        starts0 = starts
        fit = run_once(starts0, tol = tol, silent = silent)
    } else if (is.numeric(starts)) {
        if (length(starts) != 1 || starts < 1 || starts != round(starts))
            stop("starts should be a single positive integer (the number of random starting sets to try), 'default', 'ml', 'wls', 'mds', or a list of starting values")
        starts0 = search_random_starts(starts, silent)
        fit = run_once(starts0, tol = tol, silent = silent)
    } else if (identical(starts, "default") || is.null(starts)) {
        starts0 = attempt_starts(LSMstartsML(X_starts, ndim_z, J, nc, random = FALSE,
            silent = TRUE))
        if (is.null(starts0)) {
            if (!silent)
                cat("starts = \"ml\" did not succeed; switching to starts = \"wls\"\n")
            starts0 = attempt_starts(LSMstarts(X_starts, ndim_z, J, nc, random = FALSE,
                silent = TRUE))
        }
        if (is.null(starts0)) {
            if (!silent)
                cat("starts = \"wls\" did not succeed; switching to starts = 20 (20 random starting sets)\n")
            starts0 = search_random_starts(20, silent)
        }
        fit = run_once(starts0, tol = tol, silent = silent)
    } else if (identical(starts, "wls")) {
        starts0 = LSMstarts(X_starts, ndim_z, J, nc, random = FALSE, silent = silent)
        fit = run_once(starts0, tol = tol, silent = silent)
    } else if (identical(starts, "ml")) {
        starts0 = LSMstartsML(X_starts, ndim_z, J, nc, random = FALSE, silent = silent)
        fit = run_once(starts0, tol = tol, silent = silent)
    } else if (identical(starts, "mds")) {
        # Experimental: classical (metric) multidimensional unfolding
        # starting values. Not yet part of the "default" cascade -- try
        # it directly via starts="mds" for now.
        starts0 = LSMstartsMDS(X_starts, ndim_z, J, nc, silent = silent)
        fit = run_once(starts0, tol = tol, silent = silent)
    } else if (identical(starts, "random")) {
        stop("starts = \"random\" is no longer supported. Specify the number of random starting sets instead, e.g. starts = 10.")
    } else {
        stop("starts should be 'default', 'ml', 'wls', 'mds', a positive integer (number of random starts), or a list of starting values")
    }

    resLSM = fit$resLSM
    z = fit$z
    w = fit$w
    as_starts = fit$as_starts
    time = Sys.time() - t0
    if (silent == FALSE)
        cat("Time taken:", time, units(time), "\n")
    results = list(theta = matrix(resLSM$theta[, 2]), b = matrix(resLSM$b[,
        1]), z = as.matrix(z), w = as.matrix(w), logL = resLSM$logLik,
        internal = list(theta = resLSM$theta, b = resLSM$b, z = resLSM$z,
            w = resLSM$w, ndim_z = ndim_z, penalty = penalty,
            C = C, X = X, U = U, J = J, J0 = J0, N = N, nit = nit,
            nit0 = nit0, nc = nc, tol = tol), starts = starts0,
        as_starts = as_starts)
    class(results) <- "LSMfit"
    return(results)
}
