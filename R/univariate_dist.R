#' Method for obtaining the expectation of `f` with respect to a
#' `univariate_dist` object `x`.
#' 
#' Assumes the support is a contiguous interval that has operations
#' for retrieving the lower and upper bounds.
#'
#' For a continuous distribution the integral is computed piece by piece
#' between quantiles from \code{\link{inv_cdf}}, so its accuracy does not depend
#' on where the distribution sits or on its units. A mixture is integrated one
#' component at a time. If \code{x} has no \code{inv_cdf} method, the whole
#' support is integrated at once, and a warning is raised when the density does
#' not integrate to 1, because the expectation is then unreliable.
#'
#' @param x The distribution object.
#' @param g The function to take the expectation of.
#' @param ... Additional arguments to pass into `g`.
#' @param control An (optional) list of control parameters for `integrate` or
#'               `expectation_data` (if `x` is not continuous). For `integrate`,
#'               `rel.tol` and `abs.tol` both default to 1e-4, so lower
#'               `abs.tol` when the expectation itself is that small, such as
#'               the probability of a rare event.
#' @return The expected value (numeric scalar). If \code{compute_stats = TRUE},
#'   an \code{integrate()} result whose value, error bound and number of
#'   subdivisions are totals over the pieces.
#' @examples
#' x <- normal(3, 4)
#' # E[X] for Normal(3, 4) is 3
#' expectation(x, function(t) t)
#'
#' # E[X^2] for Exp(1) is 2
#' expectation(exponential(1), function(t) t^2)
#' @importFrom stats integrate density
#' @importFrom utils modifyList
#' @export
expectation.univariate_dist <- function(x, g, ..., control = list()) {

    if (!("continuous_dist" %in% class(x))) {
        return(expectation.dist(x, g, ..., control = control))
    }

    defaults <- formals(integrate)
    defaults$compute_stats <- FALSE
    defaults$rel.tol <- 1e-4
    defaults$abs.tol <- defaults$rel.tol
    control <- modifyList(defaults, control)

    res <- integrate_dist(x, function(t) g(t, ...), control)

    if (control$compute_stats) {
        return(res)
    } else {
        return(res$value)
    }
}

# Expectation of h(X) for the continuous distribution `x`, as an "integrate"
# object.
#
# integrate() probes an infinite range at points suited to mass of about unit
# width near the origin. It reports 0 for a normal centred at 100. So the bulk
# is integrated over probability, where every distribution covers (0, 1). Only
# infinite tails use the density, in units of the distribution's own spread,
# because a fast-growing h can put weight where 1 - p has no precision left.
integrate_dist <- function(x, h, control) {
    if (is_mixture(x)) {
        used <- x$weights > 0
        parts <- lapply(x$components[used], integrate_dist, h = h,
                        control = control)
        return(add_integrals(parts, x$weights[used]))
    }

    f <- density(x)
    lower <- infimum(sup(x))
    upper <- supremum(sup(x))
    panel <- function(integrand, from, to) {
        integrate(integrand, from, to,
                  subdivisions = control$subdivisions,
                  rel.tol = control$rel.tol,
                  abs.tol = control$abs.tol / 6,  # at most six panels
                  stop.on.error = control$stop.on.error)
    }
    over_density <- function(h, from, to, origin = 0, unit = 1) {
        panel(function(u) {
            t <- origin + unit * u
            p <- f(t)
            value <- h(t) * p * unit
            value[p == 0] <- 0  # h may overflow where the density underflows
            value
        }, from, to)
    }

    p <- c(0.001, 0.05, 0.5, 0.95, 0.999)
    k <- length(p)
    q <- tryCatch(inv_cdf(x)(p), error = function(e) NULL)
    if (length(q) != k || !all(is.finite(q))) {
        total <- over_density(function(t) 1, lower, upper)$value
        if (abs(total - 1) > 0.001) {
            warning("the density integrates to ", signif(total, 4),
                    " instead of 1, so this expectation is unreliable; ",
                    "an inv_cdf() method would locate the distribution",
                    call. = FALSE)
        }
        return(over_density(h, lower, upper))
    }

    left_unit <- q[2] - q[1]
    right_unit <- q[k] - q[k - 1]
    tails <- list()
    if (lower == -Inf && left_unit > 0) {
        tails <- c(tails, list(over_density(h, -Inf, 0, q[1], left_unit)))
    } else {
        p[1] <- 0
    }
    if (upper == Inf && right_unit > 0) {
        tails <- c(tails, list(over_density(h, 0, Inf, q[k], right_unit)))
    } else {
        p[k] <- 1
    }
    over_probability <- function(u) h(inv_cdf(x)(u)) * rep(1, length(u))
    bulk <- Map(function(from, to) panel(over_probability, from, to),
                p[-k], p[-1])
    add_integrals(c(bulk, tails))
}

# Weighted sum of "integrate" objects, as one "integrate" object.
add_integrals <- function(parts, weights = rep(1, length(parts))) {
    total <- parts[[1]]
    field <- function(name) vapply(parts, function(p) as.numeric(p[[name]]),
                                   numeric(1))
    total$value <- sum(weights * field("value"))
    total$abs.error <- sum(weights * field("abs.error"))
    total$subdivisions <- as.integer(sum(field("subdivisions")))
    failed <- Filter(function(p) p$message != "OK", parts)
    if (length(failed) > 0) total$message <- failed[[1]]$message
    total
}

#' Method for obtaining the mean of `univariate_dist` object `x`.
#'
#' @param x The distribution object.
#' @param ... Additional arguments to pass into `expectation`.
#' @return Numeric scalar; the mean of the distribution.
#' @examples
#' mean(normal(5, 2))    # 5
#' mean(exponential(2))  # 0.5
#' @export
mean.univariate_dist <- function(x, ...) {
    expectation(x, function(t) t, ...)
}

#' Method for obtaining the variance of `univariate_dist` object.
#'
#' @param object The distribution object.
#' @param ... Additional arguments to pass into `expectation`.
#' @return Numeric scalar; the variance of the distribution.
#' @examples
#' vcov(normal(0, 4))    # 4
#' vcov(exponential(2))  # 0.25
#' @export
vcov.univariate_dist <- function(object, ...) {
    mu <- mean(object)
    expectation(object, function(t) (t - mu)^2, ...)
}
