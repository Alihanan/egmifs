.plugin.link.log.live.code <- paste(
  c(
    "#include <RcppArmadillo.h>",
    "// [[Rcpp::depends(RcppArmadillo)]]",
    "// [[Rcpp::depends(nloptr)]]",
    "// [[Rcpp::depends(egmifs)]]",
    "// [[Rcpp::plugins(cpp17)]]",
    "#include <egmifs/api.h>",
    "#include <cmath>",
    "#include <stdexcept>",
    "#include <string>",
    "",
    "class LiveLogLink final : public IEgmifsLinkFunc",
    "{",
    "public:",
    "  std::string name() const override { return \"Log.live\"; }",
    "  arma::uword parameter_count() const noexcept override { return 0; }",
    "  void prepare(const EgmifsInput& input, const EgmifsControl& control) const override",
    "  {",
    "    (void) input;",
    "    (void) control;",
    "  }",
    "",
    "  void inverse(",
    "      const arma::vec& eta,",
    "      const arma::vec& link_parameters,",
    "      arma::vec& mu",
    "  ) const override",
    "  {",
    "    if (!link_parameters.empty())",
    "      throw std::invalid_argument(\"LiveLogLink expects no parameters.\");",
    "    mu = arma::exp(eta);",
    "  }",
    "",
    "  void grad(",
    "      const arma::vec& eta,",
    "      const arma::vec& link_parameters,",
    "      arma::vec& d_mu_d_eta,",
    "      arma::mat& d_mu_d_link_parameters",
    "  ) const override",
    "  {",
    "    if (!link_parameters.empty())",
    "      throw std::invalid_argument(\"LiveLogLink expects no parameters.\");",
    "    d_mu_d_eta = arma::exp(eta);",
    "    d_mu_d_link_parameters.set_size(eta.n_elem, 0);",
    "  }",
    "};",
    "",
    "// [[Rcpp::export]]",
    "SEXP create_live_log_link()",
    "{",
    "  return Rcpp::XPtr<IEgmifsLinkFunc>(new LiveLogLink(), true);",
    "}"
  ),
  collapse = "\n"
)

.plugin.link.softplus.live.code <- paste(
  c(
    "#include <RcppArmadillo.h>",
    "// [[Rcpp::depends(RcppArmadillo)]]",
    "// [[Rcpp::depends(nloptr)]]",
    "// [[Rcpp::depends(egmifs)]]",
    "// [[Rcpp::plugins(cpp17)]]",
    "#include <egmifs/api.h>",
    "#include <cmath>",
    "#include <stdexcept>",
    "#include <string>",
    "",
    "class LiveSoftplusLink final : public IEgmifsLinkFunc",
    "{",
    "  static double log1pexp(double x)",
    "  {",
    "    return x > 0.0 ? x + std::log1p(std::exp(-x)) : std::log1p(std::exp(x));",
    "  }",
    "  static double logistic(double x)",
    "  {",
    "    return x >= 0.0 ? 1.0 / (1.0 + std::exp(-x)) : std::exp(x) / (1.0 + std::exp(x));",
    "  }",
    "  static void validate(const arma::vec& parameters)",
    "  {",
    "    if (parameters.n_elem != 1 || !std::isfinite(parameters[0]) || parameters[0] <= 0.0)",
    "      throw std::invalid_argument(\"Softplus requires one positive parameter.\");",
    "  }",
    "public:",
    "  std::string name() const override { return \"Softplus.live\"; }",
    "  arma::uword parameter_count() const noexcept override { return 1; }",
    "  arma::vec initial_parameters() const override { return arma::vec({1.0}); }",
    "  arma::vec parameter_lower_bounds() const override { return arma::vec({1e-8}); }",
    "  void prepare(const EgmifsInput& input, const EgmifsControl& control) const override",
    "  {",
    "    (void) input;",
    "    (void) control;",
    "  }",
    "",
    "  void inverse(const arma::vec& eta, const arma::vec& parameters, arma::vec& mu) const override",
    "  {",
    "    validate(parameters);",
    "    const double a = parameters[0];",
    "    mu.set_size(eta.n_elem);",
    "    for (arma::uword i = 0; i < eta.n_elem; ++i) mu[i] = log1pexp(a * eta[i]) / a;",
    "  }",
    "",
    "  void grad(const arma::vec& eta, const arma::vec& parameters, arma::vec& d_mu_d_eta, arma::mat& d_mu_d_parameters) const override",
    "  {",
    "    validate(parameters);",
    "    const double a = parameters[0];",
    "    d_mu_d_eta.set_size(eta.n_elem);",
    "    d_mu_d_parameters.set_size(eta.n_elem, 1);",
    "    for (arma::uword i = 0; i < eta.n_elem; ++i) {",
    "      const double a_eta = a * eta[i];",
    "      const double s = logistic(a_eta);",
    "      const double mu = log1pexp(a_eta) / a;",
    "      d_mu_d_eta[i] = s;",
    "      d_mu_d_parameters(i, 0) = (eta[i] * s - mu) / a;",
    "    }",
    "  }",
    "};",
    "",
    "// [[Rcpp::export]]",
    "SEXP create_live_softplus_link()",
    "{",
    "  return Rcpp::XPtr<IEgmifsLinkFunc>(new LiveSoftplusLink(), true);",
    "}"
  ),
  collapse = "\n"
)

#' Link plugins in four implementation variants
#'
#' @name link.plugins
#' @aliases link-plugins
#'
#' @description
#' A link plugin represents the inverse link
#' \eqn{\mu = g^{-1}(\eta)}{mu = inverse_link(eta)} and its derivatives.
#' [r.link()] optionally invokes
#' `prepare(input, control, environment)` once before fitting. Its evaluation
#' callbacks have signatures
#' `inverse(eta, link.parameters, environment)` and
#' `grad(eta, link.parameters, environment)`.
#'
#' `inverse()` returns a numeric vector of length `length(eta)`. `grad()` returns
#' a list with `d_mu_d_eta`, a vector of that length, and
#' `d_mu_d_link_parameters`, a matrix with one row per observation and one
#' column per optimized link parameter. For zero link parameters, return an
#' `n x 0` matrix.
#'
#' @section Available inverse links:
#' * **Log.** Maps the linear predictor to the mean as
#'   \eqn{\mu = \exp(\eta)}{mu = exp(eta)}. The slope with respect to the
#'   linear predictor equals the mean. This link has no fitted parameters.
#' * **Softplus.** Uses
#'   \eqn{\mu = \log(1 + \exp(a\eta))/a}{mu = log(1 + exp(a * eta)) / a}.
#'   The fit estimates one parameter, \eqn{a}, which controls how sharply the
#'   curve bends near zero. Its starting value is `1`, its lower bound is
#'   `1e-8`, and its upper bound is `Inf`. Use `lparams(fit, state = "terminal")`
#'   to extract its value at the end of a fitted path.
#' * **Capped log.** Bounds the predicted mean between `mu.min.cap` and
#'   `mu.max.cap` (defaults `1e-12` and `1e12`). The implementation clamps
#'   the linear predictor before exponentiation. The gradient callback returns
#'   a slope of zero at and beyond either boundary. Both caps are fixed
#'   constructor arguments.
#'
#' @section Implementation variants:
#' Log and softplus provide all four variants. Capped log provides the two
#' R callback variants.
#'
#' * **Built-in C++ (`.builtin`).** For example, `plugin.link.log.builtin()`
#'   uses the C++ implementation compiled when the package was installed.
#' * **Live C++ (`.live`).** For example, `plugin.link.softplus.live()`
#'   uses [compile.link()] to build an implementation of `IEgmifsLinkFunc`
#'   in the current R session. With `cache = TRUE`, repeated calls can reuse
#'   the same plugin object.
#' * **R environment (`.r.environment`).** The callbacks receive an explicit
#'   environment. For `p <- plugin.link.capped.log.r.environment()`,
#'   `r.plugin.environment(p)$mu.max.cap` gives the upper cap used by the link.
#' * **R closure (`.r.closure`).** The callback functions capture settings
#'   from the constructor. For example, `plugin.link.capped.log.r.closure()`
#'   captures both caps for use in the inverse link and its gradient.
#'
#' @section Performance and thread safety:
#' * **Cost during fitting.** Built-in and live C++ evaluate the inverse link
#'   and its gradient directly in C++. For the R variants, each call to
#'   `inverse()` or `grad()` invokes one R callback for the entire predictor
#'   vector. Live compilation has a separate setup cost.
#' * **R callbacks.** Run callbacks on the main R thread. Keep settings such
#'   as the caps fixed throughout a fit so that the inverse link and gradient
#'   use the same values at every evaluation.
#'
#'
#' @param cache Reuse the live-compiled object in the current R session.
#' @param mu.min.cap,mu.max.cap Positive fixed clamps for capped-log examples.
#' @return An external pointer to an `IEgmifsLinkFunc` child.
#'
#' @examples
#' links <- list(
#'   builtin = plugin.link.log.builtin(),
#'   live = plugin.link.log.live(),
#'   environment = plugin.link.capped.log.r.environment(1e-12, 1e12),
#'   closure = plugin.link.capped.log.r.closure(1e-12, 1e12)
#' )
#'
#' \dontrun{
#' set.seed(1)
#' X <- matrix(rnorm(80), 20, 4)
#' y <- rpois(20, 2)
#' fit <- egmifs(
#'   X = X,
#'   y = y,
#'   family = plugin.family.poisson.builtin(),
#'   link = plugin.link.capped.log.r.closure(1e-12, 1e12),
#'   control = egmifs.control(stagewise.iteration.max = 20L)
#' )
#' }
#'
#' @seealso [custom.plugins], [custom.plugins.live], [r.link()]
NULL

#' @rdname link.plugins
#' @export
plugin.link.log.builtin <- function() example_create_log_link()

#' @rdname link.plugins
#' @export
plugin.link.log.live <- function(cache = TRUE) {
  compile.link(
    code = .plugin.link.log.live.code,
    factory = "create_live_log_link",
    name = "Log.live",
    cache = cache
  )
}

#' @rdname link.plugins
#' @export
plugin.link.log.r.environment <- function() {
  r.link(
    name = "Log.r.environment",
    environment = r.environment(),
    inverse = function(eta, link.parameters, environment) exp(eta),
    grad = function(eta, link.parameters, environment) {
      list(
        d_mu_d_eta = exp(eta),
        d_mu_d_link_parameters = matrix(numeric(), length(eta), 0L)
      )
    }
  )
}

#' @rdname link.plugins
#' @export
plugin.link.log.r.closure <- function() {
  make.link <- function(link.name) {
    r.link(
      name = link.name,
      inverse = function(eta, link.parameters, environment) exp(eta),
      grad = function(eta, link.parameters, environment) {
        list(
          d_mu_d_eta = exp(eta),
          d_mu_d_link_parameters = matrix(numeric(), length(eta), 0L)
        )
      }
    )
  }
  make.link("Log.r.closure")
}

#' @rdname link.plugins
#' @export
plugin.link.softplus.builtin <- function() example_create_softplus_link()

#' @rdname link.plugins
#' @export
plugin.link.softplus.live <- function(cache = TRUE) {
  compile.link(
    code = .plugin.link.softplus.live.code,
    factory = "create_live_softplus_link",
    name = "Softplus.live",
    cache = cache
  )
}

.make.softplus.r <- function(name, environment = NULL) {
  r.link(
    name = name,
    initial.parameters = 1,
    lower.bounds = 1e-8,
    upper.bounds = Inf,
    environment = environment,
    inverse = function(eta, link.parameters, environment) {
      a <- link.parameters[[1L]]
      .r.log1pexp(a * eta) / a
    },
    grad = function(eta, link.parameters, environment) {
      a <- link.parameters[[1L]]
      a.eta <- a * eta
      s <- .r.logistic(a.eta)
      mu <- .r.log1pexp(a.eta) / a
      list(
        d_mu_d_eta = s,
        d_mu_d_link_parameters = matrix((eta * s - mu) / a, length(eta), 1L)
      )
    }
  )
}

#' @rdname link.plugins
#' @export
plugin.link.softplus.r.environment <- function() {
  .make.softplus.r("Softplus.r.environment", r.environment())
}

#' @rdname link.plugins
#' @export
plugin.link.softplus.r.closure <- function() {
  make.link <- function(link.name) .make.softplus.r(link.name)
  make.link("Softplus.r.closure")
}

#' @rdname link.plugins
#' @export
plugin.link.capped.log.r.environment <- function(
    mu.min.cap = 1e-12,
    mu.max.cap = 1e12
) {
  .r.validate.caps(mu.min.cap, mu.max.cap)
  workspace <- r.environment(mu.min.cap = mu.min.cap, mu.max.cap = mu.max.cap)

  r.link(
    name = "CappedLog.r.environment",
    environment = workspace,
    inverse = function(eta, link.parameters, environment) {
      .r.capped.exp(
        eta,
        environment$mu.min.cap,
        environment$mu.max.cap
      )$mu
    },
    grad = function(eta, link.parameters, environment) {
      capped <- .r.capped.exp(
        eta,
        environment$mu.min.cap,
        environment$mu.max.cap
      )
      list(
        d_mu_d_eta = capped$d.mu.d.eta,
        d_mu_d_link_parameters = matrix(numeric(), length(eta), 0L)
      )
    }
  )
}

#' @rdname link.plugins
#' @export
plugin.link.capped.log.r.closure <- function(
    mu.min.cap = 1e-12,
    mu.max.cap = 1e12
) {
  .r.validate.caps(mu.min.cap, mu.max.cap)

  r.link(
    name = "CappedLog.r.closure",
    inverse = function(eta, link.parameters, environment) {
      .r.capped.exp(eta, mu.min.cap, mu.max.cap)$mu
    },
    grad = function(eta, link.parameters, environment) {
      capped <- .r.capped.exp(eta, mu.min.cap, mu.max.cap)
      list(
        d_mu_d_eta = capped$d.mu.d.eta,
        d_mu_d_link_parameters = matrix(numeric(), length(eta), 0L)
      )
    }
  )
}

# Compatibility aliases.
#' @rdname link.plugins
#' @export
example.log.link <- plugin.link.log.builtin
#' @rdname link.plugins
#' @export
example.softplus.link <- plugin.link.softplus.builtin
#' @rdname link.plugins
#' @export
example.r.log.link <- plugin.link.log.r.environment
#' @rdname link.plugins
#' @export
example.r.softplus.link <- plugin.link.softplus.r.environment
#' @rdname link.plugins
#' @export
example.r.capped.log.link.environment <- plugin.link.capped.log.r.environment
#' @rdname link.plugins
#' @export
example.r.capped.log.link.closure <- plugin.link.capped.log.r.closure
