# internal Stan code generation helper used by rvnorm()
# split out from rvnorm.R so coverage for rvnorm() can be assessed separately

create_stan_code <- function(poly, sd, n_eqs, w, homo, vars) {
  if (n_eqs == 1L) {
    if (!is.mpoly(poly)) poly <- mp(poly)
    if (missing(vars)) vars <- mpoly::vars(poly)
    stan_vars <- stan_var_names(vars)
    poly <- reorder(poly, varorder = sort(vars))

    g_string <- stan_poly_expr(poly, stan_vars)
    # the gradient runs over the variables poly involves; any others in
    # `vars` add nothing to it. Its norm comes from the evaluated partials:
    # the expanded polynomial |grad g|^2 cancels near singular points, where
    # it can round below 0
    grad_vars <- sort(mpoly::vars(poly))
    grad <- gradient_mpolylist(poly, grad_vars)
    dg_names <- paste0("dg", stan_vars[grad_vars])
    dg_string <- paste0(
      "real ", dg_names, " = ", vapply(grad, stan_poly_expr, character(1), stan_vars), ";",
      collapse = "\n  "
    )
    ndg_string <- if (homo) {
      paste0("sqrt(", paste0(dg_names, "^2", collapse = "+"), ")")
    } else {
      "1"
    }
    parms <- stan_parameters(vars, stan_vars, if (!missing(w)) w)

    stan_code <- glue::glue(
      "
data {{
  real<lower=0> si;
}}

parameters {{
  {parms}
}}

transformed parameters {{
  real g = {g_string};
  {dg_string}
  real ndg = {ndg_string};
}}

model {{
  target += normal_lpdf(0.00 | g/ndg, si);
}}
    ")

  } else {
    # sorted order fixes the parameter vector and Jacobian columns, so a
    # vector sd / Sigma over variables (homo = TRUE) means what it does in
    # pdvnorm() regardless of the order variables appear in the terms
    poly_vars <- sort(mpoly::vars(poly))
    n_vars <- length(poly_vars)
    # parameters for every sampled variable; those the equations do not
    # involve stay out of J
    if (missing(vars)) vars <- poly_vars
    stan_vars <- stan_var_names(vars)
    printed_polys <- paste(
      vapply(poly, stan_poly_expr, character(1), stan_vars), collapse = ", "
    )

    target_dim <- if (homo) n_vars else n_eqs
    data_string <- if (length(sd) == 1) {
      "real<lower=0> si"
    } else {
      paste0("cov_matrix[", target_dim, "] si")
    }
    model_string <- if (length(sd) == 1) {
      "normal_lpdf("
    } else {
      "multi_normal_lpdf("
    }
    mu_string <- if (length(sd) == 1) {
      "0.00"
    } else {
      paste0("[", paste(rep(0.00, target_dim), collapse = ","), "]'")
    }
    gbar_string <- "g"

    if (homo) {
      # jacobian setup for homoskedastic pseudoinverse normalization
      printed_jac <- array("", dim = c(n_eqs, n_vars))
      for (i in seq_len(n_eqs)) {
        for (j in seq_len(n_vars)) {
          printed_jac[i, j] <- stan_poly_expr(deriv(poly[[i]], poly_vars[j]), stan_vars)
        }
      }

      # format jacobian rows as Stan matrix literal
      printed_jac <- apply(printed_jac, 1, paste, collapse = ", ")
      printed_jac <- paste("      [", printed_jac, "]", collapse = ", \n")
      printed_jac <- paste0("[\n", printed_jac, "\n    ]")

      # pseudoinverse form depends on system shape (square, over, under)
      gbar_string <- if (n_vars == n_eqs) {
        "J \\ g"
      } else if (n_vars > n_eqs) {
        "J' * ((J*J') \\ g)"
      } else {
        "(J'*J) \\ (J'*g)"
      }
    }

    parms <- stan_parameters(vars, stan_vars, if (!missing(w)) w)
    transformed_parameters <- if (homo) {
      glue::glue(
        "  vector[{n_eqs}] g = [{printed_polys}]';
  matrix[{n_eqs},{n_vars}] J = {printed_jac};"
      )
    } else {
      glue::glue("  vector[{n_eqs}] g = [{printed_polys}]';")
    }

    stan_code <- glue::glue(
      "
data {{
  {data_string};
}}

parameters {{
  {parms}
}}

transformed parameters {{
{transformed_parameters}
}}

model {{
  target += {model_string}{mu_string} | {gbar_string}, si);
}}
      ")
  }
  stan_real_literals(stan_code)
}

stan_parameters <- function(vars, stan_vars, w) {
  # declarations of the sampled variables, within the window w if there is
  # one: a scalar for the box (-w, w), or a list of bounds by variable
  bounds <- vapply(vars, function(var) {
    b <- if (is.numeric(w)) c(-w, w) else w[[var]]
    if (is.null(b)) return("")
    paste0("<lower=", stan_real(b[1]), ",upper=", stan_real(b[2]), ">")
  }, character(1))
  paste0("real", bounds, " ", stan_vars[vars], ";", collapse = "\n  ")
}

stan_var_names <- function(vars) {
  # the names generated programs give the variables, named by variable: their
  # own, with "_v" appended when Stan reserves it, as data, or the program
  # uses it itself, as g
  out <- vars
  reserved <- out %in% stan_reserved_words | endsWith(out, "__")
  out[reserved] <- paste0(out[reserved], "_v")
  repeat {
    used <- c(
      "g", "ndg", "J", "si", "sqrt", "normal_lpdf", "multi_normal_lpdf",
      paste0("dg", out)
    )
    clash <- out %in% used | duplicated(out)
    if (!any(clash)) return(stats::setNames(out, vars))
    out[clash] <- paste0(out[clash], "_v")
  }
}

# words Stan does not accept as a variable's name, as of stanli 0.47.0; a
# test compares them with its parser. Stan also refuses names that end in two
# underscores
stan_reserved_words <- c(
  "array", "auto", "break", "cholesky_factor_corr", "cholesky_factor_cov",
  "column_stochastic_matrix", "complex", "complex_matrix",
  "complex_row_vector", "complex_vector", "continue", "corr_matrix",
  "cov_matrix", "data", "else", "export", "extern", "false", "fatal_error",
  "for", "functions", "generated", "if", "in", "int", "jacobian", "lower",
  "matrix", "model", "multiplier", "offset", "ordered", "parameters",
  "positive_ordered", "print", "profile", "quantities", "real", "reject",
  "repeat", "return", "row_stochastic_matrix", "row_vector", "simplex",
  "static", "struct", "sum_to_zero_matrix", "sum_to_zero_vector", "target",
  "then", "transformed", "true", "tuple", "typedef", "unit_vector", "until",
  "upper", "var", "vector", "void", "while"
)

restore_var_names <- function(df, stan_vars) {
  # undo stan_var_names() in a data frame of draws, for the variables and the
  # partials dg<var>. A quantity of the program that shares a variable's name,
  # as g, gives way to the variable
  vars <- names(stan_vars)
  i <- match(names(df), c(stan_vars, paste0("dg", stan_vars)))
  restored <- ifelse(is.na(i), names(df), c(vars, paste0("dg", vars))[i])
  keep <- names(df) %in% stan_vars | !restored %in% vars
  df <- df[, keep, drop = FALSE]
  names(df) <- restored[keep]
  df
}

stan_real_literals <- function(code) {
  # Stan integers are 32-bit, so integer-valued coefficients printed without a
  # decimal point fail to compile past 2^31 - 1; write long ones as reals
  gsub(
    "(?<![[:alnum:]_.])([0-9]{10,})(?![[:alnum:]_.])", "\\1.0", code,
    perl = TRUE
  )
}

stan_poly_expr <- function(poly, stan_vars = NULL) {
  # print a polynomial as a Stan expression with its exact coefficients and
  # its variables' names from stan_vars, if given; mpoly's printer rounds
  # coefficients to getOption("digits") and prints any within sqrt(eps) of 1
  # as 1. Same layout as mpoly_to_stan() otherwise
  terms <- vapply(unclass(poly), function(term) {
    powers <- term[names(term) != "coef"]
    coef <- unname(term[["coef"]])
    if (length(powers) == 0L) return(stan_real(coef))
    var_names <- if (is.null(stan_vars)) names(powers) else stan_vars[names(powers)]
    factors <- paste0(var_names, ifelse(powers == 1, "", paste0("^", powers)))
    lead <- if (coef == 1) "" else if (coef == -1) "-" else paste0(stan_real(coef), "*")
    paste0(lead, paste(factors, collapse = "*"))
  }, character(1))
  gsub("+-", "-", paste(terms, collapse = "+"), fixed = TRUE)
}

stan_real <- function(x) {
  # shortest decimal that stanc and C++ read back as x: 15 significant digits
  # when they do, else 17, which always do. Both round correctly, as C's
  # strtod() does under jsonlite's parser; R's own parser does not on every
  # platform (on arm64 it reads -0.000000000261404920558413 as
  # -0x1.1f6af1a526408p-32, one ulp from the correctly rounded value)
  out <- format(x, digits = 15, scientific = FALSE)
  if (jsonlite::parse_json(out) != x) out <- format(x, digits = 17, scientific = FALSE)
  out
}
