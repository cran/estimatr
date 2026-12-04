## ----setup, include = FALSE-------------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", echo = FALSE)
contract <- read.csv(
  system.file("contract", "contract.csv", package = "estimatr"),
  stringsAsFactors = FALSE
)
fit_ids <- c(
  "lm_plain", "lm_wt0", "lm_cl", "lm_fe", "lm_mv", "lm_lin",
  "iv_plain", "iv_cl", "dim", "ht", "lh"
)
n_promise <- table(factor(
  contract$promise,
  levels = c("agrees", "refuses", "errors", "returns", "known_wrong", "none")
))

## ----matrix-----------------------------------------------------------------------------
codes <- c(
  agrees = "=", refuses = "R", errors = "E", returns = "~",
  known_wrong = "!", none = " "
)
probes <- unique(contract$probe)
cells <- matrix(
  "", length(probes), length(fit_ids),
  dimnames = list(probes, fit_ids)
)
cells[cbind(contract$probe, contract$fit)] <- codes[contract$promise]
generic <- contract$generic[match(probes, contract$probe)]
call <- contract$call[match(probes, contract$probe)]
compound <- c(
  dollar_model = "fit$model",
  naresid_na.action = "fit$na.action",
  simulate = "simulate(fit, 1)",
  plot = "plot(fit, which = 1)",
  vcovBS = "sandwich::vcovBS(fit, R = 20)",
  vcov_via_bread_meat = "bread(fit) %*% meat(fit) %*% bread(fit) / nobs(fit)"
)
call[probes %in% names(compound)] <- compound[probes[probes %in% names(compound)]]
knitr::kable(
  data.frame(call = paste0("`", call, "`"), cells, check.names = FALSE),
  row.names = FALSE, align = c("l", rep("c", length(fit_ids)))
)

## ----refusals---------------------------------------------------------------------------
refused <- contract[contract$promise == "refuses", ]
by_message <- split(refused, refused$error_pattern)
knitr::kable(data.frame(
  message = names(by_message),
  cells = vapply(by_message, function(rows) {
    paste(unique(rows$generic), collapse = ", ")
  }, ""),
  fits = vapply(by_message, function(rows) {
    paste(intersect(fit_ids, rows$fit), collapse = ", ")
  }, "")
), row.names = FALSE)

## ----decisions--------------------------------------------------------------------------
decided <- contract[grepl("^Alex [0-9-]+: ", contract$decision), ]
decided$decision <- sub("^Alex [0-9-]+: ", "", decided$decision)
decided$decision <- gsub("(?<!`)\\$(?!`)", "\\\\$", decided$decision, perl = TRUE)
cell_key <- paste(decided$generic, decided$promise, decided$decision, sep = "\r")
by_generic <- split(decided, factor(cell_key, levels = unique(cell_key)))
by_generic <- data.frame(
  generic = vapply(by_generic, function(rows) rows$generic[1], ""),
  fits = vapply(by_generic, function(rows) {
    paste(intersect(fit_ids, rows$fit), collapse = ", ")
  }, ""),
  promise = vapply(by_generic, function(rows) rows$promise[1], ""),
  decision = vapply(by_generic, function(rows) rows$decision[1], "")
)
row_key <- paste(by_generic$decision, by_generic$promise, by_generic$fits, sep = "\r")
by_row <- split(by_generic, factor(row_key, levels = unique(row_key)))
knitr::kable(data.frame(
  decision = vapply(by_row, function(rows) rows$decision[1], ""),
  promise = vapply(by_row, function(rows) rows$promise[1], ""),
  generics = vapply(by_row, function(rows) {
    paste(rows$generic, collapse = ", ")
  }, ""),
  fits = vapply(by_row, function(rows) rows$fits[1], "")
), row.names = FALSE)

