source("measures.R")
source("calc_net_benefit.R")
source("bayes_gusto_runner.R")

args <- commandArgs(trailingOnly = TRUE)

task_id <- if (length(args) >= 1L && nzchar(args[1])) {
  as.integer(args[1])
} else if (nzchar(Sys.getenv("SGE_TASK_ID")) && Sys.getenv("SGE_TASK_ID") != "undefined") {
  as.integer(Sys.getenv("SGE_TASK_ID"))
} else {
  1L
}

prior_type <- if (length(args) >= 2L && nzchar(args[2])) {
  args[2]
} else {
  "nor"
}

order_tag <- if (length(args) >= 3L && nzchar(args[3])) {
  args[3]
} else {
  "n_2"
}

order_file_map <- c(
  n_4 = "order_n_4.rds",
  n_2 = "order_n_2.rds",
  n   = "order_n.rds",
  `2n` = "order_2n.rds"
)

if (!order_tag %in% names(order_file_map)) {
  stop("Unknown order_tag: use one of n_4, n_2, n, 2n")
}

gusto_cut <- read.csv("gusto_cut.csv"), stringsAsFactors = FALSE)
orders_100 <- readRDS(order_file_map[[order_tag]])

# Offset seed by order_tag index so different sample-size regimes never reuse seeds
order_seed_offset <- match(order_tag, names(order_file_map)) * 5000000L

out_dir <- file.path("bayes_out", order_tag, prior_type)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

res <- run_single_prior_split(
  i = task_id,
  data = gusto_cut,
  order_vec = orders_100[[task_id]],
  prior_type = prior_type,
  seed = 123L + order_seed_offset
)

res$method_result$order_tag <- order_tag
res$net_benefit$order_tag <- order_tag

write.csv(
  res$method_result,
  file = file.path(out_dir, sprintf("method_result_%03d.csv", task_id)),
  row.names = FALSE
)

write.csv(
  res$net_benefit,
  file = file.path(out_dir, sprintf("net_benefit_%03d.csv", task_id)),
  row.names = FALSE
)
