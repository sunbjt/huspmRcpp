## huspmRcpp industrial-scale benchmark & example.
##
## Simulates an e-commerce / clickstream workload:
##   - 150,000 sequences
##   - ~1,000,000 events
##   - 10,000+ distinct SKUs with Zipf (long-tail) item frequencies
##   - Log-normal item utilities
##   - Three planted sequential patterns at 3%, 1%, and 0.3% support,
##     interleaved with background noise via timestamps
##
## Run with:  Rscript inst/examples/large_scale.R
## or, once installed:
##   Rscript "$(Rscript -e 'cat(system.file("examples/large_scale.R", package="huspmRcpp"))')"

library(huspmRcpp)

set.seed(2026)

t_gen0 <- proc.time()[["elapsed"]]

n_seq      <- 150000L
n_bg_items <- 10000L

## 1. Vectorized background events (Zipf frequencies + log-normal utilities)
bg_vocab   <- sprintf("sku_%05d", seq_len(n_bg_items))
zipf_prob  <- 1 / (seq_len(n_bg_items)^0.9)
zipf_prob  <- zipf_prob / sum(zipf_prob)

seq_lens   <- sample(3:10, n_seq, replace = TRUE)
total_bg   <- sum(seq_lens)

bg_seq_id  <- rep.int(seq_len(n_seq), seq_lens)
bg_item_id <- sample(bg_vocab, total_bg, replace = TRUE, prob = zipf_prob)
bg_util    <- round(rlnorm(total_bg, meanlog = 2.4, sdlog = 0.8), 2)
bg_time    <- runif(total_bg, min = 0, max = 1000)

## 2. Planted industrial patterns (interleaved via sorted timestamps)
plant_pattern <- function(seq_ids, items, base_utils) {
  k <- length(items)
  m <- length(seq_ids)
  ## Generate k sorted timestamps per planted sequence so pattern order is preserved
  ## while background events naturally interleave between pattern steps.
  t_mat <- matrix(runif(m * k, min = 1, max = 999), nrow = m, ncol = k)
  t_sorted <- t(apply(t_mat, 1L, sort))
  data.frame(
    sequence_id = rep(seq_ids, each = k),
    item_id     = rep(items, times = m),
    utility     = round(rep(base_utils, times = m) * runif(m * k, 0.85, 1.15), 2),
    time        = as.vector(t(t_sorted)),
    stringsAsFactors = FALSE
  )
}

## Core conversion funnel (~3% support)
funnel_seqs <- sample.int(n_seq, size = as.integer(n_seq * 0.03))
df_funnel   <- plant_pattern(
  funnel_seqs,
  c("landing_page", "product_view", "add_to_cart", "checkout"),
  c(10, 20, 45, 140)
)

## High-value electronics bundle (~1% support)
bundle_seqs <- sample.int(n_seq, size = as.integer(n_seq * 0.01))
df_bundle   <- plant_pattern(
  bundle_seqs,
  c("laptop", "dock", "monitor"),
  c(900, 180, 420)
)

## Niche high-ticket photography kit (~0.3% support)
niche_seqs  <- sample.int(n_seq, size = as.integer(n_seq * 0.003))
df_niche    <- plant_pattern(
  niche_seqs,
  c("camera_body", "prime_lens", "tripod"),
  c(1400, 850, 220)
)

sim <- rbind(
  data.frame(
    sequence_id = bg_seq_id,
    item_id     = bg_item_id,
    utility     = bg_util,
    time        = bg_time,
    stringsAsFactors = FALSE
  ),
  df_funnel,
  df_bundle,
  df_niche
)

cat(sprintf(
  "Generated %s events | %s sequences | %s distinct items in %.2f s\n\n",
  format(nrow(sim), big.mark = ","),
  format(n_seq, big.mark = ","),
  format(length(unique(sim$item_id)), big.mark = ","),
  proc.time()[["elapsed"]] - t_gen0
))

## ---------------------------------------------------------------------------
## Scenario 1: Top-K discovery across 10,000+ SKUs
## ---------------------------------------------------------------------------
t0 <- proc.time()[["elapsed"]]
top20 <- huspm(sim, min_utility = 0, top_k = 20, max_length = 4, time = "time")
cat(sprintf("Scenario 1 (top_k = 20, max_length = 4) -> %.2f s\n",
            proc.time()[["elapsed"]] - t0))
print(top20, max_rows = 20)

## ---------------------------------------------------------------------------
## Scenario 2: Support + utility threshold pruning (no top_k)
## ---------------------------------------------------------------------------
t0 <- proc.time()[["elapsed"]]
pruned <- huspm(sim, min_utility = 250000, min_support = 300,
                max_length = 4, time = "time")
cat(sprintf("\nScenario 2 (min_utility = 250000, min_support = 300) -> %.2f s\n",
            proc.time()[["elapsed"]] - t0))
print(pruned, max_rows = 20)

## ---------------------------------------------------------------------------
## Scenario 3: Multi-item sequential patterns only (exclude singletons)
## ---------------------------------------------------------------------------
t0 <- proc.time()[["elapsed"]]
seq_only <- huspm(sim, min_utility = 0, top_k = 15, max_length = 4,
                  time = "time", include_singletons = FALSE)
cat(sprintf("\nScenario 3 (include_singletons = FALSE, top_k = 15) -> %.2f s\n",
            proc.time()[["elapsed"]] - t0))
print(seq_only, max_rows = 15)

## Verify planted patterns are recovered
stopifnot(
  "laptop -> dock -> monitor" %in% seq_only$pattern,
  "camera_body -> prime_lens -> tripod" %in% seq_only$pattern,
  "landing_page -> product_view -> add_to_cart -> checkout" %in% seq_only$pattern
)

cat("\ndone.\n")
