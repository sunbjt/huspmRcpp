# huspmRcpp

**Find the most valuable ordered event paths—not just the most frequent ones.**

`huspmRcpp` is an R + Rcpp package for **High-Utility Sequential Pattern Mining (HUSPM)**. Given event sequences where every event carries a positive weight (`utility`, such as revenue, profit, duration, or score), it discovers ordered sequences like `landing_page -> add_to_cart -> checkout` ranked by **total accumulated value** rather than raw frequency.

## Why Not Frequent Itemsets?

Traditional **frequent itemset mining** (e.g. Apriori, FP-Growth) only counts how often items co-occur. In real-world event logs and transaction data, that misses two critical dimensions:

| Capability | Frequent Itemsets | Frequent Sequences | `huspmRcpp` |
| :--- | :---: | :---: | :---: |
| **Event order (`A -> B`)** | ✗ (unordered `{A, B}`) | ✓ | ✓ |
| **Event value / weight (`utility`)** | ✗ (all events treated equally) | ✗ (frequency only) | ✓ |

Because frequent itemsets ignore both **order** and **value**:
1. **High-frequency, low-value noise dominates**: In retail or clickstreams, cheap or trivial actions (e.g. `"shopping_bag"`, `"home -> back"`) have huge support and drown out rarer, high-margin journeys.
2. **Causal direction is lost**: `"view_review -> add_to_cart -> buy"` and `"buy -> view_return_policy"` collapse into the same unordered set.
3. **Interleaved noise breaks naive matching**: `huspmRcpp` finds the highest-utility embedding of a pattern within each sequence even when unrelated events occur in between.

### A Quick Contrast: Frequency vs. Value

```r
library(huspmRcpp)

# Suppose "bag" appears in every basket ($1 each),
# while "laptop -> monitor" appears only once ($900 + $400 = $1,300).
orders <- data.frame(
  sequence_id = c(1,1, 2,2, 3,3, 4,4),
  item_id     = c("water", "bag", "bread", "bag", "milk", "bag", "laptop", "monitor"),
  utility     = c(    2,     1,       3,     1,      4,     1,      900,       400)
)

# Frequent itemsets would rank "bag" (support = 3) first.
# huspmRcpp ranks the highest-value path first:
huspm(orders, min_utility = 0, top_k = 3, max_length = 3)
#> <huspm> 3 patterns
#>            pattern length utility support utility_ratio
#>  laptop -> monitor      2    1300       1    0.99085366
#>             laptop      1     900       1    0.68597561
#>            monitor      1     400       1    0.30487805
```

Typical use cases:
- **E-commerce / Retail**: Discover high-GMV or high-margin cross-sell and repurchase paths (`laptop -> dock -> monitor`).
- **Clickstream & Conversion Funnels**: Identify the ordered user actions that drive the highest conversion value amid noisy browsing events.
- **Operations & Cost Analysis**: Weight events by latency or resource cost to surface the costliest ordered failure or bottleneck chains.

## Example

A runnable tour lives in `inst/examples/demo.R`, and an industrial-scale benchmark (~1M events, 150k sequences, 10,000+ SKUs with Zipf frequencies and log-normal utilities) lives in `inst/examples/large_scale.R`:

```sh
Rscript "$(Rscript -e 'cat(system.file("examples/demo.R", package="huspmRcpp"))')"
Rscript "$(Rscript -e 'cat(system.file("examples/large_scale.R", package="huspmRcpp"))')"
```

```r
library(huspmRcpp)

x <- data.frame(
  sequence_id = c(1,1,1, 2,2,2, 3,3),
  item_id     = c("A","B","C", "A","B","D", "A","C"),
  utility     = c(5,2,10, 4,3,8, 6,7)
)

huspm(x, min_utility = 20, max_length = 3)

# Top-K
huspm(x, min_utility = 0, top_k = 100, max_length = 5)
```

## Ordering and Top-K

Results are always returned in one deterministic order: **utility descending,
then length ascending, then pattern lexicographic ascending**.

`top_k` keeps the first K patterns *of that order*, so ties are resolved by the
same rule as the display rather than by discovery order. For example, with `C`
and `A -> B` tied at utility 100, `top_k = 1` keeps `C`.

## Scale

Measured on Apple Silicon (R 4.6, arm64), single-threaded vs. rewritten core, peak RSS includes R itself (~85 MB baseline):

| workload | old core | rewritten core |
|---|---|---|
| 11k events, 200 items, `max_length=4`, exhaustive | 98.1 s | **0.27 s** |
| 30k events, 30 items, `max_length=4`, exhaustive, 74k patterns | 6.8 s | **0.30 s** |
| 30k events, 30 items, `max_length=4`, `top_k=10000` | 12.1 s | **0.24 s** |
| 10^5 events, 500 items, `max_length=5`, `top_k=10000` | — | **1.4 s** (108 MB) |
| 10^6 events, 2000 items, `max_length=5`, `top_k=10000` | — | **12.5 s** (246 MB) |
| 10^6 events, 100 items, `max_length=5`, exhaustive, 1.01M patterns | — | **40.7 s** |

On the multi-threaded `0.2.1` core (`inst/examples/large_scale.R`, ~1M events, 150k sequences, 10,010 SKUs, `max_length=4`), `top_k=20` finishes in **~0.76 s**.

Cost per search node is O(events in the database), so **exhaustive** mining at
10^6 events is bounded by the size of the output rather than by the search: the
same 10^6-event database yields 10k patterns in 3.6 s, 1.0M patterns in 40.7 s,
and 1.4M patterns in 254 s. If you need a large result at that scale, use
**Top-K** or raise `min_utility`.

## Installation

```r
# Install from GitHub
remotes::install_github("sunbjt/huspmRcpp")

# Or install locally
remotes::install_local("~/github/huspmRcpp/",
                       dependencies = TRUE,
                       build_vignettes = FALSE)
```

## Algorithm & Semantics

This implementation mines ordered **single-item events**. A pattern such as
`A -> B -> C` means that `A` occurs before `B`, and `B` occurs before `C`, within
the same sequence (not necessarily contiguously). Utilities must be strictly positive.

For a pattern `P` in one sequence, its utility is defined as the **maximum utility
over valid embeddings** of `P` in that sequence. The total pattern utility is the
sum of these per-sequence maximum utilities, avoiding repeated counting of multiple
embeddings within the same sequence.

The C++ core uses:
- **Length-aware dynamic programming upper bounds** `g[p][b]` (maximum utility
  obtainable from positions `>= p` with at most `b` remaining slots):
  ```
  g[p][j] = max(g[p+1][j], util[p] + g[p+1][j-1])
  UB(P)   = sum_s max over states (util(state) + g[end_pos+1][max_length - |P|])
  ```
- **Pareto frontier state pruning**: within a sequence, `(q1, u1)` dominates `(q2, u2)`
  whenever `q1 <= q2` and `u1 >= u2`.
- **Bounded multi-threaded root mining**: a `std::thread` pool shares read-only
  sequences and bound tables while sharing Top-K pruning thresholds atomically.

## Scope & Limitations

This is intentionally a **single-item event** engine. It does not yet implement:
- simultaneous itemsets `{A,B} -> C`;
- negative utilities;
- time-gap (`max_gap` / `max_span`) constraints.
