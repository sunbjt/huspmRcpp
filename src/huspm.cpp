// High-utility sequential pattern mining.
//
// Semantics (unchanged from 0.1.1):
//   An embedding of pattern P in sequence s is an increasing tuple of positions
//   p1 < p2 < ... < pL with items[pi] == P[i].
//   u(P, s) = MAX over embeddings of P in s of the sum of utils at those positions.
//   u(P)    = SUM over sequences of u(P, s).
//   support(P) = number of sequences in which P has at least one embedding.
//   Utilities are strictly positive.
//
// Search design:
//   * A node keeps, per sequence, a Pareto frontier of (end_pos, utility) states:
//     the best embedding of the current pattern ending at each position. Because a
//     state (q1,u1) dominates (q2,u2) whenever q1 <= q2 and u1 >= u2, the retained
//     frontier has end_pos and utility both strictly increasing. That makes the best
//     state with end_pos < p simply the last one before p, so a single left-to-right
//     walk scores EVERY candidate at once -- O(sequence length) per node instead of
//     O(#candidates * #states * length).
//   * g[p][b] = max utility of a subsequence of positions >= p with length <= b.
//     A state ending at q with b slots left cannot gain more than g[q+1][b], which is
//     strictly tighter than the plain suffix sum because it respects max_length.
//   * Top-K uses a bounded heap instead of re-sorting the result vector per insert.
//     The heap comparator is the same total order used for the final output
//     (utility desc, length asc, pattern lex asc), so "evict the worst" keeps exactly
//     the first K patterns of the final order. Deterministic, independent of visit order.

#include <Rcpp.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <string>
#include <thread>
#include <vector>

using namespace Rcpp;

namespace {

constexpr size_t kMaxArenaBytes = 500000000;  // 500MB
constexpr size_t kMaxBoundBytes = 1000000000; // 1GB

struct State {
  int end_pos;
  double utility;
};

struct Result {
  int offset;  // into the pattern arena
  int length;
  double utility;
  int support;
};

struct HeapItem {
  std::vector<int> pattern;
  double utility;
  int support;
};

// Sparse, grouped, per-sequence state table. Groups are the non-empty sequences
// only, in ascending sequence order; inside a group both end_pos and utility are
// strictly increasing.
struct StateTable {
  std::vector<State> data;
  std::vector<int> gstart;  // ngroups + 1 boundaries into data
  std::vector<int> gseq;    // sequence id of each group
};

struct Builder {
  int item;  // the candidate item this builder belongs to
  std::vector<State> data;
  std::vector<int> gstart;
  std::vector<int> gseq;
};

// Read-only problem data shared across all worker threads after build_bounds().
struct SharedProblem {
  int nseq;
  int nitems;
  double min_util;
  int max_len;
  int min_support;
  int top_k;
  bool use_topk;
  bool include_singletons;

  std::vector<std::vector<int>> items;
  std::vector<std::vector<double>> utils;
  std::vector<std::string> item_labels;

  // gtab[s][b*stride + p], stride = len + 1
  std::vector<std::vector<double>> gtab;
  int bmax = 0;

  // Shared monotonic lower bound on Top-K utility and abort flag for worker threads.
  mutable std::atomic<double> shared_topk_min;
  mutable std::atomic<bool> abort_arena;

  SharedProblem(const IntegerVector& seq, const IntegerVector& item,
                const NumericVector& utility, const CharacterVector& labels,
                int n_sequences, int n_items, double min_utility, int top_k_,
                int max_length, int min_support_, bool include_singletons_)
      : nseq(n_sequences),
        nitems(n_items),
        min_util(min_utility),
        max_len(max_length),
        min_support(min_support_),
        top_k(top_k_ > 0 ? top_k_ : 0),
        use_topk(top_k_ > 0),
        include_singletons(include_singletons_),
        shared_topk_min(min_utility),
        abort_arena(false) {
    items.resize(nseq);
    utils.resize(nseq);
    for (int i = 0; i < seq.size(); ++i) {
      items[seq[i]].push_back(item[i]);
      utils[seq[i]].push_back(utility[i]);
    }
    item_labels.reserve(labels.size());
    for (int i = 0; i < labels.size(); ++i) {
      item_labels.push_back(Rcpp::as<std::string>(labels[i]));
    }
    build_bounds();
  }

  void build_bounds() {
    int max_seq_len = 0;
    for (int s = 0; s < nseq; ++s)
      max_seq_len = std::max(max_seq_len, (int)items[s].size());
    // g[p][b] saturates once b >= len - p <= max_seq_len, so the budget axis only
    // needs min(max_len, max_seq_len) + 1 columns.
    bmax = std::min(max_len, max_seq_len);
    gtab.resize(nseq);

    size_t total_bytes = 0;
    for (int s = 0; s < nseq; ++s) {
      const int n = (int)items[s].size();
      const size_t bytes = sizeof(double) * (size_t)(bmax + 1) * (n + 1);
      if (bytes > kMaxBoundBytes) {
        stop("A single sequence is too long for the given max_length. "
             "Total allocation for bound table exceeds 1GB.");
      }
      total_bytes += bytes;
      if (total_bytes > kMaxBoundBytes) {
        stop("Total allocation for bound table exceeds 1GB. "
             "Try reducing max_length or filtering shorter sequences.");
      }
    }
    for (int s = 0; s < nseq; ++s) {
      const int n = (int)items[s].size();
      const int stride = n + 1;
      std::vector<double>& G = gtab[s];
      G.assign((size_t)(bmax + 1) * stride, 0.0);
      for (int p = n - 1; p >= 0; --p) {
        for (int b = 1; b <= bmax; ++b) {
          const double skip = G[(size_t)b * stride + (p + 1)];
          const double take = utils[s][p] + G[(size_t)(b - 1) * stride + (p + 1)];
          G[(size_t)b * stride + p] = skip > take ? skip : take;
        }
      }
    }
  }

  inline double bound_at(int s, int pos, int budget) const {
    const int stride = (int)items[s].size() + 1;
    const int b = budget < bmax ? budget : bmax;
    return gtab[s][(size_t)b * stride + pos];
  }

  double table_ub(const StateTable& st, int budget) const {
    double ub = 0.0;
    for (size_t g = 0; g < st.gseq.size(); ++g) {
      const int s = st.gseq[g];
      double best = 0.0;
      for (int i = st.gstart[g]; i < st.gstart[g + 1]; ++i) {
        const double v =
            st.data[i].utility + bound_at(s, st.data[i].end_pos + 1, budget);
        if (v > best) best = v;
      }
      ub += best;
    }
    return ub;
  }

  std::string join_labels(const std::vector<int>& pat) const {
    std::string out;
    for (size_t i = 0; i < pat.size(); ++i) {
      if (i) out += " -> ";
      out += item_labels[pat[i]];
    }
    return out;
  }

  // Total order of the final output: utility desc, length asc, pattern label lex asc.
  // Passing this to std::push_heap makes the heap top the WORST element to evict.
  bool ranks_before(const std::vector<int>& pa, double ua,
                    const std::vector<int>& pb, double ub) const {
    if (ua != ub) return ua > ub;
    if (pa.size() != pb.size()) return pa.size() < pb.size();
    if ((int)item_labels.size() == nitems) {
      return join_labels(pa) < join_labels(pb);
    }
    return std::lexicographical_compare(pa.begin(), pa.end(), pb.begin(), pb.end());
  }
};

struct HeapCmp {
  const SharedProblem* prob;
  bool operator()(const HeapItem& a, const HeapItem& b) const {
    return prob->ranks_before(a.pattern, a.utility, b.pattern, b.utility);
  }
};

// Thread-local search state and output accumulator.
// Never calls any R API so it is safe to run on background std::thread workers.
class Worker {
 public:
  Worker(const SharedProblem& prob_, bool check_interrupt_)
      : prob(prob_),
        check_interrupt(check_interrupt_),
        seq_seen(prob_.nitems, 0),
        seq_best_util(prob_.nitems, 0.0),
        seq_best_ub(prob_.nitems, 0.0),
        cand_seen(prob_.nitems, 0),
        cand_supp(prob_.nitems, 0),
        cand_util(prob_.nitems, 0.0),
        cand_ub(prob_.nitems, 0.0),
        surv_index(prob_.nitems, -1),
        surv_best(prob_.nitems, -1.0) {}

  void process_root(int x, const StateTable& st, double util_sum, int support) {
    if (prob.abort_arena.load(std::memory_order_relaxed)) return;
    const int root_budget = prob.max_len - 1;
    path.assign(1, x);
    if (prob.include_singletons) emit(util_sum, support);
    if (!hit_arena_limit && prob.max_len > 1 &&
        prob.table_ub(st, root_budget) + eps() >= threshold()) {
      node(st);
    }
    path.clear();
  }

  std::vector<Result> results;
  std::vector<int> arena;
  std::vector<HeapItem> heap;
  bool hit_arena_limit = false;

 private:
  const SharedProblem& prob;
  bool check_interrupt;

  // Reusable scratch (allocated once per worker, never per node)
  std::vector<int> seq_seen, seq_touched;
  std::vector<double> seq_best_util, seq_best_ub;
  std::vector<int> cand_seen, cand_supp, cand_list, survivors;
  std::vector<double> cand_util, cand_ub;
  std::vector<int> surv_index;
  std::vector<double> surv_best;
  std::vector<int> surv_touched;
  std::vector<int> path;

  double threshold() const {
    double t = prob.min_util;
    if (prob.use_topk) {
      if ((int)heap.size() >= prob.top_k) {
        t = std::max(t, heap.front().utility);
      }
      const double shared_t = prob.shared_topk_min.load(std::memory_order_relaxed);
      if (shared_t > t) t = shared_t;
    }
    return t;
  }

  // Relative slack: an absolute 1e-12 stops covering an ulp once utilities exceed
  // ~1e4, and a bound that rounds one ulp below a real descendant would drop it.
  double eps() const {
    const double t = threshold();
    return 1e-9 * std::max(1.0, std::fabs(t));
  }

  void emit(double utility, int support) {
    if (support < prob.min_support) return;  // never let these raise the Top-K threshold
    const double t = threshold();
    if (utility + 1e-9 * std::max(1.0, std::fabs(t)) < t) return;

    if (prob.use_topk) {
      HeapCmp cmp{&prob};
      HeapItem hi;
      hi.pattern = path;
      hi.utility = utility;
      hi.support = support;
      heap.push_back(std::move(hi));
      std::push_heap(heap.begin(), heap.end(), cmp);
      if ((int)heap.size() > prob.top_k) {
        std::pop_heap(heap.begin(), heap.end(), cmp);
        heap.pop_back();
      }
      if ((int)heap.size() == prob.top_k) {
        double cur = prob.shared_topk_min.load(std::memory_order_relaxed);
        const double cand = heap.front().utility;
        while (cand > cur &&
               !prob.shared_topk_min.compare_exchange_weak(
                   cur, cand, std::memory_order_relaxed)) {}
      }
    } else {
      const int off = (int)arena.size();
      arena.insert(arena.end(), path.begin(), path.end());
      results.push_back(Result{off, (int)path.size(), utility, support});
      if (arena.size() * sizeof(int) > kMaxArenaBytes) {
        hit_arena_limit = true;
        prob.abort_arena.store(true, std::memory_order_relaxed);
      }
    }
  }

  void node(const StateTable& st) {
    if (check_interrupt) checkUserInterrupt();
    if (hit_arena_limit || prob.abort_arena.load(std::memory_order_relaxed)) return;

    const int L = (int)path.size();
    if (L >= prob.max_len) return;
    const int budget = prob.max_len - L - 1;  // slots left AFTER appending one item

    // ---- one walk per sequence scores every candidate at once ----------------
    cand_list.clear();
    for (size_t g = 0; g < st.gseq.size(); ++g) {
      const int s = st.gseq[g];
      const std::vector<int>& it = prob.items[s];
      const std::vector<double>& ut = prob.utils[s];
      const int n = (int)it.size();
      const int gb = st.gstart[g], ge = st.gstart[g + 1];

      seq_touched.clear();
      int ptr = gb;
      for (int p = 0; p < n; ++p) {
        // best state with end_pos < p; valid because the frontier is sorted and
        // its utilities increase with end_pos.
        while (ptr < ge && st.data[ptr].end_pos < p) ++ptr;
        if (ptr == gb) continue;

        const int x = it[p];
        const double val = st.data[ptr - 1].utility + ut[p];
        const double vub = val + prob.bound_at(s, p + 1, budget);
        if (seq_seen[x] == 0) {
          seq_seen[x] = 1;
          seq_best_util[x] = val;
          seq_best_ub[x] = vub;
          seq_touched.push_back(x);
        } else {
          // val and vub are maximised independently: they need not come from the
          // same position p, and each is a valid per-sequence max on its own.
          if (val > seq_best_util[x]) seq_best_util[x] = val;
          if (vub > seq_best_ub[x]) seq_best_ub[x] = vub;
        }
      }
      // accumulate in ascending sequence order, matching the legacy summation order
      for (size_t t = 0; t < seq_touched.size(); ++t) {
        const int x = seq_touched[t];
        if (cand_seen[x] == 0) {
          cand_seen[x] = 1;
          cand_list.push_back(x);
        }
        cand_util[x] += seq_best_util[x];
        cand_ub[x] += seq_best_ub[x];
        cand_supp[x] += 1;
        seq_seen[x] = 0;
      }
    }
    if (cand_list.empty()) return;

    std::sort(cand_list.begin(), cand_list.end(), [this](int a, int b) {
      if (cand_ub[a] != cand_ub[b]) return cand_ub[a] > cand_ub[b];
      return a < b;
    });

    survivors.clear();
    for (size_t i = 0; i < cand_list.size(); ++i) {
      const int x = cand_list[i];
      // Emission is gated on the pattern's own utility, recursion on its upper
      // bound. These are different predicates and must not be merged.
      path.push_back(x);
      emit(cand_util[x], cand_supp[x]);
      path.pop_back();
      if (hit_arena_limit) break;

      // Support is monotone non-increasing down the tree, so a child below
      // min_support cannot have a qualifying descendant.
      if (cand_supp[x] < prob.min_support) continue;
      if (cand_ub[x] + eps() >= threshold()) survivors.push_back(x);
    }

    // Release the accumulators before recursing; children reuse the same arrays.
    for (size_t i = 0; i < cand_list.size(); ++i) {
      const int x = cand_list[i];
      cand_seen[x] = 0;
      cand_util[x] = 0.0;
      cand_ub[x] = 0.0;
      cand_supp[x] = 0;
    }
    cand_list.clear();

    if (hit_arena_limit || survivors.empty()) return;

    int ns = (int)survivors.size();
    std::vector<Builder> bd(ns);  // local: `survivors` itself is not safe to read below
    surv_best.assign(ns, -1.0);
    for (int j = 0; j < ns; ++j) {
      bd[j].item = survivors[j];
      surv_index[survivors[j]] = j;
    }

    for (size_t g = 0; g < st.gseq.size(); ++g) {
      const int s = st.gseq[g];
      const std::vector<int>& it = prob.items[s];
      const std::vector<double>& ut = prob.utils[s];
      const int n = (int)it.size();
      const int gb = st.gstart[g], ge = st.gstart[g + 1];

      surv_touched.clear();
      int ptr = gb;
      for (int p = 0; p < n; ++p) {
        while (ptr < ge && st.data[ptr].end_pos < p) ++ptr;
        if (ptr == gb) continue;

        const int j = surv_index[it[p]];
        if (j < 0) continue;
        const double val = st.data[ptr - 1].utility + ut[p];
        if (surv_best[j] < 0.0) {
          // first touch in this sequence: open a group
          surv_best[j] = val;
          surv_touched.push_back(j);
          bd[j].gstart.push_back((int)bd[j].data.size());
          bd[j].gseq.push_back(s);
          bd[j].data.push_back(State{p, val});
        } else if (val > surv_best[j]) {
          // running max in ascending position order == Pareto frontier
          surv_best[j] = val;
          bd[j].data.push_back(State{p, val});
        }
      }
      for (size_t t = 0; t < surv_touched.size(); ++t)
        surv_best[surv_touched[t]] = -1.0;
    }

    // Clear the whole map before recursing, not one entry per iteration: a child
    // node reads surv_index while materializing its own states, and would
    // otherwise pick up our entries for items it does not track.
    for (int j = 0; j < ns; ++j) surv_index[bd[j].item] = -1;

    for (int j = 0; j < ns; ++j) {
      if (hit_arena_limit || prob.abort_arena.load(std::memory_order_relaxed)) break;
      bd[j].gstart.push_back((int)bd[j].data.size());

      StateTable child;
      child.data.swap(bd[j].data);
      child.gstart.swap(bd[j].gstart);
      child.gseq.swap(bd[j].gseq);

      path.push_back(bd[j].item);
      node(child);
      path.pop_back();
    }
  }
};

struct RootJob {
  int item;
  StateTable st;
  double util_sum;
  int support;
};

}  // namespace

class HUSPM {
 public:
  HUSPM(const IntegerVector& seq, const IntegerVector& item,
        const NumericVector& utility, const CharacterVector& item_labels,
        int n_sequences, int n_items, double min_utility, int top_k_,
        int max_length, int min_support_, bool include_singletons_)
      : prob(seq, item, utility, item_labels, n_sequences, n_items, min_utility,
             top_k_, max_length, min_support_, include_singletons_) {}

  void run() {
    // Occurrence lists. Built by ascending (sequence, position), so each list is
    // already sorted by sequence and then by position.
    std::vector<std::vector<std::pair<int, int>>> occ(prob.nitems);
    for (int s = 0; s < prob.nseq; ++s) {
      const int n = (int)prob.items[s].size();
      for (int p = 0; p < n; ++p) occ[prob.items[s][p]].push_back(std::make_pair(s, p));
    }

    const int root_budget = prob.max_len - 1;
    const double root_eps = 1e-9 * std::max(1.0, std::fabs(prob.min_util));

    std::vector<RootJob> root_jobs;
    for (int x = 0; x < prob.nitems; ++x) {
      if (occ[x].empty()) continue;

      StateTable st;
      double util_sum = 0.0;
      int support = 0;
      size_t i = 0;
      while (i < occ[x].size()) {
        const int s = occ[x][i].first;
        st.gstart.push_back((int)st.data.size());
        st.gseq.push_back(s);
        // Pareto frontier of a singleton = running max of its own utilities.
        double best = -1.0;
        size_t k = i;
        while (k < occ[x].size() && occ[x][k].first == s) {
          const int p = occ[x][k].second;
          const double v = prob.utils[s][p];
          if (v > best) {
            best = v;
            st.data.push_back(State{p, v});
          }
          ++k;
        }
        util_sum += best;
        ++support;
        i = k;
      }
      st.gstart.push_back((int)st.data.size());

      if (support < prob.min_support) continue;
      if (!prob.include_singletons && prob.max_len <= 1) continue;

      // table_ub() already includes st.data[i].utility (i.e. util_sum), so do not
      // add util_sum again.
      const double ub = (prob.max_len > 1) ? prob.table_ub(st, root_budget) : util_sum;
      if (ub + root_eps < prob.min_util) continue;

      root_jobs.push_back(RootJob{x, std::move(st), util_sum, support});
    }

    if (root_jobs.empty()) return;

    const size_t n_jobs = root_jobs.size();
    unsigned int hw = std::thread::hardware_concurrency();
    const size_t max_threads = static_cast<size_t>(hw > 0 ? hw : 2);
    const size_t n_threads = std::min(n_jobs, max_threads);

    if (n_threads <= 1) {
      Worker w(prob, /*check_interrupt=*/true);
      for (size_t j = 0; j < n_jobs; ++j) {
        w.process_root(root_jobs[j].item, root_jobs[j].st,
                       root_jobs[j].util_sum, root_jobs[j].support);
        if (w.hit_arena_limit) {
          stop("Excessive memory usage in exhaustive mining: "
               "pattern arena exceeds 500MB. "
               "Use the 'top_k' parameter to limit the number of output patterns.");
        }
      }
      results.swap(w.results);
      arena.swap(w.arena);
      heap.swap(w.heap);
      return;
    }

    std::atomic<size_t> next_job{0};
    std::vector<Worker> workers;
    workers.reserve(n_threads);
    for (size_t t = 0; t < n_threads; ++t) {
      workers.emplace_back(prob, /*check_interrupt=*/false);
    }

    std::vector<std::thread> threads;
    threads.reserve(n_threads);
    for (size_t t = 0; t < n_threads; ++t) {
      threads.emplace_back([&workers, &root_jobs, &next_job, n_jobs, t, this]() {
        Worker& w = workers[t];
        while (!prob.abort_arena.load(std::memory_order_relaxed)) {
          const size_t j = next_job.fetch_add(1, std::memory_order_relaxed);
          if (j >= n_jobs) break;
          w.process_root(root_jobs[j].item, root_jobs[j].st,
                         root_jobs[j].util_sum, root_jobs[j].support);
        }
      });
    }
    for (auto& th : threads) {
      if (th.joinable()) th.join();
    }

    if (prob.abort_arena.load(std::memory_order_relaxed)) {
      stop("Excessive memory usage in exhaustive mining: "
           "pattern arena exceeds 500MB. "
           "Use the 'top_k' parameter to limit the number of output patterns.");
    }

    HeapCmp cmp{&prob};
    for (auto& w : workers) {
      if (prob.use_topk) {
        for (auto& item : w.heap) {
          heap.push_back(std::move(item));
          std::push_heap(heap.begin(), heap.end(), cmp);
          if ((int)heap.size() > prob.top_k) {
            std::pop_heap(heap.begin(), heap.end(), cmp);
            heap.pop_back();
          }
        }
      } else {
        const size_t new_arena_size = arena.size() + w.arena.size();
        if (new_arena_size * sizeof(int) > kMaxArenaBytes) {
          stop("Excessive memory usage in exhaustive mining: "
               "pattern arena exceeds 500MB. "
               "Use the 'top_k' parameter to limit the number of output patterns.");
        }
        const int offset = (int)arena.size();
        for (const auto& res : w.results) {
          Result shifted = res;
          shifted.offset += offset;
          results.push_back(shifted);
        }
        arena.insert(arena.end(), w.arena.begin(), w.arena.end());
      }
    }
  }

  DataFrame to_dataframe() {
    std::vector<std::string> pats;
    std::vector<int> lens, sups;
    std::vector<double> us;

    if (prob.use_topk) {
      HeapCmp cmp{&prob};
      std::sort(heap.begin(), heap.end(), cmp);
      for (size_t i = 0; i < heap.size(); ++i) {
        pats.push_back(join(heap[i].pattern));
        lens.push_back((int)heap[i].pattern.size());
        us.push_back(heap[i].utility);
        sups.push_back(heap[i].support);
      }
    } else {
      const int* arena_p = arena.empty() ? NULL : &arena[0];
      std::sort(results.begin(), results.end(),
                [arena_p](const Result& a, const Result& b) {
                  if (a.utility != b.utility) return a.utility > b.utility;
                  if (a.length != b.length) return a.length < b.length;
                  return std::lexicographical_compare(
                      arena_p + a.offset, arena_p + a.offset + a.length,
                      arena_p + b.offset, arena_p + b.offset + b.length);
                });
      for (size_t i = 0; i < results.size(); ++i) {
        pats.push_back(join(results[i].offset, results[i].length));
        lens.push_back(results[i].length);
        us.push_back(results[i].utility);
        sups.push_back(results[i].support);
      }
    }

    const int m = (int)pats.size();
    CharacterVector pattern_id(m);
    IntegerVector length(m), support(m);
    NumericVector util(m);
    for (int i = 0; i < m; ++i) {
      pattern_id[i] = pats[i];
      length[i] = lens[i];
      util[i] = us[i];
      support[i] = sups[i];
    }
    return DataFrame::create(_["pattern_id"] = pattern_id, _["length"] = length,
                             _["utility"] = util, _["support"] = support,
                             _["stringsAsFactors"] = false);
  }

 private:
  SharedProblem prob;
  std::vector<Result> results;
  std::vector<int> arena;
  std::vector<HeapItem> heap;

  std::string join(const std::vector<int>& v) const {
    std::string s;
    for (size_t i = 0; i < v.size(); ++i) {
      if (i) s += ',';
      s += std::to_string(v[i]);
    }
    return s;
  }

  std::string join(int off, int len) const {
    std::string s;
    for (int i = 0; i < len; ++i) {
      if (i) s += ',';
      s += std::to_string(arena[off + i]);
    }
    return s;
  }
};

// [[Rcpp::export]]
DataFrame huspm_cpp(IntegerVector seq, IntegerVector item, NumericVector utility,
                    int n_sequences, int n_items, double min_utility,
                    int top_k = 0, int max_length = 5, int min_support = 1,
                    bool include_singletons = true,
                    CharacterVector item_labels = CharacterVector::create()) {
  if (seq.size() != item.size() || seq.size() != utility.size())
    stop("seq, item, utility must have equal length.");
  if (n_sequences < 1 || n_items < 1)
    stop("n_sequences and n_items must be positive.");
  if (max_length < 1) stop("max_length must be >= 1.");
  if (min_support < 1) stop("min_support must be >= 1.");
  if (top_k < 0) stop("top_k must be >= 0.");
  if (!R_finite(min_utility) || min_utility < 0)
    stop("min_utility must be finite and non-negative.");
  if (item_labels.size() != 0 && item_labels.size() != n_items)
    stop("item_labels must be empty or have length n_items.");

  for (int i = 0; i < seq.size(); ++i) {
    if (seq[i] < 0 || seq[i] >= n_sequences) stop("Invalid sequence id.");
    if (item[i] < 0 || item[i] >= n_items) stop("Invalid item id.");
    if (!R_finite(utility[i]) || utility[i] <= 0)
      stop("Utilities must be finite and strictly positive.");
  }

  HUSPM miner(seq, item, utility, item_labels, n_sequences, n_items, min_utility,
              top_k, max_length, min_support, include_singletons);
  miner.run();
  return miner.to_dataframe();
}
