# PilotDB — Deep Analysis & Research Report

**Paper:** "PilotDB: Database-Agnostic Online Approximate Query Processing with A Priori Error Guarantees" — Zhu et al., ACM SIGMOD/PODS 2025

---

## 1. What PilotDB Is

PilotDB is a **middleware system** for **online approximate query processing (AQP)** that sits between the user and any standard relational database. It intercepts SQL aggregate queries, rewrites them to run on sampled data, and returns approximate results with **mathematically guaranteed error bounds** — all without requiring any offline pre-computation, materialized samples, or modifications to the underlying database engine.

Three supported backends: **PostgreSQL**, **DuckDB**, and **SQL Server**.

Claimed speedups: up to **126x** over exact query execution.

---

## 2. Core Idea: Two-Stage Approximate Query Processing (TAQA)

The fundamental insight is that you cannot know how much data to sample *before* you've seen some of the data. PilotDB solves this chicken-and-egg problem with a **two-stage adaptive** approach:

### Stage 1 — The Pilot Query

Run the aggregate query on a **small fixed-rate sample** (default: 5% of the largest table, using block/page-level sampling). This is cheap. The purpose is **not** to get the final answer — it is to collect **summary statistics** about the data distribution:

- Per-page **sum** of each aggregated column
- Per-page **count** of rows (page size)
- Per-page **mean** and **standard deviation**
- Number of pages sampled

These statistics tell us how noisy the data is. High variance means we need more data; low variance means a small sample suffices.

### Stage 2 — The Sampling Query

Using the pilot statistics, PilotDB **solves for the minimum sampling rate** that guarantees the user's requested error bound (e.g., "5% relative error with 95% confidence"). If the required rate is less than 100%, it rewrites the original query with a `TABLESAMPLE` clause at that rate, executes it, and scales the results by `1/sample_rate`. If the required rate is >= 100%, it falls back to the exact query.

### Why Two Stages?

A single-stage approach would require either:
- A **fixed sample size** chosen in advance (no guarantee it's enough), or
- A **conservative worst-case bound** (wastes resources by over-sampling).

The two-stage approach is adaptive: the pilot provides just enough information to make an **optimal, data-driven decision** about how much more data is needed. The pilot cost is small relative to the savings.

---

## 3. Block Sampling with A Priori Guarantees (BSAP)

PilotDB uses **block (page-level) sampling** rather than row-level sampling:

| DBMS       | Page ID Extraction                              | Sampling Clause             |
|------------|--------------------------------------------------|-----------------------------|
| PostgreSQL | `(ctid::text::point)[0]::int`                   | `TABLESAMPLE SYSTEM(rate)`  |
| DuckDB     | `floor(rowid / 2048)`                            | `TABLESAMPLE SYSTEM(rate%)` |
| SQL Server | `%%physloc%%` parsed via `sys.fn_PhysLocCracker` | `TABLESAMPLE(rate PERCENT)` |

**Why blocks instead of rows?**

1. **Efficiency**: Database engines read data in pages (typically 8 KB). Block sampling avoids random I/O — you either read a whole page or skip it entirely.
2. **Statistical treatment**: Each page becomes a "super-observation." The pilot query computes per-page aggregates (sum, count), then treats these page-level statistics as i.i.d. samples to apply the Central Limit Theorem.
3. **Database-native**: All three backends support `TABLESAMPLE SYSTEM`, which does block sampling natively.

The pilot query rewrites the original SQL to:
- Add a `page_id` column derived from the physical location
- Group by `(original_group_cols, page_id)` instead of just the original group columns
- Compute `SUM(col)`, `COUNT(*)`, etc. per page
- Apply `TABLESAMPLE SYSTEM` at the pilot rate

---

## 4. Mathematical Framework: Error Bounds

### 4.1 User Contract

The user provides two parameters:

- **`error` (ε)**: Maximum acceptable **relative error** (e.g., 0.05 = 5%)
- **`failure_probability` (α)**: Maximum acceptable probability that the error exceeds ε (e.g., 0.05 = 5%)

**Guarantee**: With probability at least `(1 − α)`, the approximate result is within `ε` relative error of the true result.

### 4.2 Bonferroni Correction for Multiple Estimates

A single query may produce multiple aggregate values (e.g., `AVG(a), SUM(b), COUNT(*)` across several groups). If we have `n_est` total parameters to estimate, we need the **joint** failure probability to stay below α. PilotDB uses a multiplicative Bonferroni-style correction:

```
fp_individual = 1 − (1 − α)^(1 / n_est)
```

where `n_est = n_groups × (n_page_stats × 3 + page_size_stats × 2 + 1)`:
- For each page-level statistic column: 3 failure probability "slots" are consumed (one for the std upper bound, one for the mean lower bound, one for the sample rate computation)
- For page-size/count statistics: 2 slots
- Plus 1 for each group's Bernoulli count bound

This ensures that even with many simultaneous estimates, the overall failure probability stays below the user-specified α.

### 4.3 Confidence Intervals from Pilot Data

Three statistical distributions are used, each for a different purpose:

#### (a) Mean confidence interval — Student's t-distribution

Given pilot sample of size `n` with sample mean `x̄` and sample std `s`:

```
μ_LB = x̄ − t_{1−α, n−1} · s / √n      (lower bound)
μ_UB = x̄ + t_{1−α, n−1} · s / √n      (upper bound)
```

where `t_{1−α, n−1}` is the `(1−α)` quantile of the t-distribution with `(n−1)` degrees of freedom. The t-distribution is used (rather than the normal) because the population variance is unknown and estimated from the pilot.

#### (b) Standard deviation confidence interval — Chi-squared distribution

```
σ_LB = s · √[(n − 1) / χ²_{1−α, n−1}]      (lower bound)
σ_UB = s · √[(n − 1) / χ²_{α, n−1}]         (upper bound)
```

where `χ²_{p, k}` is the `p`-quantile of the chi-squared distribution with `k` degrees of freedom. This gives a confidence interval on the true population standard deviation.

#### (c) Population size confidence interval — Normal distribution (Bernoulli model)

When we sample pages with rate `p`, the observed count `n` follows a Binomial distribution. For the true population size `N`:

```
Solve: p²·N² − (2p·n + z²·p(1−p))·N + n² = 0
```

where `z = Φ⁻¹(1 − α)` (standard normal quantile). This is a quadratic in `N` solved via:

```
N = [−b ± √(b² − 4ac)] / 2a
```

yielding `N_LB` (lower root) and `N_UB` (upper root).

### 4.4 Required Sample Size Formula

The core formula that drives the second stage. For a **mean-type** statistic (e.g., page-level sum mean), the required **sample size** to achieve relative error `ε` is:

```
n_required = (z_{1−α/2} · σ_UB / (ε · μ_LB))²
```

Where:
- `z_{1−α/2}` = standard normal quantile (two-sided)
- `σ_UB` = upper confidence bound on std (from chi-squared, Section 4.3b)
- `μ_LB` = lower confidence bound on mean (from t-distribution, Section 4.3a)
- `ε` = target relative error

**Intuition**: Large variance (`σ_UB` large) or small mean (`μ_LB` small, relative error is harder) means more samples needed. The formula is conservative — it uses the *worst-case* (upper bound) variance and *worst-case* (lower bound) mean from the confidence intervals, so the guarantee holds even if the pilot estimates were slightly off.

### 4.5 Converting Sample Size to Sample Rate

Once we have `n_required`, we convert it to a **sampling rate** `p` relative to the estimated population size `N_LB`:

```
Solve: (N_LB² + z²·N_LB)·p² − (2·N_LB·n_required + z²·N_LB)·p + n_required² = 0
```

Take the larger root as the required sampling rate. This accounts for the randomness of block sampling (we don't get exactly `p·N` pages).

### 4.6 Bernoulli Count Sample Rate

For **COUNT/page-size** statistics (where we're estimating a total count rather than a mean), the required sample rate has a simpler closed-form:

```
p = 1 / (1 + ε² · N_LB / z²_{1−α/2})
```

This comes from the Bernoulli proportion confidence interval inverted to solve for the rate.

### 4.7 Final Rate Selection

The final sample rate is the **maximum** over all statistics and all groups:

```
final_rate = max(rate_for_stat_i_in_group_j)  for all i, j
```

We must satisfy *all* error constraints simultaneously, so the most demanding statistic dictates the rate.

---

## 5. Error Propagation: From Query-Level to Page-Level

The user specifies error on the **final aggregate** (e.g., "AVG(price) within 5%"). But the system estimates **page-level** statistics (page sums, page counts). The error propagation formulas translate one to the other.

### 5.1 SUM aggregation

A SUM query `S = Σ page_sum_i` has relative error determined by the page-sum mean and variance. The page-level error requirement:

```
ε_page = min(1 − √(1 − ε),  √(1 + ε) − 1)
```

Both `page_sum` and `n_page` (number of pages) must meet this bound.

**Derivation sketch**: If the estimated number of pages is `N̂ = N(1 ± δ)` and the estimated mean page sum is `μ̂ = μ(1 ± δ)`, then the estimated total `Ŝ = N̂ · μ̂ = Nμ(1 ± δ)²`. For the relative error on S to be ≤ ε, we need `(1 ± δ)² ∈ [1 − ε, 1 + ε]`, giving `δ ≤ min(1 − √(1−ε), √(1+ε) − 1)`.

### 5.2 AVG aggregation

An AVG query `A = SUM(col) / COUNT(*)` involves both numerator and denominator. Page-level error:

```
ε_page = ε / (2 − ε)
```

Both `page_sum` (numerator) and `page_size` (denominator) must meet this bound.

**Derivation sketch**: If numerator estimate is `S(1 ± δ)` and denominator is `C(1 ± δ)`, then the ratio estimate is `(S/C) · (1 ± δ)/(1 ± δ)`. In the worst case, `(1+δ)/(1−δ) ≈ 1 + 2δ` for small δ. Setting `2δ/(1−δ) = ε` gives `δ = ε/(2−ε)`.

### 5.3 COUNT aggregation

Same as SUM — a count is a sum of 1s:

```
ε_page = min(1 − √(1 − ε),  √(1 + ε) − 1)
```

Applies to `page_size` and `n_page`.

### 5.4 Division (ratio queries like SUM(a)/SUM(b))

Two-level propagation:
1. First, convert ratio error to per-SUM error: `ε_sum = ε / (2 − ε)`
2. Then apply SUM formula: `ε_page = min(1 − √(1 − ε_sum), √(1 + ε_sum) − 1)`

---

## 6. Query Rewriting Pipeline

### 6.1 Pilot Rewriter (`pilot_engine/rewriter/pilot.py`)

Transforms the original query into a pilot query:

1. **Parse** the SQL using `sqlglot`
2. **Identify** aggregate functions (SUM, AVG, COUNT) and their columns
3. **Extract** the largest table (for sampling)
4. **Add** a page_id column from physical row locations
5. **Rewrite** aggregates:
   - `AVG(col)` → becomes `SUM(col)` (numerator) + `COUNT(*)` (denominator) at page level
   - `SUM(col)` → stays as `SUM(col)` at page level
   - `COUNT(*)` → stays as `COUNT(*)` at page level
6. **Add** `GROUP BY page_id` (plus original group-by columns)
7. **Insert** `TABLESAMPLE SYSTEM({sampling_method})` on the largest table
8. **Remove** LIMIT, OFFSET, ORDER BY (irrelevant for pilot statistics)
9. **Handle** edge cases: CTEs, subqueries in WHERE, JOINs, HAVING clauses

### 6.2 Sampling Rewriter (`pilot_engine/rewriter/sampling.py`)

Transforms the original query into the second-stage sampling query:

1. **Add** `TABLESAMPLE SYSTEM({sampling_method})` on the largest table
2. **Scale** aggregates by dividing by `{sample_rate}`:
   - `SUM(col)` → `SUM(col) / {sample_rate}`
   - `COUNT(*)` → `COUNT(*) / {sample_rate}`
   - `AVG(col)` remains as-is (ratio is invariant to sampling rate)
3. **Handle** HAVING clauses (adjust thresholds by sample rate)
4. **Handle** subqueries (execute non-sampled subqueries separately)

---

## 7. Execution Flow (`execute.py`)

```
User Query + (ε, α)
       │
       ▼
┌─────────────────────┐
│  Parse & Identify    │  ← sqlglot parses SQL, finds tables, columns, aggregates
│  Aggregate Structure │
└──────────┬──────────┘
           │
           ▼
┌─────────────────────┐
│  STAGE 1: Pilot      │  ← Rewrite query with page_id grouping
│  Execute at 5% rate  │  ← Run on small sample
│  Collect per-page    │  ← Get mean, std, count per page per group
│  statistics          │
└──────────┬──────────┘
           │
           ▼
┌─────────────────────┐
│  Error Propagation   │  ← Convert query-level ε to page-level ε
│  + Bonferroni        │  ← Distribute α across all estimates
│  + Sample Size Calc  │  ← Compute n_required for each statistic
│  + Rate Conversion   │  ← Convert n_required to sampling rate
│  → final_rate        │
└──────────┬──────────┘
           │
     ┌─────┴──────┐
     │             │
  rate < 1     rate ≥ 1
     │             │
     ▼             ▼
┌──────────┐  ┌──────────┐
│ STAGE 2: │  │ Run exact │
│ Sample at│  │ query     │
│ final_   │  │ (no       │
│ rate,    │  │ speedup)  │
│ scale by │  │           │
│ 1/rate   │  │           │
└──────────┘  └──────────┘
     │             │
     └──────┬──────┘
            ▼
   Return approximate
   (or exact) result
```

---

## 8. Database-Specific Optimizations

### PostgreSQL
- **Cost-based fallback**: Before running the pilot, PilotDB runs `EXPLAIN` on both the exact and pilot queries. If the pilot query's estimated cost exceeds 5% of the exact query cost, it skips approximation and runs exact (the overhead wouldn't be worth it).

### SQL Server
- **Index seek detection**: Parses the XML query plan looking for `ClusteredIndex Seek` operators. If a large proportion of the query uses efficient index seeks, the exact query is already fast enough — skip approximation.
- **Cache clearing**: Uses `DBCC DROPCLEANBUFFERS` and `DBCC FREEPROCCACHE` between experiments for accurate benchmarking.

### DuckDB
- **Embedded mode**: No network overhead (in-process database).
- **Synthetic page IDs**: DuckDB doesn't expose physical page IDs, so PilotDB synthesizes them with `floor(rowid/2048)`, grouping every 2048 rows into a "virtual page."

---

## 9. Project Structure Summary

```
pilotdb/
├── __init__.py                    # Public API: connect(), run(), close()
├── execute.py                     # Two-stage orchestration, timing, logging
├── query.py                       # Query dataclass (sql, error, prob, tables)
├── pilot_engine/
│   ├── commons.py                 # Constants (operator names, DBMS names)
│   ├── error_bounds.py            # All statistical formulas (270 lines)
│   ├── utils.py                   # Error propagation formulas (157 lines)
│   └── rewriter/
│       ├── pilot.py               # Pilot query SQL rewriter (772 lines)
│       └── sampling.py            # Sampling query SQL rewriter (345 lines)
├── db_driver/
│   ├── driver.py                  # Unified DB interface
│   ├── duckdb_utils.py            # DuckDB connection/execution
│   ├── postgres_utils.py          # PostgreSQL connection + cost check
│   └── sqlserver_utils.py         # SQL Server connection + plan check
└── utils/
    ├── timer.py                   # Performance measurement
    ├── path.py                    # File path helpers
    └── utils.py                   # Logging, result dumping
```

**Key Dependencies**: `scipy` (t, chi2, norm distributions), `sqlglot` (SQL parsing/rewriting), `numpy`/`pandas` (data handling), `psycopg2`/`pyodbc`/`duckdb` (database drivers).

---

## 10. Summary of Key Mathematical Ideas

| Concept | Formula | Purpose |
|---|---|---|
| Required sample size | `n = (z·σ_UB / (ε·μ_LB))²` | How many page-level samples are needed |
| Mean CI (t-dist) | `x̄ ± t_{1−α,n−1} · s/√n` | Bound the true mean from pilot data |
| Std CI (chi-sq) | `s·√[(n−1)/χ²_{α,n−1}]` | Bound the true std from pilot data |
| Population size CI | Quadratic in N via Binomial model | Bound true page count from sampled count |
| Bonferroni | `fp = 1 − (1−α)^{1/n_est}` | Split failure prob across all estimates |
| SUM error propagation | `δ = min(1−√(1−ε), √(1+ε)−1)` | Convert aggregate ε to page-level ε |
| AVG error propagation | `δ = ε/(2−ε)` | Convert AVG ε to page-level ε |
| Bernoulli count rate | `p = 1/(1 + ε²·N_LB/z²)` | Direct rate formula for count stats |
| Final rate | `max over all stats and groups` | Most demanding statistic dictates rate |

The entire system rests on a clean mathematical chain: **user error → page-level error (propagation) → required sample size (CLT + confidence intervals) → sampling rate (Bernoulli model) → execute and scale**. Each step is conservative (uses worst-case bounds from confidence intervals), which is how the *a priori* guarantee is achieved — the system may over-sample slightly, but it will never under-deliver on accuracy.
