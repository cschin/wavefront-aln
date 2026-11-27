# Changelog

## 0.3.2

Same alignments as 0.3.0 and 0.3.1, edit for edit.

### Performance

- **No backtrace store.** The per-layer hash maps of 0.3.1 are gone. The predecessor of an anchor
  `(k, y, layer)` is found from the wavefront rows when the backtrace needs it: an insertion or
  deletion anchor was first reached at the lowest score whose cell on `k` holds `y`, and its edge
  is recomputed from the rows that cell was set from (`insert_edge`, `delete_edge`, `match_edge`,
  the same functions `next()` uses); a match anchor was first reached either where `next()` set
  the cell (its edge) or where the extension moved a cell to `y` (from the cell's value before
  the extension). This is the first edge offered for the anchor, which is what the maps kept, so
  every backtrace is unchanged.
- The one thing the forward pass needed the maps for, "has this match anchor been reached
  before" (`next()` sets a match cell only if not), is a bitset over `y` per diagonal
  (`MatchSeen`), allocated when a diagonal first gets a bit and reused per thread.
- The three edge functions are inlined into `next()` (`#[inline(always)]`): left as calls they
  were 16% of the mapping CPU in PANGEA; inlined, 2.8% less time.
- `rustc-hash` is now a dev-dependency (only `src/reference.rs` uses it).

### Changed

- `new` / `new_with_capacity` assert that the mismatch and extension penalties are positive and
  the open penalty non-negative: the backtrace reads an edge from rows of lower scores, which a
  zero mismatch or extension penalty would make the current score (the WFA does not handle zero
  penalties in any case).

### Tests

- `row_backtrace_matches_reference_hard_cases`: 60,000 more pairs against the 0.3.0
  implementation (3,000 in a debug build): low-complexity sequence where equal-score paths are
  common, long indels (up to 300 bp), 1-3 kb pairs, flank-like tails, bands of 4-384 so that
  `reduce()` prunes, penalties 4/5/1, 4/6/2, 2/3/1, 3/0/1, 1/1/1, score budgets 8-2048. Same
  step result, score, backtrace strings and greedy extension on every pair.

Measured in PANGEA's `reads map-align` (HiFi reads on their haplotig, 10% of HG004, Xeon 8375C,
32 threads): mapping phase 31.9-32.0 -> 29.2 s, CPU 1,013 -> 927 s, peak memory 9.0 -> 7.5 GB, the
same records; on an Apple M5 Pro (5%, 18 threads) 12.6-13.1 -> 10.8-11.5 s. Inlining the edge
functions: 28.1-28.2 -> 27.4 s (x86-64-v3 builds), M5 11.3-11.6 -> 10.3-11.1 s.

## 0.3.1

Faster, same alignments: `src/reference.rs` keeps the 0.3.0 implementation, test-only, and
`src/differential_tests.rs` requires the same step result, score, backtrace and greedy extension on
40,000 random pairs (4,000 in a debug build). No API change.

### Performance

- **Score rows sized to their band.** A score row of a layer covers only the diagonals of that
  score's range (was `t_len + q_len + 3` u32 per score and layer, filled with SENTINEL). A row is
  widened, keeping its values, if a later `set_y` or `set_range` reaches outside it; a diagonal
  outside a row reads as `None`.
- **Scratch reused per thread.** The row arena, the range list and the backtrace maps go back to a
  thread-local scratch when `WaveFronts` drops. `kdist` is filled only when `reduce()` needs it.
- **Backtrace: one map per layer, `u64 -> u64`.** The key is the anchor's `(k, y)` in one u64; the
  value packs the predecessor as its `y`, its diagonal offset (-1, 0, +1) and its layer. Was one
  `FxHashMap<(i32, u32, AlnLayer), ((i32, u32, AlnLayer), i32)>`: tuple hashing and 28-byte
  entries, against one multiply and 16 bytes. The stored edge score is gone: it was read only by
  the update-if-lower in `step_one`, which never fired (edges are added in non-decreasing score
  order, so the first stored is the lowest).
- **No regrowth from empty after a large alignment.** A map that grew past 2,048 buckets is replaced
  in the scratch by one pre-sized to 1,024 entries; before, the next alignment grew one from empty,
  rehashing up to nine times.
- **`set_y` is one store when the row covers the diagonal**, which every call from `next` and
  `advance` does (`set_range` makes the row first); only otherwise does it go through
  `ensure_row`. The match-layer insert in `next` uses one map lookup (`entry`) instead of
  `contains_key` then `entry`.

Measured in PANGEA's `reads map-align` (HiFi reads on their haplotig, HG004): the first two items
take the align loop from 19.3 to 17.0 s (5% of the reads, Apple M5 Pro, 18 threads); the last three
take the mapping phase from 36.9-37.2 to 31.9-32.0 s (10% of the reads, Xeon 8375C, 32 threads).

## 0.3.0

### Features

- **`greedy_extend_align()` — best-match partial alignment.** New method on `WaveFronts` that returns the alignment ending at the BEST-MATCH ENDPOINT instead of requiring the full alignment to close out at `(t_len, q_len)`. Use case: chain-flank end-extension where the caller wants the alignment to extend as far as possible into a divergent / SV-boundary flank without discarding everything because the end-to-end alignment didn't reach `(t_len, q_len)` under the score budget.

  Behavior:
  - On `ReachEnd`: equivalent to `backtrace()` — the full alignment is the best partial.
  - On `ReachMaxScore` / `Fail` (or any intermediate state): scans the match-layer wavefront and picks the anchor maximizing `min(x, y) - score` (score-discounted progress). The full-score subtraction means each unit of score must pay for itself in progress: a one-mismatch detour is picked only if the post-mismatch advance extends `min(x, y)` by more than `mismatch_penalty`. In a pure-divergent tail (each mismatch advances `min(x,y)` by 1 at cost `mismatch_penalty`), the criterion strictly decreases per step into the tail — so the lowest-score clean endpoint wins.

  Returns `Some((t_aln, q_aln, score, t_consumed, q_consumed))` or `None` if no anchor advanced past the origin. `score` is the gap-affine score of the returned partial. `t_consumed` / `q_consumed` are the non-gap byte counts of the target / query alignment (i.e., bytes actually consumed from the input).

- **`backtrace_from(seed)` — backtrace from arbitrary anchor.** Internal helper factored out of `backtrace()`. The existing `backtrace()` now seeds with the end anchor `(q_len - t_len, q_len, Match)` and delegates; `greedy_extend_align()` seeds with the best-match endpoint and delegates.

### Tests

- `greedy_extend_matches_backtrace_on_reach_end` — on a successful end-to-end alignment, `greedy_extend_align` returns the same alignment as `backtrace`.
- `greedy_extend_recovers_clean_prefix_at_divergent_boundary` — 64 bp clean prefix + 16 bp divergent tail under `max_score = 16`: greedy picks exactly the clean prefix at score 0 (NOT the score-saturated 4-mismatch anchor).
- `greedy_extend_includes_interior_mismatch_when_advance_pays_off` — 32 bp + 1X + 32 bp + 16 bp divergent tail: greedy picks 65 bp at score = `mismatch_penalty` (interior mismatch included because the 32 subsequent matches pull progress far past the mismatch cost).
- `greedy_extend_picks_balanced_progress` — asymmetric divergent tail: greedy picks the clean 32-bp prefix on the shared k=0 diagonal.
- `greedy_extend_on_empty_returns_none` — no wavefront progress → no partial.

## 0.2.1

### Performance

- **`advance()` is now callback-based.** The old signature returned `Vec<(Connection, i32)>` that `step_one()` consumed immediately. The new signature takes `impl FnMut(Connection, i32)` and streams each edge into the caller's sink, eliminating the per-step heap allocation.
- **`backtrace_map` densified.** The `FxHashMap<(i32, u32, AlnLayer), ...>` is replaced by three dense `Vec<Vec<PredEntry>>` (one per layer, outer `[y]`, inner `[k + k_offset]`, with `layer == PRED_NONE` marking absent). Each cell is 16 bytes, so memory is proportional to `q_len × k_width × 3`; hash lookups become direct Vec indexing on the hot path. Every backtrace hit inside `next()` and `step_one()` is now a pointer dereference.
- **`reduce()` scratch buffer reused.** `kdist` is now a `Vec<u32>` field on `WaveFronts` (size `k_width`, sentinel `u32::MAX`). `reduce()` writes into it, reads for the `new_kmin`/`new_kmax` search, then resets only the slots it touched — no per-call allocation.
- **Preallocate `s_k_to_y` and `score_to_k_range` rows upfront.** `WaveFront::new_with_capacity` now eagerly fills `capacity` rows instead of lazily pushing one per score. Removes per-step malloc jitter when the caller provides a meaningful capacity hint.
- **Dependencies pruned.** `rustc-hash` and `simple_logger` removed from `Cargo.toml` — both were only used by the HashMap-era code and the old fixture-only tests.

### Breaking change

- `WaveFronts::backtrace_map` (public field) is removed. The new dense store is private and accessed through `backtrace()`. If downstream code read the field directly, call `backtrace()` instead.

## 0.2.0

### Performance

- **Flat-`Vec` storage for the two hot data structures.** `s_k_to_y` is now a `Vec<Vec<u32>>` (outer indexed by `score`, inner a fixed-width window of size `t_len + q_len + 3` indexed by `k + k_offset`, with sentinel `u32::MAX` for absent). `score_to_k_range` is a `Vec<Option<(i32, i32)>>` indexed by `score`. Both replace `FxHashMap`, removing hash overhead from the inner loop of `next()`, `advance()`, and `reduce()` — the hottest paths in the algorithm. Out-of-window reads (e.g. `k±1` at the boundary) return `None` as before; writes are guaranteed in-window by the existing `x ≤ t_len && y ≤ q_len` guard.
- **`advance()` takes `&[u8]` directly.** `step_one()` passes `target_str.as_bytes()` / `query_str.as_bytes()` once per step instead of shadowing inside the inner loop.
- **Dead code removed.** The `if e.1 > score` branch in the insert/delete blocks (unreachable given monotonic `score`) and the asymmetric `is_none()` guard on the match block collapsed into single `entry(...).or_insert(...)` / `contains_key(...)` calls.

### Bug fixes

- **`reduce()` off-by-one on the upper-bound search.** The farthest-right passing diagonal was silently excluded from the reduced k-range because the half-open upper bound wasn't made exclusive after a passing break. Fixed by `new_kmax += 1` on the passing-break path.
- **`reduce()` collapsed the range when no match-layer entries existed at the current score.** With an empty `kdist` the new-bounds search would drift to a single-cell range and effectively kill the wavefront. `reduce()` now early-returns when `kdist` is empty and leaves the range untouched.
- **`reduce()` could prune the target diagonal `k_end = query_len - target_len`** out of the active range, leaving the algorithm unable to close out the alignment. `reduce()` now always preserves `k_end` in `[new_kmin, new_kmax)`.
- **`step_one()`'s `Fail` heuristic (`min(|k_max|, |k_min|) > max(|t|, |q|)`) fired spuriously on tiny inputs**, causing `"A"` vs `"T"` and single-char empty-vs-nonempty cases to return `Fail` before the cheapest edit was reachable. The heuristic was unsound in general and has been removed; `max_score` remains as the termination safety net.
- **`wfs.score` at `ReachEnd` could overstate the cost of the alignment returned by `backtrace()`** under tight `max_wf_length`. Internal state-layer transitions in the forward DP contributed to the chain cost without producing visible alignment columns. `step_all()` now rescores the returned alignment under gap-affine rules on `ReachEnd` and overwrites `self.score`, so the reported score always matches the cost of the alignment the user sees.

### Tests

Invariant-based test suite added in `src/lib.rs` covering round-trip identity (`t_aln.replace("-","") == t_str`), equal-length alignment strings, score consistency (`score_alignment(backtrace) == wfs.score`), single-character and empty-string edge cases, tight `max_wf_length` behavior, `ReachMaxScore` on unreachable scores, determinism across repeated runs, and asymmetric-length indels.

### Notes

See `IMPROVEMENT.md` for the original bug analysis, remaining cleanup items, and performance opportunities that have not been implemented.
