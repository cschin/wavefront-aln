use log::debug;

#[cfg(test)]
mod differential_tests;
#[cfg(test)]
mod reference;

use std::cmp::{max, min};

/// Sentinel value used in the flat `s_k_to_y` / `kdist` Vecs to mean "no
/// entry". Chosen so it can never collide with a real `y` (bounded by `q_len`)
/// or a real distance (bounded by `max(t_len, q_len)`).
const SENTINEL: u32 = u32::MAX;

fn gap_affine_score(t_aln: &str, q_aln: &str, mismatch: i32, open: i32, ext: i32) -> i32 {
    let tb = t_aln.as_bytes();
    let qb = q_aln.as_bytes();
    let mut score = 0i32;
    let mut in_gap_t = false;
    let mut in_gap_q = false;
    for i in 0..tb.len() {
        let t_gap = tb[i] == b'-';
        let q_gap = qb[i] == b'-';
        if t_gap {
            score += if in_gap_t { ext } else { open + ext };
            in_gap_t = true;
            in_gap_q = false;
        } else if q_gap {
            score += if in_gap_q { ext } else { open + ext };
            in_gap_q = true;
            in_gap_t = false;
        } else {
            if tb[i] != qb[i] {
                score += mismatch;
            }
            in_gap_t = false;
            in_gap_q = false;
        }
    }
    score
}

/// Dense, score-major storage for one wavefront layer. Both maps are flat Vecs
/// indexed by `score` (outer) and `k + k_offset` (inner); missing entries use
/// the `SENTINEL` value or `None`, avoiding the hash overhead of FxHashMap on
/// the hot path.
struct WaveFront {
    // Row `score` covers diagonals `[rows[score].1, rows[score].1 + rows[score].2)` and lives in
    // `arena[rows[score].0 ..]`; a diagonal outside its row reads as SENTINEL. Same values as
    // the former full-width rows (`t_len + q_len + 3` per score, all SENTINEL but the band),
    // which cost a fill and a large allocation per score and layer.
    arena: Vec<u32>,
    rows: Vec<(usize, i32, usize)>,
    score_to_k_range: Vec<Option<(i32, i32)>>,
    k_width: usize,
    k_offset: i32,
}

/// Scratch reused across alignments on a thread (allocations kept, contents cleared).
#[derive(Default)]
struct Scratch {
    arenas: Vec<Vec<u32>>,
    rows: Vec<Vec<(usize, i32, usize)>>,
    ranges: Vec<Vec<Option<(i32, i32)>>>,
    seen_off: Vec<Vec<u32>>,
    seen_bits: Vec<Vec<u64>>,
}

thread_local! {
    static SCRATCH: std::cell::RefCell<Scratch> = std::cell::RefCell::new(Scratch::default());
}

#[cfg(test)]
thread_local! {
    /// Test-only: how many times `reduce()` pruned the wavefront on this thread.
    pub(crate) static REDUCE_NARROWED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Do not keep scratch larger than this many elements per buffer (a pathological alignment).
const SCRATCH_KEEP_MAX: usize = 1 << 22;
/// `MatchSeen::off` entry of a diagonal with no bits yet.
const NO_WORDS: u32 = u32::MAX;

/// The match-layer anchors `(k, y)` that have been reached: one bitset over `y` per diagonal,
/// allocated when the diagonal first gets one. `next()` sets a match cell only if its anchor has
/// not been reached before (in `next()` or in the match extension); everything else the
/// backtrace needs is in the wavefront rows (`WaveFronts::bt_get`).
struct MatchSeen {
    /// word offset in `bits` of each diagonal's bitset (`k + k_offset`), or `NO_WORDS`
    off: Vec<u32>,
    bits: Vec<u64>,
    /// words per diagonal: `y` in `0..=q_len`
    words: usize,
    k_offset: i32,
    q_len: usize,
}

impl MatchSeen {
    fn new(k_width: usize, k_offset: i32, q_len: usize) -> Self {
        let (mut off, mut bits) = SCRATCH.with(|sc| {
            let mut sc = sc.borrow_mut();
            (sc.seen_off.pop().unwrap_or_default(), sc.seen_bits.pop().unwrap_or_default())
        });
        off.clear();
        off.resize(k_width, NO_WORDS);
        bits.clear();
        MatchSeen { off, bits, words: q_len / 64 + 1, k_offset, q_len }
    }

    #[inline]
    fn contains(&self, k: i32, y: u32) -> bool {
        let idx = k as i64 + self.k_offset as i64;
        if idx < 0 || idx as usize >= self.off.len() || y as usize > self.q_len {
            return false;
        }
        let o = self.off[idx as usize];
        if o == NO_WORDS {
            return false;
        }
        (self.bits[o as usize + (y as usize >> 6)] >> (y & 63)) & 1 == 1
    }

    /// Mark `(k, y)`; both must be in range (a cell that was set).
    #[inline]
    fn insert(&mut self, k: i32, y: u32) {
        let idx = (k + self.k_offset) as usize;
        let mut o = self.off[idx];
        if o == NO_WORDS {
            o = self.bits.len() as u32;
            self.bits.resize(self.bits.len() + self.words, 0);
            self.off[idx] = o;
        }
        self.bits[o as usize + (y as usize >> 6)] |= 1 << (y & 63);
    }

    fn recycle(self) {
        let MatchSeen { off, bits, .. } = self;
        SCRATCH.with(|sc| {
            let mut sc = sc.borrow_mut();
            if off.capacity() <= SCRATCH_KEEP_MAX {
                sc.seen_off.push(off);
            }
            if bits.capacity() <= SCRATCH_KEEP_MAX {
                sc.seen_bits.push(bits);
            }
        });
    }
}

#[derive(PartialEq, Eq, Hash, Clone, Debug)]
pub enum AlnLayer {
    Insert,
    Delete,
    Match,
}

#[derive(Eq, PartialEq, Debug)]
pub enum WaveFrontStepResult {
    ReachMaxScore,
    ReachEnd,
    Fail,
    Continue,
}

pub struct WaveFronts<'a> {
    target_str: &'a str,
    query_str: &'a str,
    insertion_layer: WaveFront,
    deletion_layer: WaveFront,
    match_layer: WaveFront,
    pub max_wf_length: u32,
    pub mismatch_penalty: i32,
    pub open_penalty: i32,
    pub extension_penalty: i32,
    pub score: i32,
    /// Match-layer anchors reached so far (see `MatchSeen`). There is no backtrace store: the
    /// predecessor of an anchor is found from the wavefront rows (`bt_get`).
    seen: MatchSeen,
    /// Reusable scratch buffer for `reduce()`; indexed by `k + k_offset`, with
    /// `SENTINEL` marking "no entry". Cleared in-place after each `reduce()`
    /// call so we don't allocate a fresh FxHashMap on every invocation.
    kdist: Vec<u32>,
}
type Anchor = (i32, u32, AlnLayer);
type Connection = (Anchor, Anchor); // Connection.0 is the best score at the end point

impl WaveFront {
    fn new_with_capacity(t_len: usize, q_len: usize, _capacity: usize) -> Self {
        // k = y - x with y ∈ [0, q_len] and x ∈ [0, t_len] gives
        // k ∈ [-t_len, q_len]. Add a 1-slot margin on each side so reads at
        // k-1 / k+1 from boundary diagonals stay in-bounds instead of needing
        // extra conditionals in the hot loop.
        let k_offset = t_len as i32 + 1;
        let k_width = t_len + q_len + 3;
        let (mut arena, mut rows, mut score_to_k_range) = SCRATCH.with(|sc| {
            let mut sc = sc.borrow_mut();
            (sc.arenas.pop().unwrap_or_default(), sc.rows.pop().unwrap_or_default(), sc.ranges.pop().unwrap_or_default())
        });
        arena.clear();
        rows.clear();
        score_to_k_range.clear();
        let mut wf = WaveFront {
            arena,
            rows,
            score_to_k_range,
            k_width,
            k_offset,
        };
        wf.set_range(0, (0, 1));
        wf
    }

    /// Make row `score` exist and cover diagonals `[k_lo, k_hi)` (clipped to the valid width);
    /// a new or widened row is SENTINEL outside what was set before.
    fn ensure_row(&mut self, score: i32, k_lo: i32, k_hi: i32) {
        if score < 0 {
            return;
        }
        let s = score as usize;
        while self.rows.len() <= s {
            self.rows.push((0, 0, 0));
        }
        while self.score_to_k_range.len() <= s {
            self.score_to_k_range.push(None);
        }
        let lo = k_lo.max(-self.k_offset);
        let hi = k_hi.min(self.k_width as i32 - self.k_offset);
        if hi <= lo {
            return;
        }
        let (start, r_lo, len) = self.rows[s];
        if len > 0 && lo >= r_lo && hi <= r_lo + len as i32 {
            return;
        }
        let (n_lo, n_hi) = if len == 0 { (lo, hi) } else { (lo.min(r_lo), hi.max(r_lo + len as i32)) };
        let n_len = (n_hi - n_lo) as usize;
        let n_start = self.arena.len();
        self.arena.resize(n_start + n_len, SENTINEL);
        if len > 0 {
            let off = (r_lo - n_lo) as usize;
            self.arena.copy_within(start..start + len, n_start + off);
        }
        self.rows[s] = (n_start, n_lo, n_len);
    }

    /// Return the buffers to the thread's scratch.
    fn recycle(self) {
        let WaveFront { arena, rows, score_to_k_range, .. } = self;
        SCRATCH.with(|sc| {
            let mut sc = sc.borrow_mut();
            if arena.capacity() <= SCRATCH_KEEP_MAX {
                sc.arenas.push(arena);
            }
            if rows.capacity() <= SCRATCH_KEEP_MAX {
                sc.rows.push(rows);
            }
            if score_to_k_range.capacity() <= SCRATCH_KEEP_MAX {
                sc.ranges.push(score_to_k_range);
            }
        });
    }

    #[inline]
    fn k_idx(&self, k: i32) -> Option<usize> {
        let idx = k + self.k_offset;
        if idx < 0 || (idx as usize) >= self.k_width {
            None
        } else {
            Some(idx as usize)
        }
    }

    #[inline]
    fn get_y(&self, score: i32, k: i32) -> Option<u32> {
        if score < 0 {
            return None;
        }
        let &(start, lo, len) = self.rows.get(score as usize)?;
        let d = k - lo;
        if d < 0 || d as usize >= len {
            return None;
        }
        let y = self.arena[start + d as usize];
        if y == SENTINEL {
            None
        } else {
            Some(y)
        }
    }

    /// Set `y` at `(score, k)`. When the row exists and covers `k` (every call from `next` and
    /// `advance`: `set_range` made the row first) this is one store; otherwise the row is made or
    /// widened first.
    #[inline]
    fn set_y(&mut self, score: i32, k: i32, y: u32) {
        if score >= 0 {
            if let Some(&(start, lo, len)) = self.rows.get(score as usize) {
                let d = k as i64 - lo as i64;
                if d >= 0 && (d as usize) < len {
                    self.arena[start + d as usize] = y;
                    return;
                }
            }
        }
        self.set_y_widen(score, k, y);
    }

    #[cold]
    #[inline(never)]
    fn set_y_widen(&mut self, score: i32, k: i32, y: u32) {
        self.k_idx(k).expect("k out of bounds in set_y");
        self.ensure_row(score, k, k + 1);
        let (start, lo, _) = self.rows[score as usize];
        self.arena[start + (k - lo) as usize] = y;
    }

    #[inline]
    fn get_range(&self, score: i32) -> Option<(i32, i32)> {
        if score < 0 {
            return None;
        }
        self.score_to_k_range
            .get(score as usize)
            .copied()
            .flatten()
    }

    fn set_range(&mut self, score: i32, range: (i32, i32)) {
        self.ensure_row(score, range.0, range.1);
        self.score_to_k_range[score as usize] = Some(range);
    }

    /// Extend matches along every active diagonal at `score`, streaming each
    /// `(to_anchor, from_anchor)` pair into `sink` as we go. The callback-based
    /// API avoids the intermediate `Vec<(Connection, i32)>` allocation that
    /// the old signature produced on every call.
    fn advance<F>(&mut self, t: &[u8], q: &[u8], score: i32, mut sink: F)
    where
        F: FnMut(Connection, i32),
    {
        debug!("advance score: {}", score);
        let (k_min, k_max) = self.get_range(score).expect("no range");
        for k in k_min..k_max {
            if let Some(y) = self.get_y(score, k) {
                let mut xs = (y as i32 - k) as usize; // k = y - x
                let mut ys = y as usize;
                while xs < t.len() && ys < q.len() && t[xs] == q[ys] {
                    xs += 1;
                    ys += 1;
                }
                debug!("advance: k:{} y: {} -> {}", k, y, ys);
                if ys > y as usize {
                    self.set_y(score, k, ys as u32);
                    sink(
                        ((k, ys as u32, AlnLayer::Match), (k, y, AlnLayer::Match)),
                        score,
                    );
                }
            }
        }
    }
}

impl Drop for WaveFronts<'_> {
    fn drop(&mut self) {
        let k_offset = self.match_layer.k_offset;
        let k_width = self.match_layer.k_width;
        let empty = || WaveFront { arena: Vec::new(), rows: Vec::new(), score_to_k_range: Vec::new(), k_width, k_offset };
        std::mem::replace(&mut self.insertion_layer, empty()).recycle();
        std::mem::replace(&mut self.deletion_layer, empty()).recycle();
        std::mem::replace(&mut self.match_layer, empty()).recycle();
        let seen = MatchSeen { off: Vec::new(), bits: Vec::new(), words: 0, k_offset: 0, q_len: 0 };
        std::mem::replace(&mut self.seen, seen).recycle();
    }
}

impl<'a> WaveFronts<'a> {
    pub fn new(
        t_str: &'a str,
        q_str: &'a str,
        max_wf_length: u32,
        mismatch_penalty: i32,
        open_penalty: i32,
        extension_penalty: i32,
    ) -> Self {
        Self::new_with_capacity(
            t_str,
            q_str,
            max_wf_length,
            mismatch_penalty,
            open_penalty,
            extension_penalty,
            0,
        )
    }

    pub fn new_with_capacity(
        t_str: &'a str,
        q_str: &'a str,
        max_wf_length: u32,
        mismatch_penalty: i32,
        open_penalty: i32,
        extension_penalty: i32,
        capacity: usize,
    ) -> Self {
        // The backtrace reads the edges from rows that must be final when a cell is set: every
        // edge has to come from a lower score (see `insert_edge`).
        assert!(
            mismatch_penalty > 0 && open_penalty >= 0 && extension_penalty > 0,
            "wavefront-aln: mismatch and extension penalties must be positive, open non-negative"
        );
        let t_len = t_str.len();
        let q_len = q_str.len();
        let insertion_layer = WaveFront::new_with_capacity(t_len, q_len, capacity);
        let deletion_layer = WaveFront::new_with_capacity(t_len, q_len, capacity);
        let mut match_layer = WaveFront::new_with_capacity(t_len, q_len, capacity);
        match_layer.set_y(0, 0, 0);

        WaveFronts {
            target_str: t_str,
            query_str: q_str,
            insertion_layer,
            deletion_layer,
            match_layer,
            max_wf_length,
            mismatch_penalty,
            open_penalty,
            extension_penalty,
            score: 0,
            seen: MatchSeen::new(t_len + q_len + 3, t_len as i32 + 1, q_len),
            // Filled on first use by `reduce` (most alignments never need it).
            kdist: Vec::new(),
        }
    }

    // --- Edges of the wavefront -----------------------------------------------
    //
    // The edge into each cell, from the rows as they are when `next(score)` sets the cell. Rows of
    // lower scores are final by then (the match extension of a score runs before the next score),
    // and the insertion and deletion cells of `score` are set before its match cell and never
    // change, so the same functions give the same edges when the backtrace calls them later.

    /// Insert at `(score, k)`: extend the query from diagonal `k - 1` (open from the match layer,
    /// or extend an insertion), the higher `y` winning, the match layer on a tie.
    #[inline(always)]
    fn insert_edge(&self, score: i32, k: i32) -> Option<Connection> {
        let e1 = self
            .match_layer
            .get_y(score - self.open_penalty - self.extension_penalty, k - 1);
        let e2 = self
            .insertion_layer
            .get_y(score - self.extension_penalty, k - 1);
        match (e1, e2) {
            (Some(y1), None) => Some(((k, y1 + 1, AlnLayer::Insert), (k - 1, y1, AlnLayer::Match))),
            (None, Some(y2)) => Some(((k, y2 + 1, AlnLayer::Insert), (k - 1, y2, AlnLayer::Insert))),
            (Some(y1), Some(y2)) => {
                if y1 >= y2 {
                    Some(((k, y1 + 1, AlnLayer::Insert), (k - 1, y1, AlnLayer::Match)))
                } else {
                    Some(((k, y2 + 1, AlnLayer::Insert), (k - 1, y2, AlnLayer::Insert)))
                }
            }
            (None, None) => None,
        }
    }

    /// Delete at `(score, k)`: extend the target from diagonal `k + 1`.
    #[inline(always)]
    fn delete_edge(&self, score: i32, k: i32) -> Option<Connection> {
        let e1 = self
            .match_layer
            .get_y(score - self.open_penalty - self.extension_penalty, k + 1);
        let e2 = self
            .deletion_layer
            .get_y(score - self.extension_penalty, k + 1);
        match (e1, e2) {
            (Some(y1), None) => Some(((k, y1, AlnLayer::Delete), (k + 1, y1, AlnLayer::Match))),
            (None, Some(y2)) => Some(((k, y2, AlnLayer::Delete), (k + 1, y2, AlnLayer::Delete))),
            (Some(y1), Some(y2)) => {
                if y1 >= y2 {
                    Some(((k, y1, AlnLayer::Delete), (k + 1, y1, AlnLayer::Match)))
                } else {
                    Some(((k, y2, AlnLayer::Delete), (k + 1, y2, AlnLayer::Delete)))
                }
            }
            (None, None) => None,
        }
    }

    /// Match at `(score, k)` before the extension: a mismatch on the diagonal, or a free close
    /// from the insertion or deletion cell of the same score.
    #[inline(always)]
    fn match_edge(&self, score: i32, k: i32) -> Option<Connection> {
        let e1 = self.match_layer.get_y(score - self.mismatch_penalty, k);
        let e2 = self.insertion_layer.get_y(score, k);
        let e3 = self.deletion_layer.get_y(score, k);
        match (e1, e2, e3) {
            (Some(y1), None, None) => Some(((k, y1 + 1, AlnLayer::Match), (k, y1, AlnLayer::Match))),
            (None, Some(y2), None) => Some(((k, y2, AlnLayer::Match), (k, y2, AlnLayer::Insert))),
            (None, None, Some(y3)) => Some(((k, y3, AlnLayer::Match), (k, y3, AlnLayer::Delete))),
            (Some(y1), Some(y2), None) => {
                if y1 + 1 >= y2 {
                    Some(((k, y1 + 1, AlnLayer::Match), (k, y1, AlnLayer::Match)))
                } else {
                    Some(((k, y2, AlnLayer::Match), (k, y2, AlnLayer::Insert)))
                }
            }
            (Some(y1), None, Some(y3)) => {
                if y1 + 1 >= y3 {
                    Some(((k, y1 + 1, AlnLayer::Match), (k, y1, AlnLayer::Match)))
                } else {
                    Some(((k, y3, AlnLayer::Match), (k, y3, AlnLayer::Delete)))
                }
            }
            (None, Some(y2), Some(y3)) => {
                if y2 >= y3 {
                    Some(((k, y2, AlnLayer::Match), (k, y2, AlnLayer::Insert)))
                } else {
                    Some(((k, y3, AlnLayer::Match), (k, y3, AlnLayer::Delete)))
                }
            }
            (Some(y1), Some(y2), Some(y3)) => {
                if y1 + 1 >= y2 && y1 + 1 >= y3 {
                    Some(((k, y1 + 1, AlnLayer::Match), (k, y1, AlnLayer::Match)))
                } else if y2 >= y3 {
                    Some(((k, y2, AlnLayer::Match), (k, y2, AlnLayer::Insert)))
                } else {
                    Some(((k, y3, AlnLayer::Match), (k, y3, AlnLayer::Delete)))
                }
            }
            (None, None, None) => None,
        }
    }

    /// The predecessor of anchor `(k, y, layer)`: the edge by which the anchor was first reached.
    /// (Until 0.3.1 a hash map per layer stored it, keeping the first edge offered for each
    /// anchor; the rows give the same edge.) An insertion or deletion anchor is first reached at
    /// the lowest score whose cell on `k` holds `y`. A match anchor is reached when `next()` sets
    /// the cell to the edge's `y` (only if the anchor was not reached before, so a set cell always
    /// is a first reach; score 0 is the origin, set by `new`), or when the extension of a cell
    /// moves it to `y` (from the cell's value before the extension, which is its edge's `y`).
    fn bt_get(&self, k: i32, y: u32, layer: AlnLayer) -> Option<Anchor> {
        match layer {
            AlnLayer::Insert => {
                let n = self.insertion_layer.rows.len() as i32;
                (1..n).find(|&s| self.insertion_layer.get_y(s, k) == Some(y)).and_then(|s| self.insert_edge(s, k)).map(|e| e.1)
            }
            AlnLayer::Delete => {
                let n = self.deletion_layer.rows.len() as i32;
                (1..n).find(|&s| self.deletion_layer.get_y(s, k) == Some(y)).and_then(|s| self.delete_edge(s, k)).map(|e| e.1)
            }
            AlnLayer::Match => {
                let n = self.match_layer.rows.len() as i32;
                for s in 0..n {
                    let Some(post) = self.match_layer.get_y(s, k) else {
                        continue;
                    };
                    let (pre, edge) = if s == 0 {
                        (0, None)
                    } else {
                        match self.match_edge(s, k) {
                            Some(e) => ((e.0).1, Some(e)),
                            None => continue,
                        }
                    };
                    if pre == y {
                        if let Some(e) = edge {
                            return Some(e.1);
                        }
                    }
                    if post > pre && post == y {
                        return Some((k, pre, AlnLayer::Match));
                    }
                }
                None
            }
        }
    }

    pub fn next(&mut self, score: i32) {
        let (match_k_min, match_k_max) = self
            .match_layer
            .get_range(score - self.mismatch_penalty)
            .unwrap_or((0, 1));

        let (open_k_min, open_k_max) = self
            .match_layer
            .get_range(score - self.open_penalty - self.extension_penalty)
            .unwrap_or((0, 1));

        let (i_k_min, i_k_max) = self
            .insertion_layer
            .get_range(score - self.extension_penalty)
            .unwrap_or((0, 1));

        let (d_k_min, d_k_max) = self
            .deletion_layer
            .get_range(score - self.extension_penalty)
            .unwrap_or((0, 1));

        let k_max = max(match_k_max, max(open_k_max, max(i_k_max, d_k_max))) + 1;
        let k_min = min(match_k_min, min(open_k_min, min(i_k_min, d_k_min))) - 1;
        debug!("score:{} k_min:{}, k_max:{}", score, k_min, k_max);
        self.insertion_layer.set_range(score, (k_min, k_max));
        self.deletion_layer.set_range(score, (k_min, k_max));
        self.match_layer.set_range(score, (k_min, k_max));

        let t_len = self.target_str.len();
        let q_len = self.query_str.len();
        let in_bounds = |to: &Anchor| (to.1 as i32 - to.0) as usize <= t_len && to.1 as usize <= q_len;

        for k in k_min..k_max {
            // Insert: extend query (y advances, x stays).
            if let Some((to, _)) = self.insert_edge(score, k) {
                if in_bounds(&to) {
                    self.insertion_layer.set_y(score, k, to.1);
                }
            }
            // Delete: extend target (x advances, y stays).
            if let Some((to, _)) = self.delete_edge(score, k) {
                if in_bounds(&to) {
                    self.deletion_layer.set_y(score, k, to.1);
                }
            }
            // Match: mismatch on diagonal, or free close from Insert/Delete; set only if the
            // anchor was not reached before.
            if let Some((to, _)) = self.match_edge(score, k) {
                if !self.seen.contains(to.0, to.1) && in_bounds(&to) {
                    self.match_layer.set_y(score, k, to.1);
                    self.seen.insert(to.0, to.1);
                }
            }
        }
    }

    fn reduce(&mut self) {
        let (kmin, kmax) = self
            .match_layer
            .get_range(self.score)
            .expect("match-layer range missing at self.score");
        let k_end = self.query_str.len() as i32 - self.target_str.len() as i32;
        debug!("reduce, kmin-kmax: ({}):({}), {}", kmin, kmax, kmax - kmin);
        if (kmax - kmin) as u32 <= self.max_wf_length {
            return;
        }

        let t_len = self.target_str.len();
        let q_len = self.query_str.len();
        let k_offset = self.match_layer.k_offset;
        let k_width = self.match_layer.k_width;
        let score = self.score;
        // Convert a k to an in-bounds index into `kdist`, or None if k falls
        // outside the pre-sized window. `k_offset`/`k_width` were chosen so
        // every valid wavefront position fits, but the wavefront range can
        // temporarily include a 1-slot margin on either side.
        let kdist_idx = |k: i32| -> Option<usize> {
            let idx = k + k_offset;
            if idx < 0 || (idx as usize) >= k_width {
                None
            } else {
                Some(idx as usize)
            }
        };

        if self.kdist.len() < k_width {
            self.kdist.resize(k_width, SENTINEL);
        }
        let mut dmin = usize::MAX;
        let mut any_entry = false;

        for k in kmin..kmax {
            let Some(y) = self.match_layer.get_y(score, k) else {
                continue;
            };
            let y = y as usize;
            if y > q_len {
                continue;
            }
            let dy = q_len - y;
            let x = (y as i32 - k) as usize;
            if x > t_len {
                continue;
            }
            let dx = t_len - x;
            let max_d = max(dx, dy);
            if let Some(k_idx) = kdist_idx(k) {
                self.kdist[k_idx] = max_d as u32;
                any_entry = true;
            }
            dmin = min(dmin, max_d);
        }

        if !any_entry {
            return;
        }

        let max_wf = self.max_wf_length as usize;

        let mut new_kmin = kmin;
        while new_kmin < kmax - 1 {
            let d = kdist_idx(new_kmin).map(|i| self.kdist[i]).unwrap_or(SENTINEL);
            if d == SENTINEL {
                new_kmin += 1;
                continue;
            }
            if (d as usize) - dmin <= max_wf {
                break;
            }
            new_kmin += 1;
        }

        let mut new_kmax = kmax;
        while new_kmax > new_kmin + 1 {
            let d = kdist_idx(new_kmax).map(|i| self.kdist[i]).unwrap_or(SENTINEL);
            if d == SENTINEL {
                new_kmax -= 1;
                continue;
            }
            if (d as usize) - dmin <= max_wf {
                new_kmax += 1;
                break;
            }
            new_kmax -= 1;
        }

        // Reset the scratch slots we wrote so the next reduce() sees SENTINEL
        // everywhere. We only touch (kmin..kmax), not the whole k_width.
        for k in kmin..kmax {
            if let Some(k_idx) = kdist_idx(k) {
                self.kdist[k_idx] = SENTINEL;
            }
        }

        // Never prune the target diagonal — the optimal path must end there.
        // Without this, reduce() can drift the range far from k_end and leave
        // the algorithm unable to close out the alignment.
        let new_kmin = min(new_kmin, k_end);
        let new_kmax = max(new_kmax, k_end + 1);

        debug!(
            "score: {}, kmin:{}, kmax:{}, new_kmin:{}, new_kmax:{}",
            score, kmin, kmax, new_kmin, new_kmax
        );

        #[cfg(test)]
        if new_kmin > kmin || new_kmax < kmax {
            REDUCE_NARROWED.with(|c| c.set(c.get() + 1));
        }
        self.match_layer.set_range(score, (new_kmin, new_kmax));

        let (i_kmin, i_kmax) = self.insertion_layer.get_range(score).unwrap();
        self.insertion_layer.set_range(
            score,
            (max(new_kmin, i_kmin), min(new_kmax, i_kmax)),
        );

        let (d_kmin, d_kmax) = self.deletion_layer.get_range(score).unwrap();
        self.deletion_layer.set_range(
            score,
            (max(new_kmin, d_kmin), min(new_kmax, d_kmax)),
        );
    }

    fn step_one(&mut self, max_score: Option<i32>) -> WaveFrontStepResult {
        let t_bytes = self.target_str.as_bytes();
        let q_bytes = self.query_str.as_bytes();
        let score = self.score;

        // Split-borrow: advance() needs &mut match_layer, the sink needs
        // &mut seen (disjoint fields).
        let match_layer = &mut self.match_layer;
        let seen = &mut self.seen;

        match_layer.advance(t_bytes, q_bytes, score, |(to, _from), _edge_score| {
            seen.insert(to.0, to.1);
        });

        let k_end = self.query_str.len() as i32 - self.target_str.len() as i32;
        if let Some(y) = self.match_layer.get_y(self.score, k_end) {
            if y as usize >= self.query_str.len() {
                return WaveFrontStepResult::ReachEnd;
            }
        }

        self.score += 1;
        self.next(self.score);
        self.reduce();
        debug!("score: {}", self.score);
        debug!("---");
        if let Some(max_score) = max_score {
            if self.score >= max_score {
                WaveFrontStepResult::ReachMaxScore
            } else {
                WaveFrontStepResult::Continue
            }
        } else {
            WaveFrontStepResult::Continue
        }
    }

    pub fn step_all(&mut self, max_score: Option<i32>) -> WaveFrontStepResult {
        let result = loop {
            match self.step_one(max_score) {
                WaveFrontStepResult::Continue => {
                    continue;
                }
                WaveFrontStepResult::ReachMaxScore => break WaveFrontStepResult::ReachMaxScore,
                WaveFrontStepResult::Fail => break WaveFrontStepResult::Fail,
                WaveFrontStepResult::ReachEnd => break WaveFrontStepResult::ReachEnd,
            }
        };
        if result == WaveFrontStepResult::ReachEnd {
            let (t_aln, q_aln) = self.backtrace();
            self.score = gap_affine_score(
                &t_aln,
                &q_aln,
                self.mismatch_penalty,
                self.open_penalty,
                self.extension_penalty,
            );
        }
        result
    }

    pub fn backtrace(&mut self) -> (String, String) {
        let seed = (
            self.query_str.len() as i32 - self.target_str.len() as i32,
            self.query_str.len() as u32,
            AlnLayer::Match,
        );
        debug!(
            "seed: {:?} {} {}",
            seed,
            self.target_str.len(),
            self.query_str.len()
        );
        self.backtrace_from(seed)
    }

    /// Reconstruct an alignment by walking the backtrace map from an
    /// arbitrary seed anchor. Used by both [`backtrace`] (seed = end
    /// anchor) and [`greedy_extend_align`] (seed = best-progress
    /// anchor from the explored wavefront).
    fn backtrace_from(&self, seed: Anchor) -> (String, String) {
        let mut anchors = Vec::<Anchor>::new();
        let mut connect_to = seed;
        anchors.push(connect_to.clone());
        while let Some(pred_anchor) =
            self.bt_get(connect_to.0, connect_to.1, connect_to.2.clone())
        {
            if pred_anchor == connect_to {
                // Defensive: backtrace must strictly advance toward the
                // origin; a self-loop indicates a corrupt map entry.
                break;
            }
            connect_to = pred_anchor;
            anchors.push(connect_to.clone());
        }
        anchors.reverse();
        let t_str = self.target_str;
        let q_str = self.query_str;
        let mut t_aln_str = Vec::<&str>::new();
        let mut q_aln_str = Vec::<&str>::new();
        let mut previous_anchor: Option<Anchor> = None;
        anchors.into_iter().for_each(|(k, y, layer)| {
            if let Some((pk, py, _pl)) = previous_anchor.clone() {
                let px = (py as i32 - pk) as usize;
                let py = py as usize;
                let x = (y as i32 - k) as usize;
                let y = y as usize;
                if x > px || y > py {
                    if x > px {
                        t_aln_str.push(&t_str[px..x]);
                    } else {
                        t_aln_str.push("-");
                    }
                    if y > py {
                        q_aln_str.push(&q_str[py..y]);
                    } else {
                        q_aln_str.push("-");
                    }
                }
            };
            previous_anchor = Some((k, y, layer))
        });
        (t_aln_str.join(""), q_aln_str.join(""))
    }

    /// "Greedy extension" alignment — return the best **partial**
    /// alignment from the current wavefront state, without requiring
    /// the alignment to have reached `(t_len, q_len)`. Intended for
    /// end-extension cases where callers want to extend the alignment
    /// as far as possible into a divergent / SV-boundary flank.
    ///
    /// Typical use: pair with [`step_all`] under a tight `max_score`
    /// budget. On `ReachEnd` the full alignment is the best partial;
    /// on `ReachMaxScore` / `Fail`, the wavefront still encodes the
    /// furthest-reached anchors along each diagonal — this method
    /// picks the BEST-MATCH ENDPOINT (not the score-saturated
    /// furthest) and backtracks from there.
    ///
    /// "Best-match endpoint": WFA may walk into the divergent region
    /// (spending score budget on mismatches to chase further progress),
    /// but the desired output is the alignment that ends at the
    /// cleanest reach point. The seed-selection criterion (see
    /// [`best_match_endpoint_anchor`]) trades progress vs score:
    /// `min(x, y) - score / mismatch_penalty`. Each mismatch advances
    /// `min(x, y)` by 1 and costs `mismatch_penalty` score, so the
    /// score-discount makes mismatch-only extension a net-zero op
    /// — the criterion ties across all score levels in a pure-
    /// divergent tail and the lowest-score (cleanest) wins via the
    /// tiebreak. In matchable regions (HiFi ~0.5% mismatch followed
    /// by long matches) the post-mismatch advance pulls
    /// `min(x, y)` far past the mismatch cost, so the criterion
    /// rewards including the mismatch.
    ///
    /// Returns `Some((t_aln, q_aln, score, t_consumed, q_consumed))`
    /// if any progress was made; `None` if no anchor advanced past
    /// the origin. `score` is the gap-affine score of the returned
    /// alignment.
    pub fn greedy_extend_align(&self) -> Option<(String, String, i32, usize, usize)> {
        let seed = self.best_match_endpoint_anchor()?;
        let (t_aln, q_aln) = self.backtrace_from(seed);
        if t_aln.is_empty() && q_aln.is_empty() {
            return None;
        }
        let score = gap_affine_score(
            &t_aln,
            &q_aln,
            self.mismatch_penalty,
            self.open_penalty,
            self.extension_penalty,
        );
        let t_consumed = t_aln.bytes().filter(|&b| b != b'-').count();
        let q_consumed = q_aln.bytes().filter(|&b| b != b'-').count();
        Some((t_aln, q_aln, score, t_consumed, q_consumed))
    }

    /// Scan the Match-layer wavefront and return the anchor with the
    /// best `min(x, y) - score` score-discounted progress.
    ///
    /// The full-score subtraction means: each unit of score must
    /// pay for itself in `min(x, y)` progress. Reaching `min(x,y) = M`
    /// at score `S` has key `M - S`. For score=0 (clean prefix
    /// match), key = M (the prefix length). For score=mismatch
    /// (one mismatch), the post-mismatch advance must extend `min(x,y)`
    /// by more than `mismatch_penalty` to be worth picking over a
    /// clean shorter prefix. In HiFi (long match runs after a
    /// substitution), this almost always pays off; in a pure-
    /// divergent tail where each mismatch advances `min(x,y)` by
    /// exactly 1 at cost `mismatch_penalty`, the criterion strictly
    /// decreases per step into the tail — so the lowest-score
    /// clean endpoint wins. Ties broken by lower score then by
    /// larger `x + y`.
    fn best_match_endpoint_anchor(&self) -> Option<Anchor> {
        let t_len = self.target_str.len() as i32;
        let q_len = self.query_str.len() as u32;
        let mut best: Option<(i32, u32, i32, i32, u32)> = None;
        // (k, y, score, key, sum_xy)
        let n_scores = self.match_layer.score_to_k_range.len();
        for s in 0..n_scores {
            let Some((k_min, k_max)) = self.match_layer.score_to_k_range[s] else {
                continue;
            };
            for k in k_min..k_max {
                let Some(y) = self.match_layer.get_y(s as i32, k) else {
                    continue;
                };
                let x_i = y as i32 - k;
                if x_i < 0 || x_i > t_len || y > q_len {
                    continue;
                }
                let x = x_i as u32;
                let key_min = x.min(y);
                let key_sum = x + y;
                if key_min == 0 && key_sum == 0 {
                    continue;
                }
                let key = key_min as i32 - (s as i32);
                let pick = match best {
                    None => true,
                    Some((_, _, b_score, b_key, b_sum)) => {
                        if key > b_key {
                            true
                        } else if key == b_key {
                            if (s as i32) < b_score {
                                true
                            } else if (s as i32) == b_score {
                                key_sum > b_sum
                            } else {
                                false
                            }
                        } else {
                            false
                        }
                    }
                };
                if pick {
                    best = Some((k, y, s as i32, key, key_sum));
                }
            }
        }
        let (k, y, _, _, _) = best?;
        Some((k, y, AlnLayer::Match))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn score_alignment(t_aln: &str, q_aln: &str, mismatch: i32, open: i32, ext: i32) -> i32 {
        assert_eq!(
            t_aln.len(),
            q_aln.len(),
            "alignment strings must be equal length"
        );
        let tb = t_aln.as_bytes();
        let qb = q_aln.as_bytes();
        let mut score = 0i32;
        let mut in_gap_t = false;
        let mut in_gap_q = false;
        for i in 0..tb.len() {
            let t_gap = tb[i] == b'-';
            let q_gap = qb[i] == b'-';
            assert!(!(t_gap && q_gap), "all-gap column is invalid");
            if t_gap {
                score += if in_gap_t { ext } else { open + ext };
                in_gap_t = true;
                in_gap_q = false;
            } else if q_gap {
                score += if in_gap_q { ext } else { open + ext };
                in_gap_q = true;
                in_gap_t = false;
            } else {
                if tb[i] != qb[i] {
                    score += mismatch;
                }
                in_gap_t = false;
                in_gap_q = false;
            }
        }
        score
    }

    fn assert_valid_alignment(t_str: &str, q_str: &str, t_aln: &str, q_aln: &str) {
        assert_eq!(
            t_aln.replace('-', ""),
            t_str,
            "target round-trip identity failed"
        );
        assert_eq!(
            q_aln.replace('-', ""),
            q_str,
            "query round-trip identity failed"
        );
        assert_eq!(
            t_aln.len(),
            q_aln.len(),
            "alignment strings differ in length"
        );
    }

    fn run_alignment(
        t_str: &str,
        q_str: &str,
        max_wf_length: u32,
        mismatch: i32,
        open: i32,
        ext: i32,
        max_score: Option<i32>,
    ) -> (WaveFrontStepResult, Option<(String, String, i32)>) {
        let cap = std::cmp::max(16, std::cmp::max(t_str.len(), q_str.len()) >> 5);
        let mut wfs =
            WaveFronts::new_with_capacity(t_str, q_str, max_wf_length, mismatch, open, ext, cap);
        let result = wfs.step_all(max_score);
        let aln = if result == WaveFrontStepResult::ReachEnd {
            let score = wfs.score;
            let (t_aln, q_aln) = wfs.backtrace();
            Some((t_aln, q_aln, score))
        } else {
            None
        };
        (result, aln)
    }

    // Original regression fixtures, strengthened with invariant checks.

    #[test]
    fn test_step() {
        let t_str = "ACATACATGAAAAAAGTTGCATGAAACCCCAAAAGTTGCATGAAACATACATGAAAATACATGAAAGTTGCATGAAACATACATGAAAAAAGTTGCATGAAACCCCATACATGAAAGTTGCATGAA";
        let q_str = "ACATACATGAAAAAAGTTGCATGAAAAAACATACATGAAAGTTGCATGAAACATACATGAAAAAAGTTGCAAAAGTTGCATGAAACATACATGAAAATGAAAAAACATACATGAAAGTTGCATGAA";
        let (result, aln) = run_alignment(t_str, q_str, 40, 2, 2, 1, Some(1024));
        assert_eq!(result, WaveFrontStepResult::ReachEnd);
        let (t_aln, q_aln, score) = aln.unwrap();
        assert_valid_alignment(t_str, q_str, &t_aln, &q_aln);
        assert_eq!(score_alignment(&t_aln, &q_aln, 2, 2, 1), score);
    }

    #[test]
    fn test_step_2() {
        let t_str =
            "ACATACATGAAAAAAGTTGCATGAAACCCCAAAAGTTGCATGAAACATACATGAAAAAAAATGAAAGTTGCATGAAAATTTT";
        let q_str = "ACATACATGAAAAAAGTTGCATGAAACCCCAAAAGTTGCATGAAACATACATGAAAAATGAAAGTAAAATGAAAGTTGCATGAATGAAATGGTACATACATGAAAGTTGCAGGGG";
        let len_diff = (t_str.len() as i32 - q_str.len() as i32).unsigned_abs();
        let (result, aln) = run_alignment(t_str, q_str, len_diff, 9, 2, 1, Some(1024));
        assert_eq!(result, WaveFrontStepResult::ReachEnd);
        let (t_aln, q_aln, score) = aln.unwrap();
        assert_valid_alignment(t_str, q_str, &t_aln, &q_aln);
        assert_eq!(score_alignment(&t_aln, &q_aln, 9, 2, 1), score);
    }

    #[test]
    fn test_step_2_large_wf() {
        let t_str =
            "ACATACATGAAAAAAGTTGCATGAAACCCCAAAAGTTGCATGAAACATACATGAAAAAAAATGAAAGTTGCATGAAAATTTT";
        let q_str = "ACATACATGAAAAAAGTTGCATGAAACCCCAAAAGTTGCATGAAACATACATGAAAAATGAAAGTAAAATGAAAGTTGCATGAATGAAATGGTACATACATGAAAGTTGCAGGGG";
        let (result, aln) = run_alignment(t_str, q_str, 256, 9, 2, 1, Some(1024));
        assert_eq!(result, WaveFrontStepResult::ReachEnd);
        let (t_aln, q_aln, score) = aln.unwrap();
        assert_valid_alignment(t_str, q_str, &t_aln, &q_aln);
        assert_eq!(score_alignment(&t_aln, &q_aln, 9, 2, 1), score);
    }

    #[test]
    fn test_step_3() {
        let t_str = "GAAAGACCTGAAAGATCACGGTGCCTTCATTTCAACTGTGAGACATGAAGTAATTTTCCCAAATCTACAACATTAAGATATGGTGCAATAAGGACCAGAT";
        let q_str = "CTCCAACACGAGATTACCCAACCCAGGAGCAAGGAAATCAGTAACTTCCTCCCTATAACTTGGAATGTGGGTGGAGGGGTTCATAGTTCTCCCTGAGTGA";
        let len_diff = (t_str.len() as i32 - q_str.len() as i32).unsigned_abs();
        let max_wf_length = len_diff.max(1) * 2;
        let (result, aln) = run_alignment(t_str, q_str, max_wf_length, 4, 2, 1, Some(1024));
        assert_eq!(result, WaveFrontStepResult::ReachEnd);
        let (t_aln, q_aln, score) = aln.unwrap();
        assert_valid_alignment(t_str, q_str, &t_aln, &q_aln);
        assert_eq!(score_alignment(&t_aln, &q_aln, 4, 2, 1), score);
    }

    #[test]
    fn identical_sequences_score_zero() {
        let s = "ACGTACGTACGTACGTACGTACGT";
        let (result, aln) = run_alignment(s, s, 32, 4, 2, 1, Some(128));
        assert_eq!(result, WaveFrontStepResult::ReachEnd);
        let (t_aln, q_aln, score) = aln.unwrap();
        assert_eq!(score, 0);
        assert_eq!(t_aln, s);
        assert_eq!(q_aln, s);
    }

    #[test]
    fn single_char_match() {
        let (result, aln) = run_alignment("A", "A", 4, 4, 2, 1, Some(32));
        assert_eq!(result, WaveFrontStepResult::ReachEnd);
        let (t_aln, q_aln, score) = aln.unwrap();
        assert_eq!(score, 0);
        assert_eq!(t_aln, "A");
        assert_eq!(q_aln, "A");
    }

    #[test]
    fn single_char_mismatch() {
        let mismatch = 4;
        let (result, aln) = run_alignment("A", "T", 4, mismatch, 2, 1, Some(32));
        assert_eq!(result, WaveFrontStepResult::ReachEnd);
        let (t_aln, q_aln, score) = aln.unwrap();
        assert_valid_alignment("A", "T", &t_aln, &q_aln);
        assert_eq!(score, mismatch);
        assert_eq!(score_alignment(&t_aln, &q_aln, mismatch, 2, 1), score);
    }

    #[test]
    fn empty_target_single_char_query() {
        let open = 2;
        let ext = 1;
        let (result, aln) = run_alignment("", "A", 4, 4, open, ext, Some(32));
        assert_eq!(result, WaveFrontStepResult::ReachEnd);
        let (t_aln, q_aln, score) = aln.unwrap();
        assert_valid_alignment("", "A", &t_aln, &q_aln);
        assert_eq!(score, open + ext);
        assert_eq!(score_alignment(&t_aln, &q_aln, 4, open, ext), score);
    }

    #[test]
    fn empty_query_single_char_target() {
        let open = 2;
        let ext = 1;
        let (result, aln) = run_alignment("A", "", 4, 4, open, ext, Some(32));
        assert_eq!(result, WaveFrontStepResult::ReachEnd);
        let (t_aln, q_aln, score) = aln.unwrap();
        assert_valid_alignment("A", "", &t_aln, &q_aln);
        assert_eq!(score, open + ext);
        assert_eq!(score_alignment(&t_aln, &q_aln, 4, open, ext), score);
    }

    // Targets the reduce() off-by-one: a tight max_wf_length forces pruning to
    // fire. If the far edge diagonal is silently discarded, the run fails or
    // produces a wrong score. A single 4-base insertion should score open+4*ext.
    #[test]
    fn tight_max_wf_length_preserves_correctness() {
        let t_str = "ACGTACGTACGTACGTACGTACGT";
        let q_str = "ACGTACGTACGTACGTACGTACGTACGT";
        let len_diff = (q_str.len() - t_str.len()) as u32;
        let (result, aln) = run_alignment(t_str, q_str, len_diff, 4, 2, 1, Some(64));
        assert_eq!(result, WaveFrontStepResult::ReachEnd);
        let (t_aln, q_aln, score) = aln.unwrap();
        assert_valid_alignment(t_str, q_str, &t_aln, &q_aln);
        assert_eq!(score, 2 + 4);
        assert_eq!(score_alignment(&t_aln, &q_aln, 4, 2, 1), score);
    }

    #[test]
    fn reach_max_score_when_below_optimal() {
        let t_str = "AAAAAAAAAA";
        let q_str = "TTTTTTTTTT";
        let (result, aln) = run_alignment(t_str, q_str, 8, 4, 2, 1, Some(5));
        assert_eq!(result, WaveFrontStepResult::ReachMaxScore);
        assert!(aln.is_none());
    }

    #[test]
    fn repeated_runs_are_deterministic() {
        let t_str = "ACGTACGTACGTACGTACGT";
        let q_str = "ACGTACGTAAAACGTACGTACGT";
        let (_, a1) = run_alignment(t_str, q_str, 16, 4, 2, 1, Some(64));
        let (_, a2) = run_alignment(t_str, q_str, 16, 4, 2, 1, Some(64));
        let (t1, q1, s1) = a1.unwrap();
        let (t2, q2, s2) = a2.unwrap();
        assert_eq!(s1, s2);
        assert_eq!(t1, t2);
        assert_eq!(q1, q2);
    }

    #[test]
    fn asymmetric_length_with_clean_indel_large_wf() {
        let t_str = "ACGTACGTACGTACGTACGTACGTACGTACGT";
        let q_str = "ACGTACGTACGTACGTGGGGGGGGGGGGGGGGGGGGACGTACGTACGTACGT";
        let max_wf_length = 256;
        let (result, aln) = run_alignment(t_str, q_str, max_wf_length, 4, 2, 1, Some(256));
        assert_eq!(result, WaveFrontStepResult::ReachEnd);
        let (t_aln, q_aln, score) = aln.unwrap();
        assert_valid_alignment(t_str, q_str, &t_aln, &q_aln);
        assert_eq!(score_alignment(&t_aln, &q_aln, 4, 2, 1), score);
        assert_eq!(score, 2 + 20);
    }

    #[test]
    fn asymmetric_length_with_clean_indel_tight_wf() {
        let t_str = "ACGTACGTACGTACGTACGTACGTACGTACGT";
        let q_str = "ACGTACGTACGTACGTGGGGGGGGGGGGGGGGGGGGACGTACGTACGTACGT";
        let len_diff = (q_str.len() - t_str.len()) as u32;
        let max_wf_length = len_diff + 8;
        let (result, aln) = run_alignment(t_str, q_str, max_wf_length, 4, 2, 1, Some(256));
        assert_eq!(result, WaveFrontStepResult::ReachEnd);
        let (t_aln, q_aln, score) = aln.unwrap();
        assert_valid_alignment(t_str, q_str, &t_aln, &q_aln);
        assert_eq!(score_alignment(&t_aln, &q_aln, 4, 2, 1), score);
    }

    // ── greedy_extend_align tests ──────────────────────────────────

    /// On a clean alignment (ReachEnd), greedy_extend_align returns
    /// the full alignment — identical to backtrace() output.
    #[test]
    fn greedy_extend_matches_backtrace_on_reach_end() {
        let t_str = "ACGTACGTACGTACGTACGTACGTACGT";
        let q_str = "ACGTACGTACGTACGTACGTACGTACGT";
        let cap = std::cmp::max(16, std::cmp::max(t_str.len(), q_str.len()) >> 5);
        let mut wfs = WaveFronts::new_with_capacity(t_str, q_str, 32, 4, 2, 1, cap);
        let result = wfs.step_all(Some(64));
        assert_eq!(result, WaveFrontStepResult::ReachEnd);
        let (t_full, q_full) = wfs.backtrace();
        let (t_part, q_part, _score, t_consumed, q_consumed) =
            wfs.greedy_extend_align().expect("partial must exist");
        // On ReachEnd, greedy partial covers the whole input.
        assert_eq!(t_consumed, t_str.len());
        assert_eq!(q_consumed, q_str.len());
        assert_eq!(t_part, t_full);
        assert_eq!(q_part, q_full);
    }

    /// On a divergent boundary that prevents end-to-end alignment
    /// under a tight max_score, greedy_extend_align returns a
    /// PARTIAL alignment covering AT LEAST the clean prefix — the
    /// case the end-to-end wrapper would discard as `None`. The
    /// wavefront may walk a few bp into the divergent tail before
    /// the score budget saturates; the greedy method picks the
    /// furthest-progress anchor, so the recovered prefix is
    /// `clean_len + (max_score / mismatch_penalty)` in the best case.
    ///
    /// Construction: clean leading match of 64 bp, then a tail of
    /// pure mismatches. max_score budget is set so the wavefront
    /// saturates inside the divergent region.
    #[test]
    fn greedy_extend_recovers_clean_prefix_at_divergent_boundary() {
        let t_str = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAAAAAAAAAAAAAAAA";
        let q_str = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTCCCCCCCCCCCCCCCC";
        // 64 bp clean match + 16 bp mismatch tail.
        let mismatch = 4;
        let max_score = mismatch * 4; // 16
        let cap = std::cmp::max(16, std::cmp::max(t_str.len(), q_str.len()) >> 5);
        let mut wfs = WaveFronts::new_with_capacity(t_str, q_str, 64, mismatch, 2, 1, cap);
        let result = wfs.step_all(Some(max_score));
        assert_eq!(
            result, WaveFrontStepResult::ReachMaxScore,
            "should saturate inside the divergent tail"
        );
        // End-to-end backtrace path returns nothing because step_all
        // didn't ReachEnd. greedy_extend_align gives us the clean
        // prefix (plus any bp the wavefront reached within budget).
        let (t_part, q_part, score, t_consumed, q_consumed) =
            wfs.greedy_extend_align().expect("partial must exist");
        // Greedy picks the BEST-MATCH ENDPOINT (lowest-score
        // alignment, score=0 in this divergent-tail case) — exactly
        // the 64-bp clean prefix, NOT the score-saturated score=16
        // anchor with mismatches in the tail.
        assert_eq!(t_consumed, 64, "expected exactly 64 bp clean prefix");
        assert_eq!(q_consumed, 64);
        assert_eq!(score, 0, "clean-prefix endpoint should have score 0");
        // Returned alignment matches the input prefixes it covers.
        assert_valid_alignment(&t_str[..64], &q_str[..64], &t_part, &q_part);
        // Score consistency between returned + recomputed.
        assert_eq!(score_alignment(&t_part, &q_part, mismatch, 2, 1), score);
    }

    /// greedy_extend_align on an empty wavefront (no advance) returns
    /// None — no progress was made past the origin.
    #[test]
    fn greedy_extend_on_empty_returns_none() {
        let t_str = "ACGT";
        let q_str = "ACGT";
        let cap = 4;
        let wfs = WaveFronts::new_with_capacity(t_str, q_str, 8, 4, 2, 1, cap);
        // No step_all run → no advance → no wavefront progress.
        assert!(wfs.greedy_extend_align().is_none());
    }

    /// HiFi-style: 32 bp clean + 1 mismatch + 32 bp clean + 16 bp
    /// divergent tail. The criterion should INCLUDE the interior
    /// mismatch (because the post-mismatch advance pulls progress
    /// far past the mismatch cost) but STOP at the divergent tail.
    /// Expected output: 65 bp covered (32 + 1X + 32), score = 4.
    #[test]
    fn greedy_extend_includes_interior_mismatch_when_advance_pays_off() {
        let t_str = "ACGTACGTACGTACGTACGTACGTACGTACGTAACGTACGTACGTACGTACGTACGTACGTACGTAAAAAAAAAAAAAAAA";
        let q_str = "ACGTACGTACGTACGTACGTACGTACGTACGTCACGTACGTACGTACGTACGTACGTACGTACGTCCCCCCCCCCCCCCCC";
        //         |--- 32 bp clean ---||X|------ 32 bp clean -----||--- 16 bp divergent ---|
        let mismatch = 4;
        let cap = std::cmp::max(16, std::cmp::max(t_str.len(), q_str.len()) >> 5);
        let mut wfs = WaveFronts::new_with_capacity(t_str, q_str, 64, mismatch, 2, 1, cap);
        let result = wfs.step_all(Some(20));
        assert_eq!(result, WaveFrontStepResult::ReachMaxScore,
            "should saturate inside the divergent tail");
        let (_t_part, _q_part, score, t_consumed, q_consumed) =
            wfs.greedy_extend_align().expect("partial must exist");
        // Best-match endpoint = 32 + 1X + 32 = 65 bp on both sides,
        // score = 4 (1 mismatch). The criterion includes the mismatch
        // because the 32 subsequent matches pull min(x,y) far past
        // the mismatch cost.
        assert_eq!(t_consumed, 65);
        assert_eq!(q_consumed, 65);
        assert_eq!(score, mismatch);
    }

    /// Asymmetric: clean 32-bp prefix, then both strings diverge.
    /// Verifies the seed selection picks the diagonal that aligned
    /// the most bytes on BOTH sides (not just one). With the best-
    /// match endpoint criterion, greedy picks exactly the 32-bp
    /// clean prefix (lowest-score wins on tiebreak in the divergent
    /// tail).
    #[test]
    fn greedy_extend_picks_balanced_progress() {
        let t_str = "ACGTACGTACGTACGTACGTACGTACGTACGTTTTTTTTTTTTTTTTTTTTT";
        let q_str = "ACGTACGTACGTACGTACGTACGTACGTACGTAAAAAAAAAAAAAAAAAAAA";
        let cap = std::cmp::max(16, std::cmp::max(t_str.len(), q_str.len()) >> 5);
        let mismatch = 4;
        let max_score = 8;
        let mut wfs = WaveFronts::new_with_capacity(t_str, q_str, 32, mismatch, 2, 1, cap);
        let result = wfs.step_all(Some(max_score));
        assert_eq!(result, WaveFrontStepResult::ReachMaxScore);
        let (_t_part, _q_part, _score, t_consumed, q_consumed) =
            wfs.greedy_extend_align().expect("partial must exist");
        // Best-match endpoint at score 0 = the 32-bp clean prefix.
        assert_eq!(t_consumed, 32);
        assert_eq!(q_consumed, 32);
    }
}
