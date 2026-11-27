//! Differential test: the band-sized rows and reused scratch of `WaveFronts` against the
//! original implementation (`reference`, test-only) on random sequence pairs: same step result,
//! score, backtrace and greedy-extension output.
use crate::reference;
use crate::{WaveFrontStepResult, WaveFronts};

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n.max(1)
    }
}

fn random_seq(rng: &mut Lcg, n: usize) -> Vec<u8> {
    (0..n).map(|_| b"ACGT"[rng.below(4) as usize]).collect()
}

fn mutate(rng: &mut Lcg, s: &[u8], rate_per_mille: u64) -> Vec<u8> {
    let mut out = Vec::with_capacity(s.len() + 8);
    for &b in s {
        if rng.below(1000) < rate_per_mille {
            match rng.below(3) {
                0 => out.push(b"ACGT"[rng.below(4) as usize]),
                1 => {}
                _ => {
                    out.push(b);
                    for _ in 0..=rng.below(3) {
                        out.push(b"ACGT"[rng.below(4) as usize]);
                    }
                }
            }
        } else {
            out.push(b);
        }
    }
    out
}

fn same_result(a: &WaveFrontStepResult, b: &reference::WaveFrontStepResult) -> bool {
    format!("{a:?}") == format!("{b:?}")
}

#[test]
fn banded_matches_reference() {
    let mut rng = Lcg(12345);
    let mut n = 0;
    // 40,000 pairs in a release build, 4,000 in a debug build (about 15 s either way).
    let n_cases = if cfg!(debug_assertions) { 4_000 } else { 40_000 };
    for case in 0..n_cases {
        let t: Vec<u8> = match case % 4 {
            0 => { let n = rng.below(40) as usize; random_seq(&mut rng, n) }
            1 => { let n = rng.below(300) as usize; random_seq(&mut rng, n) }
            2 => { let n = 100 + rng.below(700) as usize; random_seq(&mut rng, n) }
            _ => {
                // tandem repeat (period 1-8) with a random tail
                let p = 1 + rng.below(8) as usize;
                let unit = random_seq(&mut rng, p);
                let reps = 5 + rng.below(60) as usize;
                let mut t: Vec<u8> = unit.iter().cycle().take(p * reps).copied().collect();
                let tail_n = rng.below(50) as usize;
                t.extend(random_seq(&mut rng, tail_n));
                t
            }
        };
        let rate = [0u64, 2, 5, 10, 30, 100, 300][rng.below(7) as usize];
        let mut q = mutate(&mut rng, &t, rate);
        if rng.below(5) == 0 {
            // length skew (flank-like): extra tail on one side
            let extra_n = rng.below(150) as usize;
            let extra = random_seq(&mut rng, extra_n);
            if rng.below(2) == 0 { q.extend(extra) } else { let mut tt = t.clone(); tt.extend(extra); q = mutate(&mut rng, &tt, rate); }
        }
        let ts = String::from_utf8(t).unwrap();
        let qs = String::from_utf8(q).unwrap();
        let wf = [16u32, 32, 128, 384][rng.below(4) as usize];
        let (x, o, e) = [(4, 5, 1), (4, 6, 2), (2, 3, 1)][rng.below(3) as usize];
        let max_score = [16, 64, 256, 1024][rng.below(4) as usize];
        let cap = 1024;
        let mut a = WaveFronts::new_with_capacity(&ts, &qs, wf, x, o, e, cap);
        let mut b = reference::WaveFronts::new_with_capacity(&ts, &qs, wf, x, o, e, cap);
        let ra = a.step_all(Some(max_score));
        let rb = b.step_all(Some(max_score));
        assert!(same_result(&ra, &rb), "case {case}: step result {ra:?} vs {rb:?}");
        assert_eq!(a.score, b.score, "case {case}: score");
        if ra == WaveFrontStepResult::ReachEnd {
            assert_eq!(a.backtrace(), b.backtrace(), "case {case}: backtrace");
        }
        assert_eq!(a.greedy_extend_align(), b.greedy_extend_align(), "case {case}: greedy");
        n += 1;
    }
    assert_eq!(n, n_cases);
}

/// A run of `n` bases from a low-complexity source: homopolymers, short tandem units with
/// slips, or mixed, where equal-score paths (and so the tie-breaks) are common.
fn low_complexity(rng: &mut Lcg, n: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(n + 16);
    while out.len() < n {
        match rng.below(4) {
            0 => {
                let b = b"ACGT"[rng.below(4) as usize];
                for _ in 0..(1 + rng.below(25)) {
                    out.push(b);
                }
            }
            1 | 2 => {
                let p = 1 + rng.below(6) as usize;
                let unit = random_seq(rng, p);
                for _ in 0..(2 + rng.below(12)) {
                    out.extend_from_slice(&unit);
                    if rng.below(10) == 0 {
                        out.push(b"ACGT"[rng.below(4) as usize]);
                    }
                }
            }
            _ => {
                let m = rng.below(12) as usize;
                out.extend(random_seq(rng, m));
            }
        }
    }
    out.truncate(n);
    out
}

/// One long indel (a gap of `len` bases) on one side.
fn with_long_indel(rng: &mut Lcg, s: &[u8], len: usize) -> Vec<u8> {
    let at = rng.below(s.len() as u64 + 1) as usize;
    let mut out = s[..at].to_vec();
    if rng.below(2) == 0 {
        out.extend(random_seq(rng, len));
        out.extend_from_slice(&s[at..]);
    } else {
        out.extend_from_slice(&s[(at + len).min(s.len())..]);
    }
    out
}

/// The backtrace from the wavefront rows against the original's hash map, on the cases where
/// the first-reached edge matters most: low-complexity sequence (equal-score ties), long indels,
/// tight bands that make `reduce()` prune, large length skew, small score budgets (partial
/// alignments through `greedy_extend_align`) and long pairs. Every case must give the same step
/// result, score, backtrace strings and greedy extension as the original.
#[test]
fn row_backtrace_matches_reference_hard_cases() {
    let mut rng = Lcg(987_654_321);
    let n_cases = if cfg!(debug_assertions) { 3_000 } else { 60_000 };
    let mut pruned = 0usize;
    for case in 0..n_cases {
        let (t, q): (Vec<u8>, Vec<u8>) = match case % 6 {
            0 => {
                let n = 20 + rng.below(400) as usize;
                let t = low_complexity(&mut rng, n);
                let rate = [5u64, 20, 60][rng.below(3) as usize];
                let q = mutate(&mut rng, &t, rate);
                (t, q)
            }
            1 => {
                let n = 50 + rng.below(600) as usize;
                let t = random_seq(&mut rng, n);
                let len = 1 + rng.below(120) as usize;
                let m = mutate(&mut rng, &t, 5);
                let q = with_long_indel(&mut rng, &m, len);
                (t, q)
            }
            2 => {
                let n = 50 + rng.below(500) as usize;
                let t = low_complexity(&mut rng, n);
                let len = 1 + rng.below(60) as usize;
                let q = with_long_indel(&mut rng, &t, len);
                (t, q)
            }
            3 => {
                // flank-like: a clean prefix, then unrelated tails of different lengths
                let n = 10 + rng.below(200) as usize;
                let core = random_seq(&mut rng, n);
                let mut t = core.clone();
                let mut q = mutate(&mut rng, &core, 10);
                let tn = rng.below(200) as usize;
                let qn = rng.below(200) as usize;
                t.extend(random_seq(&mut rng, tn));
                q.extend(low_complexity(&mut rng, qn));
                (t, q)
            }
            4 => {
                let n = 1000 + rng.below(2000) as usize;
                let t = random_seq(&mut rng, n);
                let rate = [2u64, 10, 30][rng.below(3) as usize];
                let mut q = mutate(&mut rng, &t, rate);
                if rng.below(2) == 0 {
                    let len = 20 + rng.below(300) as usize;
                    q = with_long_indel(&mut rng, &q, len);
                }
                (t, q)
            }
            _ => {
                let n = rng.below(120) as usize;
                let t = low_complexity(&mut rng, n);
                let m = rng.below(120) as usize;
                let lc = rng.below(3) == 0;
                let q = if lc { low_complexity(&mut rng, m) } else { mutate(&mut rng, &t, 100) };
                (t, q)
            }
        };
        let ts = String::from_utf8(t).unwrap();
        let qs = String::from_utf8(q).unwrap();
        // tight bands make reduce() prune; 384 is PANGEA's gap band, 32 its flank band
        let wf = [4u32, 8, 16, 32, 64, 384][rng.below(6) as usize];
        let (x, o, e) = [(4, 5, 1), (4, 6, 2), (2, 3, 1), (3, 0, 1), (1, 1, 1)][rng.below(5) as usize];
        let max_score = [8, 16, 64, 256, 2048][rng.below(5) as usize];
        let mut a = WaveFronts::new_with_capacity(&ts, &qs, wf, x, o, e, 1024);
        let mut b = reference::WaveFronts::new_with_capacity(&ts, &qs, wf, x, o, e, 1024);
        let narrowed_before = crate::REDUCE_NARROWED.with(|c| c.get());
        let ra = a.step_all(Some(max_score));
        if crate::REDUCE_NARROWED.with(|c| c.get()) > narrowed_before {
            pruned += 1;
        }
        let rb = b.step_all(Some(max_score));
        assert!(same_result(&ra, &rb), "case {case}: step result {ra:?} vs {rb:?}");
        assert_eq!(a.score, b.score, "case {case}: score");
        if ra == WaveFrontStepResult::ReachEnd {
            assert_eq!(a.backtrace(), b.backtrace(), "case {case}: backtrace ({} / {} bp, wf {wf})", ts.len(), qs.len());
        }
        assert_eq!(a.greedy_extend_align(), b.greedy_extend_align(), "case {case}: greedy");
    }
    // pairs on which reduce() actually narrowed the wavefront at least once
    eprintln!("row_backtrace_matches_reference_hard_cases: {pruned} of {n_cases} pairs pruned by reduce()");
    assert!(pruned > n_cases / 10, "too few pruned cases: {pruned}");
}
