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
