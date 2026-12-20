// seam.rs — the k-mer counter seam of the CPU table builder, with a simple reference counter.
//
// One bucket of super-k-mer records goes in; one fully reduced tuple per kept canonical k-mer comes out. Every
// occurrence of a k-mer is in one bucket (records are routed by minimizer), so a bucket is a complete unit of work.
// The builder commits each tuple once: Shard::insert_batch replaces a count on a key match, it does not add.
//
// Record layout (written by emit_seq_superkmers / emit_weighted_superkmers in table.rs):
//   u16 slen            number of bases
//   u8  hdr             tag (bits 0-1) | left flank base (bits 2-4) | right flank base (bits 5-7); flank >= 4: none
//   u16 w               only when tag == 3: weight of a retired-read record
//   (slen + 3) / 4 bytes of 2-bit bases, first base in the low bits
// tag 0: read (count 1), 1: previous-k contig (FORCED), 2: junction candidate (JUNC), 3: weighted (count w).
//
// Output tuple (key, v, obs): v = count in COUNT_MASK plus FORCED / JUNC, obs = edge bits OR-ed over all occurrences.
// Keep rule and output value match build_table_ex_ram_flat_ret.
//
// BM_SEAM (bit flags, off by default):
//   1  check: every bucket is also counted by ref_count_bucket (sort and reduce, no hash table) and the two sorted
//      tuple lists must be equal; any difference aborts the run with the first differing tuple.
//   2  commit tuples in key order instead of local-map order (what a backend with sorted output would do).
//   4  self-test of the check: flip one edge bit in the production tuples of each non-empty bucket; the run must abort.
//   8  substitute: a stand-in backend (the reference counter) produces the tuples that are committed, in key order,
//      through the same shard buffers and insert_batch as the production tuples. The production counter still runs
//      (its candidate count feeds a log statistic) but its tuples are not committed.
//  16  with 8: the stand-in "fails" on every 7th bucket and that bucket falls back to the production tuples, as a
//      real backend would on an out-of-memory or device error.
// BM_SEAM_DUMP=<file>: append every bucket (header + records) to <file>, as fixtures for other backends.
use crate::kmer::{Kctx, Km, Okm};
use crate::table::{COUNT_MASK, FORCED, JUNC};
use std::io::Write;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::sync::{Mutex, OnceLock};

const COUNT_SAT: u32 = 0x3F00;

pub static CHECKED_BUCKETS: AtomicU64 = AtomicU64::new(0);
pub static CHECKED_TUPLES: AtomicU64 = AtomicU64::new(0);

fn flags() -> u8 {
    static F: OnceLock<u8> = OnceLock::new();
    *F.get_or_init(|| std::env::var("BM_SEAM").ok().and_then(|v| v.parse::<u8>().ok()).unwrap_or(0))
}
#[inline]
pub fn check() -> bool {
    flags() & 1 != 0
}
#[inline]
pub fn sorted_commit() -> bool {
    flags() & 2 != 0
}

#[inline]
pub fn substitute() -> bool {
    flags() & 8 != 0
}

pub static SUB_BUCKETS: AtomicU64 = AtomicU64::new(0);
pub static SUB_FALLBACKS: AtomicU64 = AtomicU64::new(0);

/// The backend side of the seam. `None` means the backend could not do this bucket and the caller must commit the
/// production tuples instead. The stand-in is the reference counter; a device backend replaces this body.
pub fn backend_count_bucket<const N: usize>(
    chunks: &[Vec<u8>],
    k: usize,
    c: &Kctx,
    min_c: u16,
    has_junc: bool,
    bucket: usize,
) -> Option<Vec<(Km<N>, u16, u8)>> {
    if flags() & 16 != 0 && (bucket + k) % 7 == 0 {
        SUB_FALLBACKS.fetch_add(1, Relaxed);
        return None;
    }
    SUB_BUCKETS.fetch_add(1, Relaxed);
    Some(ref_count_bucket::<N>(chunks, k, c, min_c, has_junc))
}

fn dump_file() -> Option<&'static Mutex<std::fs::File>> {
    static D: OnceLock<Option<Mutex<std::fs::File>>> = OnceLock::new();
    D.get_or_init(|| {
        let p = std::env::var("BM_SEAM_DUMP").ok()?;
        let f = std::fs::OpenOptions::new().create(true).append(true).open(p).expect("cannot open BM_SEAM_DUMP file");
        Some(Mutex::new(f))
    })
    .as_ref()
}
#[inline]
pub fn dumping() -> bool {
    dump_file().is_some()
}

/// Appends one bucket: "BMSK", k u32, words u32, min_c u32, has_junc u32, bucket u32, bytes u64, then the records.
pub fn dump_bucket(k: usize, words: usize, min_c: u16, has_junc: bool, bucket: usize, chunks: &[Vec<u8>]) {
    let Some(m) = dump_file() else { return };
    let total: u64 = chunks.iter().map(|c| c.len() as u64).sum();
    let mut buf = Vec::with_capacity(32 + total as usize);
    buf.extend_from_slice(b"BMSK");
    for v in [k as u32, words as u32, min_c as u32, has_junc as u32, bucket as u32] {
        buf.extend_from_slice(&v.to_le_bytes());
    }
    buf.extend_from_slice(&total.to_le_bytes());
    for c in chunks {
        buf.extend_from_slice(c);
    }
    m.lock().unwrap().write_all(&buf).expect("BM_SEAM_DUMP write failed");
}

/// Reference counter: decode every record, list every k-mer occurrence, sort by key, reduce runs.
/// Deliberately shares no data structure with the production path (no hash table, no Bloom prefilter).
pub fn ref_count_bucket<const N: usize>(chunks: &[Vec<u8>], k: usize, c: &Kctx, min_c: u16, has_junc: bool) -> Vec<(Km<N>, u16, u8)> {
    reduce(occurrences::<N>(chunks, k, c), min_c, has_junc)
}

/// Decodes the records of one bucket into one (key, tag, weight, edge bits) entry per k-mer occurrence.
pub fn occurrences<const N: usize>(chunks: &[Vec<u8>], k: usize, c: &Kctx) -> Vec<(Km<N>, u8, u16, u8)> {
    let mut occ: Vec<(Km<N>, u8, u16, u8)> = Vec::new();
    let mut seq: Vec<u8> = Vec::new();
    for ch in chunks {
        let mut off = 0usize;
        while off < ch.len() {
            let slen = (ch[off] as usize) | ((ch[off + 1] as usize) << 8);
            let hdr = ch[off + 2];
            let tag = hdr & 3;
            let lb = (hdr >> 2) & 7;
            let rb = (hdr >> 5) & 7;
            off += 3;
            let w = if tag == 3 {
                let v = (ch[off] as u16) | ((ch[off + 1] as u16) << 8);
                off += 2;
                v
            } else {
                0
            };
            let nbytes = (slen + 3) >> 2;
            seq.clear();
            for j in 0..slen {
                seq.push((ch[off + (j >> 2)] >> (2 * (j & 3))) & 3);
            }
            off += nbytes;
            let mut x = Okm::<N>::new();
            for idx in 0..slen {
                x.push(seq[idx], c);
                if idx + 1 < k {
                    continue;
                }
                let p = idx + 1 - k;
                let (key, o) = x.canon();
                let next = if idx + 1 < slen { seq[idx + 1] } else { rb };
                let prev = if p > 0 { seq[p - 1] } else { lb };
                let mut ob = 0u8;
                if next < 4 {
                    ob |= if o == 0 { 1 << next } else { 1 << (4 + (3 - next)) };
                }
                if prev < 4 {
                    ob |= if o == 0 { 1 << (4 + prev) } else { 1 << (3 - prev) };
                }
                occ.push((key, tag, w, ob));
            }
        }
    }
    occ
}

/// Sorts occurrences by key and reduces each run to one tuple. Counts combine as min(COUNT_SAT, a + b); flags and
/// edge bits are OR-ed independently of the count, so the result does not depend on the order of the occurrences.
pub fn reduce<const N: usize>(mut occ: Vec<(Km<N>, u8, u16, u8)>, min_c: u16, has_junc: bool) -> Vec<(Km<N>, u16, u8)> {
    occ.sort_unstable_by(|a, b| a.0.cmp(&b.0));
    let mut out = Vec::new();
    let mut i = 0usize;
    while i < occ.len() {
        let key = occ[i].0;
        let (mut cnt, mut fl, mut obs) = (0u32, 0u16, 0u8);
        while i < occ.len() && occ[i].0 == key {
            let (_, tag, w, ob) = occ[i];
            match tag {
                0 => cnt = cnt.saturating_add(1),
                1 => fl |= FORCED,
                2 => fl |= JUNC,
                _ => cnt = cnt.saturating_add(w as u32),
            }
            obs |= ob;
            i += 1;
        }
        let v = fl | (cnt.min(COUNT_SAT) as u16);
        let keep = (v & COUNT_MASK) >= min_c || (v & FORCED) != 0 || (has_junc && (v & JUNC) != 0);
        if keep {
            out.push((key, if has_junc { v } else { (v & COUNT_MASK).max(1) }, obs));
        }
    }
    out
}

/// Compares the production tuples of one bucket (any order) with the reference tuples (key order).
pub fn compare_bucket<const N: usize>(k: usize, bucket: usize, got: &mut Vec<(Km<N>, u16, u8)>, want: &[(Km<N>, u16, u8)]) {
    got.sort_unstable_by(|a, b| a.0.cmp(&b.0));
    if flags() & 4 != 0 && !got.is_empty() {
        got[0].2 ^= 1;
    }
    if got.as_slice() != want {
        let n = got.len().min(want.len());
        let at = (0..n).find(|&i| got[i] != want[i]).unwrap_or(n);
        panic!(
            "[seam] k={} bucket {}: production and reference counters differ ({} vs {} tuples); first difference at {}: got {:?}, want {:?}",
            k,
            bucket,
            got.len(),
            want.len(),
            at,
            got.get(at),
            want.get(at)
        );
    }
    CHECKED_BUCKETS.fetch_add(1, Relaxed);
    CHECKED_TUPLES.fetch_add(want.len() as u64, Relaxed);
}

pub fn report() {
    if substitute() {
        eprintln!(
            "[seam] stand-in backend committed {} buckets, {} fell back to the production counter",
            SUB_BUCKETS.load(Relaxed),
            SUB_FALLBACKS.load(Relaxed)
        );
    }
    if check() {
        eprintln!(
            "[seam] reference counter agreed on {} buckets, {} tuples{}",
            CHECKED_BUCKETS.load(Relaxed),
            CHECKED_TUPLES.load(Relaxed),
            if sorted_commit() { " (tuples committed in key order)" } else { "" }
        );
    }
}

// Conformance group B (reduction) of the port plan: hand-worked values for the reference counter, and the same
// occurrences through the production LocalMap (single pass). Group A's multi-word ordering rule is pinned here too.
#[cfg(test)]
mod tests {
    use super::*;
    use crate::table::LocalMap;

    const A: u8 = 0;
    const C: u8 = 1;
    const G: u8 = 2;
    const T: u8 = 3;
    const NONE: u8 = 4;

    /// One record: bases as codes, tag, left and right flank (NONE = absent), weight (written only for tag 3).
    fn rec(seq: &[u8], tag: u8, lb: u8, rb: u8, w: u16) -> Vec<u8> {
        let mut v = Vec::new();
        v.extend_from_slice(&(seq.len() as u16).to_le_bytes());
        v.push(tag | (lb << 2) | (rb << 5));
        if tag == 3 {
            v.extend_from_slice(&w.to_le_bytes());
        }
        let mut bytes = vec![0u8; (seq.len() + 3) / 4];
        for (j, b) in seq.iter().enumerate() {
            bytes[j >> 2] |= b << (2 * (j & 3));
        }
        v.extend_from_slice(&bytes);
        v
    }

    fn rng_seq(seed: &mut u64, n: usize) -> Vec<u8> {
        (0..n)
            .map(|_| {
                *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                ((*seed >> 62) & 3) as u8
            })
            .collect()
    }

    fn key_of<const N: usize>(seq: &[u8], c: &Kctx) -> Km<N> {
        Okm::<N>::from_codes(seq, c).canon().0
    }

    /// The production single-pass reduction: every occurrence into LocalMap, then the builder's keep rule.
    fn production_one_pass<const N: usize>(occ: &[(Km<N>, u8, u16, u8)], min_c: u16, has_junc: bool) -> Vec<(Km<N>, u16, u8)> {
        let mut lm = LocalMap::<N>::new(1024);
        for (key, tag, w, ob) in occ {
            let h = key.hash();
            if *tag == 3 {
                lm.add_w(key, h, *w, *ob);
            } else {
                lm.add(key, h, *tag, *ob);
            }
        }
        let mut out = Vec::new();
        for (i, key) in lm.keys.iter().enumerate() {
            if key.is_empty() {
                continue;
            }
            let v = lm.cnt[i];
            let keep = (v & COUNT_MASK) >= min_c || (v & FORCED) != 0 || (has_junc && (v & JUNC) != 0);
            if keep {
                out.push((*key, if has_junc { v } else { (v & COUNT_MASK).max(1) }, lm.obs[i]));
            }
        }
        out.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        out
    }

    /// Reference and production on the same records; returns the agreed tuples.
    fn both<const N: usize>(chunks: &[Vec<u8>], k: usize, min_c: u16, has_junc: bool) -> Vec<(Km<N>, u16, u8)> {
        let c = Kctx::new(k);
        let occ = occurrences::<N>(chunks, k, &c);
        let want = reduce(occ.clone(), min_c, has_junc);
        let mut rev = occ.clone();
        rev.reverse();
        assert_eq!(reduce(rev.clone(), min_c, has_junc), want, "reference depends on occurrence order");
        assert_eq!(production_one_pass(&occ, min_c, has_junc), want, "production differs from reference");
        assert_eq!(production_one_pass(&rev, min_c, has_junc), want, "production depends on occurrence order");
        want
    }

    /// A random k-mer whose forward strand is the canonical one (and is not its own reverse complement).
    fn fwd_kmer<const N: usize>(k: usize, seed: u64) -> Vec<u8> {
        let c = Kctx::new(k);
        let mut s = seed;
        loop {
            let v = rng_seq(&mut s, k);
            let o = Okm::<N>::from_codes(&v, &c);
            if o.f < o.r {
                return v;
            }
        }
    }
    fn revcomp(s: &[u8]) -> Vec<u8> {
        s.iter().rev().map(|b| 3 - b).collect()
    }
    fn n_recs(seq: &[u8], tag: u8, n: usize) -> Vec<u8> {
        let one = rec(seq, tag, NONE, NONE, 0);
        let mut v = Vec::with_capacity(one.len() * n);
        for _ in 0..n {
            v.extend_from_slice(&one);
        }
        v
    }

    fn reduction_cases<const N: usize>(k: usize) {
        let c = Kctx::new(k);
        let x = fwd_kmer::<N>(k, 1);
        let kx = key_of::<N>(&x, &c);

        // All four tags on one key: 3 reads + weight 5, FORCED and JUNC set.
        let mut ch = n_recs(&x, 0, 3);
        ch.extend(rec(&x, 1, NONE, NONE, 0));
        ch.extend(rec(&x, 2, NONE, NONE, 0));
        ch.extend(rec(&x, 3, NONE, NONE, 5));
        assert_eq!(both::<N>(&[ch.clone()], k, 2, true), vec![(kx, FORCED | JUNC | 8, 0)]);
        // Without junction mode the flags are stripped.
        assert_eq!(both::<N>(&[ch], k, 2, false), vec![(kx, 8, 0)]);

        // FORCED only: kept with a zero count in junction mode, floored to 1 otherwise.
        let ch = rec(&x, 1, NONE, NONE, 0);
        assert_eq!(both::<N>(&[ch.clone()], k, 2, true), vec![(kx, FORCED, 0)]);
        assert_eq!(both::<N>(&[ch], k, 2, false), vec![(kx, 1, 0)]);

        // JUNC only: kept with a zero count in junction mode, dropped otherwise.
        let ch = rec(&x, 2, NONE, NONE, 0);
        assert_eq!(both::<N>(&[ch.clone()], k, 2, true), vec![(kx, JUNC, 0)]);
        assert_eq!(both::<N>(&[ch], k, 2, false), vec![]);

        // A bucket with no tag-2 record under junction mode: counts keep their value, nothing is floored.
        assert_eq!(both::<N>(&[n_recs(&x, 0, 2)], k, 2, true), vec![(kx, 2, 0)]);

        // Read counts around the threshold and at 15/16 and 511/512/513.
        assert_eq!(both::<N>(&[n_recs(&x, 0, 1)], k, 2, false), vec![]);
        for n in [2usize, 15, 16, 511, 512, 513] {
            assert_eq!(both::<N>(&[n_recs(&x, 0, n)], k, 2, false), vec![(kx, n as u16, 0)]);
        }

        // Weights 0, 1, threshold - 1, threshold, threshold + 1 with threshold 4.
        for (w, kept) in [(0u16, false), (1, false), (3, false), (4, true), (5, true)] {
            let got = both::<N>(&[rec(&x, 3, NONE, NONE, w)], k, 4, false);
            assert_eq!(got, if kept { vec![(kx, w, 0)] } else { vec![] }, "weight {}", w);
        }
        // Two partial weights of 2 and 3 are one total of 5, never the last writer.
        let mut ch = rec(&x, 3, NONE, NONE, 2);
        ch.extend(rec(&x, 3, NONE, NONE, 3));
        assert_eq!(both::<N>(&[ch], k, 5, false), vec![(kx, 5, 0)]);

        // The cap: COUNT_SAT - 1, COUNT_SAT, and one past it by a read and by a weight.
        let sat = COUNT_SAT as u16;
        assert_eq!(both::<N>(&[rec(&x, 3, NONE, NONE, sat - 1)], k, 2, false), vec![(kx, sat - 1, 0)]);
        assert_eq!(both::<N>(&[rec(&x, 3, NONE, NONE, sat)], k, 2, false), vec![(kx, sat, 0)]);
        let mut ch = rec(&x, 3, NONE, NONE, sat);
        ch.extend(rec(&x, 0, NONE, NONE, 0));
        assert_eq!(both::<N>(&[ch], k, 2, false), vec![(kx, sat, 0)]);
        let mut ch = rec(&x, 3, NONE, NONE, sat - 1);
        ch.extend(rec(&x, 3, NONE, NONE, 2));
        assert_eq!(both::<N>(&[ch], k, 2, false), vec![(kx, sat, 0)]);
        // A weight above the cap in a single record is clamped.
        assert_eq!(both::<N>(&[rec(&x, 3, NONE, NONE, u16::MAX)], k, 2, false), vec![(kx, sat, 0)]);
        // Flags survive saturation, and edge bits are still OR-ed after it.
        let mut ch = rec(&x, 3, NONE, NONE, sat);
        ch.extend(rec(&x, 1, NONE, NONE, 0));
        ch.extend(rec(&x, 0, A, NONE, 0));
        assert_eq!(both::<N>(&[ch], k, 2, true), vec![(kx, FORCED | sat, 1 << 4)]);

        // Edge bits. Forward occurrence with left flank A and right flank C: next C is bit 1, previous A is bit 4.
        let fw = rec(&x, 0, A, C, 0);
        // The same site read from the other strand: the record is the reverse complement, flanks G (left) and T (right).
        let rv = rec(&revcomp(&x), 0, G, T, 0);
        let mut ch = fw.clone();
        ch.extend(fw.clone());
        assert_eq!(both::<N>(&[ch], k, 2, false), vec![(kx, 2, 0x12)]);
        let mut ch = fw.clone();
        ch.extend(rv.clone());
        assert_eq!(both::<N>(&[ch], k, 2, false), vec![(kx, 2, 0x12)]);
        // Asymmetric flanks: only a left flank T on the forward strand is bit 4 + 3.
        let mut ch = rec(&x, 0, T, NONE, 0);
        ch.extend(rec(&x, 0, NONE, NONE, 0));
        assert_eq!(both::<N>(&[ch], k, 2, false), vec![(kx, 2, 0x80)]);
        // Internal neighbours override the header flanks: x followed by G inside one record, header right flank T.
        let mut xg = x.clone();
        xg.push(G);
        let ky = key_of::<N>(&xg[1..], &c);
        let mut ch = rec(&xg, 0, NONE, T, 0);
        ch.extend(rec(&xg, 0, NONE, T, 0));
        let got = both::<N>(&[ch], k, 2, false);
        let ex = got.iter().find(|t| t.0 == kx).unwrap();
        assert_eq!((ex.1, ex.2), (2, 1 << G));
        assert!(got.iter().any(|t| t.0 == ky && t.1 == 2));
        assert_eq!(got.len(), if kx == ky { 1 } else { 2 });

        // Records split across chunks reduce the same as in one chunk.
        let one = n_recs(&x, 0, 4);
        let half = n_recs(&x, 0, 2);
        assert_eq!(both::<N>(&[half.clone(), half], k, 2, false), both::<N>(&[one], k, 2, false));
    }

    #[test]
    fn reduction_hand_values_all_widths() {
        reduction_cases::<1>(19);
        reduction_cases::<1>(21);
        reduction_cases::<1>(31);
        reduction_cases::<2>(49);
        reduction_cases::<3>(73);
        reduction_cases::<3>(95);
        reduction_cases::<4>(119);
    }

    /// 266,306 records of weight 16,128 sum to 4,294,983,168, past u32. The count must stay at the cap.
    #[test]
    fn overflow_example_stays_at_cap() {
        let k = 21;
        let c = Kctx::new(k);
        let x = fwd_kmer::<1>(k, 7);
        let one = rec(&x, 3, NONE, NONE, COUNT_SAT as u16);
        let mut ch = Vec::with_capacity(one.len() * 266_306);
        for _ in 0..266_306 {
            ch.extend_from_slice(&one);
        }
        let occ = occurrences::<1>(&[ch], k, &c);
        assert_eq!(occ.len(), 266_306);
        let want = vec![(key_of::<1>(&x, &c), COUNT_SAT as u16, 0)];
        assert_eq!(reduce(occ.clone(), 2, false), want);
        assert_eq!(production_one_pass(&occ, 2, false), want);
    }

    /// Multi-word keys order by word 0 first (the low 32 bases), not by the most significant word. The canonical
    /// strand and the key order of every backend must follow this rule.
    #[test]
    fn multiword_order_is_word0_first() {
        assert!(Km::<2>([1, 0]) > Km::<2>([0, 1]));
        for (k, words) in [(49usize, 2usize), (73, 3), (95, 3), (119, 4)] {
            let mut seed = 0xC0FFEE ^ k as u64;
            let mut disagreements = 0;
            for _ in 0..2000 {
                let s = rng_seq(&mut seed, k);
                macro_rules! go {
                    ($n:literal) => {{
                        let c = Kctx::new(k);
                        let o = Okm::<$n>::from_codes(&s, &c);
                        let (f, r) = (o.f.0, o.r.0);
                        let word0_first = f <= r;
                        let mut fm = f;
                        let mut rm = r;
                        fm.reverse();
                        rm.reverse();
                        let msw_first = fm <= rm;
                        let (key, orient) = o.canon();
                        assert_eq!(orient == 0, word0_first);
                        assert_eq!(key.0, if word0_first { f } else { r });
                        if word0_first != msw_first {
                            disagreements += 1;
                        }
                    }};
                }
                match words {
                    2 => go!(2),
                    3 => go!(3),
                    _ => go!(4),
                }
            }
            assert!(disagreements > 0, "k={}: the two orders never disagreed, the test proves nothing", k);
        }
    }

    /// The reference output is in ascending key order, for a bucket of many distinct multi-word keys.
    #[test]
    fn reference_output_is_key_sorted() {
        let k = 73;
        let mut seed = 99;
        let mut ch = Vec::new();
        for _ in 0..300 {
            let s = rng_seq(&mut seed, k + 20);
            ch.extend(rec(&s, 0, NONE, NONE, 0));
            ch.extend(rec(&s, 0, NONE, NONE, 0));
        }
        let got = both::<3>(&[ch], k, 2, false);
        assert!(got.len() > 1000);
        assert!(got.windows(2).all(|w| w[0].0 < w[1].0));
    }
}
