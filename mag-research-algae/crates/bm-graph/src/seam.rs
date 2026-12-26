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
// BM_SEAM_DUMP_REF=1: also append each bucket's reference answer to that file (see dump_bucket).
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
    let f = *F.get_or_init(|| std::env::var("BM_SEAM").ok().and_then(|v| v.parse::<u8>().ok()).unwrap_or(0));
    #[cfg(test)]
    let f = f | TEST_FLAGS.load(Relaxed);
    f
}
/// Test builds only: extra seam flags switched on by a unit test (the environment is read once per process).
#[cfg(test)]
pub static TEST_FLAGS: std::sync::atomic::AtomicU8 = std::sync::atomic::AtomicU8::new(0);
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
///
/// With BM_SEAM_DUMP_REF=1 each bucket is followed by its reference answer, so a backend outside this program can
/// be checked against it: "BMRF", tuple count u64, then per tuple the key's `words` u64 words (word 0 first), the
/// u16 value and the u8 edge bits, all little-endian, in key order.
pub fn dump_bucket<const N: usize>(k: usize, c: &Kctx, min_c: u16, has_junc: bool, bucket: usize, chunks: &[Vec<u8>]) {
    let Some(m) = dump_file() else { return };
    static WITH_REF: OnceLock<bool> = OnceLock::new();
    let with_ref = *WITH_REF.get_or_init(|| std::env::var("BM_SEAM_DUMP_REF").map(|v| v == "1").unwrap_or(false));
    let total: u64 = chunks.iter().map(|c| c.len() as u64).sum();
    let mut buf = Vec::with_capacity(32 + total as usize);
    buf.extend_from_slice(b"BMSK");
    for v in [k as u32, N as u32, min_c as u32, has_junc as u32, bucket as u32] {
        buf.extend_from_slice(&v.to_le_bytes());
    }
    buf.extend_from_slice(&total.to_le_bytes());
    for c in chunks {
        buf.extend_from_slice(c);
    }
    if with_ref {
        let want = ref_count_bucket::<N>(chunks, k, c, min_c, has_junc);
        buf.extend_from_slice(b"BMRF");
        buf.extend_from_slice(&(want.len() as u64).to_le_bytes());
        for (key, v, obs) in &want {
            for w in key.0.iter() {
                buf.extend_from_slice(&w.to_le_bytes());
            }
            buf.extend_from_slice(&v.to_le_bytes());
            buf.push(*obs);
        }
    }
    m.lock().unwrap().write_all(&buf).expect("BM_SEAM_DUMP write failed");
}

/// Reference counter: decode every record, list every k-mer occurrence, sort by key, reduce runs.
/// Deliberately shares no data structure with the production path (no hash table, no Bloom prefilter).
pub fn ref_count_bucket<const N: usize>(chunks: &[Vec<u8>], k: usize, c: &Kctx, min_c: u16, has_junc: bool) -> Vec<(Km<N>, u16, u8)> {
    reduce(occurrences::<N>(chunks, k, c), min_c, has_junc)
}

/// Walks the record frames of one chunk without decoding bases. Returns the number of records, or an error for a
/// truncated or malformed frame (a record shorter than k, or a header or payload that runs past the end). A device
/// backend must run this (or its equivalent) before trusting lengths read from the chunk.
pub fn check_frames(ch: &[u8], k: usize) -> Result<usize, String> {
    let mut off = 0usize;
    let mut n = 0usize;
    while off < ch.len() {
        if off + 3 > ch.len() {
            return Err(format!("record {}: header truncated at byte {}", n, off));
        }
        let slen = (ch[off] as usize) | ((ch[off + 1] as usize) << 8);
        let tag = ch[off + 2] & 3;
        off += 3;
        if tag == 3 {
            if off + 2 > ch.len() {
                return Err(format!("record {}: weight truncated", n));
            }
            off += 2;
        }
        if slen < k {
            return Err(format!("record {}: {} bases, fewer than k = {}", n, slen, k));
        }
        let nbytes = (slen + 3) >> 2;
        if off + nbytes > ch.len() {
            return Err(format!("record {}: bases truncated ({} of {} bytes)", n, ch.len() - off, nbytes));
        }
        off += nbytes;
        n += 1;
    }
    Ok(n)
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

    // ---- Conformance group A: producer and decoder against an independent ledger ----

    use crate::table::{emit_seq_superkmers, emit_weighted_superkmers, SK_BUCKS, SK_MAX_LEN};
    use std::collections::BTreeMap;

    /// Packs k bases by the documented layout (base i at bit 2*(k-1-i)) without using Km's own code.
    fn pack_naive<const N: usize>(s: &[u8]) -> [u64; N] {
        let k = s.len();
        let mut w = [0u64; N];
        for (i, b) in s.iter().enumerate() {
            let bit = 2 * (k - 1 - i);
            w[bit / 64] |= (*b as u64) << (bit % 64);
        }
        w
    }

    /// (count, flags, edge bits) per canonical key, by naive enumeration of every k-mer of every read.
    /// `weights`: None for tags 0..2; Some(per-read block weights) for the weighted producer.
    type Ledger<const N: usize> = BTreeMap<[u64; N], (u32, u16, u8)>;
    fn ledger_add<const N: usize>(led: &mut Ledger<N>, read: &[u8], k: usize, tag: u8, cov_blk: Option<&[u16]>) {
        let mut st = 0usize;
        while st < read.len() {
            while st < read.len() && read[st] > 3 {
                st += 1;
            }
            let mut en = st;
            while en < read.len() && read[en] <= 3 {
                en += 1;
            }
            let seg = &read[st..en];
            if seg.len() >= k {
                for p in 0..=seg.len() - k {
                    let km = &seg[p..p + k];
                    let f = pack_naive::<N>(km);
                    let r = pack_naive::<N>(&revcomp(km));
                    let fwd = f <= r;
                    let w = match cov_blk {
                        Some(cb) => cb[(p >> 5).min(cb.len() - 1)].min(COUNT_SAT as u16),
                        None => 0,
                    };
                    if cov_blk.is_some() && w == 0 {
                        continue;
                    }
                    let mut ob = 0u8;
                    if p + k < seg.len() {
                        let nx = seg[p + k];
                        ob |= if fwd { 1 << nx } else { 1 << (4 + (3 - nx)) };
                    }
                    if p > 0 {
                        let pv = seg[p - 1];
                        ob |= if fwd { 1 << (4 + pv) } else { 1 << (3 - pv) };
                    }
                    let e = led.entry(if fwd { f } else { r }).or_insert((0, 0, 0));
                    match tag {
                        0 => e.0 += 1,
                        1 => e.1 |= FORCED,
                        2 => e.1 |= JUNC,
                        _ => e.0 += w as u32,
                    }
                    e.2 |= ob;
                }
            }
            st = en;
        }
    }
    fn ledger_tuples<const N: usize>(led: &Ledger<N>) -> Vec<(Km<N>, u16, u8)> {
        // Junction mode with threshold 0 keeps every key with its flags and its true (possibly zero) count.
        let mut v: Vec<(Km<N>, u16, u8)> =
            led.iter().map(|(key, (cnt, fl, ob))| (Km(*key), fl | (*cnt).min(COUNT_SAT) as u16, *ob)).collect();
        v.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        v
    }

    /// One input: bases (4 = ambiguous), tag, and block weights when the weighted producer is used.
    type Input = (Vec<u8>, u8, Option<Vec<u16>>);

    fn produce<const N: usize>(inputs: &[Input], k: usize, b_lo: usize, b_hi: usize) -> Vec<Vec<u8>> {
        let mut bucks: Vec<Vec<u8>> = vec![Vec::new(); b_hi - b_lo];
        let (mut mh, mut deq) = (Vec::new(), Vec::new());
        for (read, tag, cov) in inputs {
            match cov {
                Some(cb) => emit_weighted_superkmers(read, cb, k, b_lo, b_hi, &mut bucks, &mut mh, &mut deq),
                None => emit_seq_superkmers(read, k, *tag, b_lo, b_hi, &mut bucks, &mut mh, &mut deq),
            }
        }
        bucks
    }

    /// Producer + decoder + reduce over all buckets must equal the ledger, each key must live in one bucket, every
    /// frame must be well formed, and producing the buckets in ranges must give the same bytes as in one pass.
    fn producer_matches_ledger<const N: usize>(inputs: &[Input], k: usize) -> usize {
        let c = Kctx::new(k);
        let mut led: Ledger<N> = BTreeMap::new();
        for (read, tag, cov) in inputs {
            ledger_add(&mut led, read, k, if cov.is_some() { 3 } else { *tag }, cov.as_deref());
        }
        let bucks = produce::<N>(inputs, k, 0, SK_BUCKS);
        let mut all: Vec<(Km<N>, u16, u8)> = Vec::new();
        let mut owner: BTreeMap<[u64; N], usize> = BTreeMap::new();
        let mut n_occ = 0usize;
        for (b, ch) in bucks.iter().enumerate() {
            if ch.is_empty() {
                continue;
            }
            let nrec = check_frames(ch, k).expect("malformed frame from the producer");
            assert!(nrec > 0);
            let mut off = 0;
            while off < ch.len() {
                let slen = (ch[off] as usize) | ((ch[off + 1] as usize) << 8);
                assert!(slen >= k && slen <= SK_MAX_LEN, "record length {} outside k..=SK_MAX_LEN", slen);
                off += 3 + if ch[off + 2] & 3 == 3 { 2 } else { 0 } + ((slen + 3) >> 2);
            }
            let occ = occurrences::<N>(std::slice::from_ref(ch), k, &c);
            n_occ += occ.len();
            for o in &occ {
                let prev = owner.insert(o.0 .0, b);
                assert!(prev.is_none() || prev == Some(b), "one key in two buckets");
            }
            all.extend(reduce(occ, 0, true));
        }
        all.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        assert_eq!(all, ledger_tuples(&led), "producer and decoder differ from the ledger at k={}", k);
        // Bucket ranges (what a RAM-capped build does) give byte-identical buckets.
        for (lo, hi) in [(0usize, 1000usize), (1000, 1001), (1001, SK_BUCKS)] {
            let part = produce::<N>(inputs, k, lo, hi);
            for (i, ch) in part.iter().enumerate() {
                assert_eq!(ch, &bucks[lo + i], "bucket {} differs between range and full production", lo + i);
            }
        }
        n_occ
    }

    fn producer_inputs(k: usize) -> Vec<Input> {
        let mut seed = 0xA11CE ^ (k as u64) << 8;
        let mut v: Vec<Input> = Vec::new();
        // Lengths around k, a typical read, and both strands of each (paired strands).
        for len in [k - 1, k, k + 1, k + 2, k + 3, k + 4, 2 * k, 150.max(k + 31), 151.max(k + 32)] {
            let r = rng_seq(&mut seed, len);
            v.push((revcomp(&r), 0, None));
            v.push((r, 0, None));
        }
        // Ambiguous bases: at the ends, splitting into a segment of exactly k and one of k - 1, and runs of them.
        let mut r = rng_seq(&mut seed, 3 * k + 5);
        r[0] = 4;
        r[k + 1] = 4;
        r[2 * k + 1] = 4;
        let last = r.len() - 1;
        r[last] = 4;
        v.push((r.clone(), 0, None));
        v.push((r, 1, None));
        v.push((vec![4u8; k + 5], 0, None));
        // Equal minimizers everywhere: homopolymers and short repeats, on every tag.
        for unit in [vec![A], vec![T], vec![A, C], vec![A, T], vec![G, A, T, C], vec![A, A, C]] {
            let r: Vec<u8> = unit.iter().cycle().take(3 * k + 7).cloned().collect();
            for tag in 0..3u8 {
                v.push((r.clone(), tag, None));
            }
        }
        // A reverse-complement palindrome (even k only exists for even length; use an even-length read anyway).
        let half = rng_seq(&mut seed, k);
        let mut pal = half.clone();
        pal.extend(revcomp(&half));
        v.push((pal, 0, None));
        // Zero keys: all-A and all-T reads are the same canonical all-zero k-mer.
        v.push((vec![A; k + 40], 2, None));
        // The run limit: one bucket's run longer than SK_MAX_LEN, at the limit and one either side.
        for extra in [0usize, 1, 2] {
            v.push((vec![C; SK_MAX_LEN - 1 + extra], 0, None));
        }
        let long: Vec<u8> = [A, C, G].iter().cycle().take(2 * SK_MAX_LEN + 17).cloned().collect();
        v.push((long, 0, None));
        // Weighted records: weight changes at k-mer starts 31/32, zero weights (inactive), weights above the cap.
        let r = rng_seq(&mut seed, 64 + k + 40);
        v.push((r.clone(), 3, Some(vec![3, 0, 7, 7])));
        v.push((r.clone(), 3, Some(vec![1])));
        v.push((r.clone(), 3, Some(vec![0, 0])));
        v.push((r.clone(), 3, Some(vec![u16::MAX, 16_128, 16_127, 2])));
        v.push((r, 0, None));
        v.push((vec![G; 200], 3, Some(vec![5, 6, 5, 6, 5, 6, 5])));
        v
    }

    #[test]
    fn producer_and_decoder_match_ledger_all_widths() {
        assert!(producer_matches_ledger::<1>(&producer_inputs(19), 19) > 10_000);
        assert!(producer_matches_ledger::<1>(&producer_inputs(21), 21) > 10_000);
        assert!(producer_matches_ledger::<1>(&producer_inputs(31), 31) > 10_000);
        assert!(producer_matches_ledger::<2>(&producer_inputs(49), 49) > 10_000);
        assert!(producer_matches_ledger::<3>(&producer_inputs(73), 73) > 10_000);
        assert!(producer_matches_ledger::<3>(&producer_inputs(95), 95) > 10_000);
        assert!(producer_matches_ledger::<4>(&producer_inputs(119), 119) > 10_000);
    }

    /// The ledger test can fail: a producer that drops flanks, or a decoder that mis-orients edges, is caught.
    #[test]
    fn ledger_detects_a_dropped_flank() {
        let k = 31;
        let c = Kctx::new(k);
        // One random read, so each k-mer occurs once and no other record can supply the erased edge.
        let mut seed = 5;
        let inputs: Vec<Input> = vec![(rng_seq(&mut seed, 400), 0, None)];
        let mut led: Ledger<1> = BTreeMap::new();
        for (read, tag, cov) in &inputs {
            ledger_add(&mut led, read, k, if cov.is_some() { 3 } else { *tag }, cov.as_deref());
        }
        let mut bucks = produce::<1>(&inputs, k, 0, SK_BUCKS);
        {
            let mut all = Vec::new();
            for ch in &bucks {
                all.extend(reduce(occurrences::<1>(std::slice::from_ref(ch), k, &c), 0, true));
            }
            all.sort_unstable_by(|a, b| a.0.cmp(&b.0));
            assert_eq!(all, ledger_tuples(&led));
        }
        // Erase the flanks of the first record of the first non-empty bucket that has one.
        let mut changed = false;
        for ch in bucks.iter_mut() {
            if !ch.is_empty() && ch[2] >> 2 != 0b100_100 {
                ch[2] = (ch[2] & 3) | (4 << 2) | (4 << 5);
                changed = true;
                break;
            }
        }
        assert!(changed);
        let mut all = Vec::new();
        for ch in &bucks {
            all.extend(reduce(occurrences::<1>(std::slice::from_ref(ch), k, &c), 0, true));
        }
        all.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        assert_ne!(all, ledger_tuples(&led));
    }

    #[test]
    fn truncated_frames_are_rejected() {
        let k = 21;
        let x = fwd_kmer::<1>(k, 3);
        let good = rec(&x, 0, A, C, 0);
        assert_eq!(check_frames(&good, k), Ok(1));
        let mut two = good.clone();
        two.extend(rec(&x, 3, NONE, NONE, 9));
        assert_eq!(check_frames(&two, k), Ok(2));
        for cut in 1..two.len() {
            if cut == good.len() {
                continue;
            }
            assert!(check_frames(&two[..cut], k).is_err(), "cut at {} accepted", cut);
        }
        // A record shorter than k is malformed even when complete.
        assert!(check_frames(&rec(&x[..k - 1], 0, NONE, NONE, 0), k).is_err());
        assert_eq!(check_frames(&[], k), Ok(0));
    }

    // ---- The real builder, with the cross-check on, on inputs whose buckets take the two-pass path ----
    // In test builds the two-pass prefilter starts at 64 bytes per bucket (4,096 or 65,536 in release builds), so
    // these small inputs exercise the same code a real sample does.

    use crate::io::Reads;

    fn pack_reads(seqs: &[Vec<u8>]) -> Reads {
        let mut seq = Vec::new();
        let mut off = Vec::new();
        let mut lens = Vec::new();
        let mut nb = 0usize;
        for s in seqs {
            off.push(nb as u64);
            for &b in s {
                if nb & 31 == 0 {
                    seq.push(0u64);
                }
                *seq.last_mut().unwrap() |= (b as u64) << (2 * (nb & 31));
                nb += 1;
            }
            lens.push(s.len() as u16);
        }
        Reads {
            seq,
            q2: Vec::new(),
            off,
            lens,
            nmask: vec![0u64; (nb + 63) / 64 + 1],
            has_n: false,
            pair_sample: vec![0u16; seqs.len() / 2],
            nsamples: 1,
            read_len: seqs[0].len(),
            nbases: nb,
            active_pair: Vec::new(),
            retired_read: Vec::new(),
            q2_file: None,
            q2_words: 0,
        }
    }

    /// Reads tiling a random genome on both strands, with one error read, a low-complexity pair and a singleton.
    fn builder_reads(seed0: u64) -> (Vec<u8>, Vec<Vec<u8>>) {
        let mut seed = seed0;
        let gen = rng_seq(&mut seed, 700);
        let mut seqs: Vec<Vec<u8>> = Vec::new();
        for st in (0..=550).step_by(25) {
            let r = gen[st..st + 150].to_vec();
            seqs.push(revcomp(&r));
            seqs.push(r);
        }
        let mut err = gen[100..250].to_vec();
        err[75] = (err[75] + 1) & 3;
        seqs.push(err);
        seqs.push(rng_seq(&mut seed, 150));
        seqs.push([A, C].iter().cycle().take(150).cloned().collect());
        seqs.push([A, C].iter().cycle().take(150).cloned().collect());
        (gen, seqs)
    }

    fn build_checked<const N: usize>(k: usize, prev_k: usize, with_contigs: bool, flags: u8) -> usize {
        let (gen, mut seqs) = builder_reads(0xB01D ^ k as u64);
        let (pseudo, junc) = if with_contigs {
            // A previous-k contig over the first part, and a junction candidate into a tail covered by one read.
            let j = gen[560..700].to_vec();
            seqs.push(j.clone());
            seqs.push(gen[0..150].to_vec());
            (vec![gen[0..400].to_vec()], vec![j])
        } else {
            (Vec::new(), Vec::new())
        };
        // Some bucket must be at least 64 bytes, or the two-pass path is not reached.
        let inputs: Vec<Input> = seqs.iter().map(|s| (s.clone(), 0u8, None)).collect();
        assert!(produce::<N>(&inputs, k, 0, SK_BUCKS).iter().any(|b| b.len() >= 64));
        let reads = pack_reads(&seqs);
        TEST_FLAGS.store(flags, Relaxed);
        let before = CHECKED_BUCKETS.load(Relaxed);
        let t = crate::table::build_table::<N>(&reads, pseudo, junc, &[], prev_k, k, 2, 2, false, 2, 0);
        TEST_FLAGS.store(0, Relaxed);
        if flags & 1 != 0 {
            assert!(CHECKED_BUCKETS.load(Relaxed) > before, "the cross-check did not run");
        }
        t.n_kmers()
    }

    /// Serialises the builder tests, which share TEST_FLAGS.
    static BUILDER_LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());

    fn builder_case<const N: usize>(k: usize, prev_k: usize, with_contigs: bool) {
        let _g = BUILDER_LOCK.lock().unwrap_or_else(|e| e.into_inner());
        let plain = build_checked::<N>(k, prev_k, with_contigs, 0);
        assert!(plain > 0);
        // Cross-check on: any difference between the production counter (two-pass path) and the reference panics.
        assert_eq!(build_checked::<N>(k, prev_k, with_contigs, 1), plain);
        // Sorted commit, and the stand-in backend with simulated failures, give the same table size.
        assert_eq!(build_checked::<N>(k, prev_k, with_contigs, 3), plain);
        assert_eq!(build_checked::<N>(k, prev_k, with_contigs, 25), plain);
    }

    #[test]
    fn builder_two_pass_agrees_with_reference_reads_only() {
        builder_case::<1>(19, 19, false);
        builder_case::<1>(21, 21, false);
        builder_case::<1>(31, 31, false);
        builder_case::<2>(49, 49, false);
        builder_case::<3>(73, 73, false);
        builder_case::<3>(95, 95, false);
        builder_case::<4>(119, 119, false);
    }

    #[test]
    fn builder_two_pass_agrees_with_reference_contigs_and_junctions() {
        builder_case::<1>(31, 21, true);
        builder_case::<2>(49, 31, true);
        builder_case::<2>(63, 27, true);
        builder_case::<3>(73, 49, true);
        builder_case::<3>(95, 73, true);
        builder_case::<4>(119, 95, true);
    }

    /// The builder-level check can fail: with the deliberate-fault flag the build must panic.
    /// Ignored by default because the fault flag is process-wide and would also break table builds that other
    /// tests run at the same moment. Run it alone: `cargo test --release builder_cross_check -- --ignored`.
    #[test]
    #[ignore]
    #[should_panic]
    fn builder_cross_check_detects_a_fault() {
        let _g = BUILDER_LOCK.lock().unwrap_or_else(|e| e.into_inner());
        struct Reset;
        impl Drop for Reset {
            fn drop(&mut self) {
                TEST_FLAGS.store(0, Relaxed);
            }
        }
        let _r = Reset;
        build_checked::<1>(31, 31, false, 5);
    }
}
