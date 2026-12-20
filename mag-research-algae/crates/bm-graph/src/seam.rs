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
    // (key, tag, weight, edge bits)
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
