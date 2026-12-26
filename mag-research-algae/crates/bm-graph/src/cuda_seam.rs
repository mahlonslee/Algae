// CUDA counter backend for the counter seam (see seam.rs), loaded at run time. Off unless BM_CUDA_LIB names a
// shared library built from gpu/cuda/bm_gpu_count.cu with -DBM_LIB; the assembler has no build-time dependency on it.
//
// The device wants large batches, so this backend does not sit in the per-bucket loop. `count_stage` runs before
// that loop over all buckets of one bucket batch: it walks record frames on the host, sends groups of buckets (up to
// BM_CUDA_MAX_OCC k-mer occurrences, default 16,000,000) to the device, and returns each bucket's reduced tuples. The
// per-bucket loop then commits those tuples through the same path the stand-in backend uses, and skips its own count.
//
// A bucket comes back as `None`, and is counted by the production CPU counter, when its frames are malformed, when
// it alone exceeds the group limit, or when the device call fails for its group.
//
// Memory: the tuples of every bucket of the batch are held until the loop commits them (8 * N + 8 bytes each).
// One device client at a time: calls are serialised here.
// Device results are not taken on trust: every BM_CUDA_AUDIT-th bucket (default 64, 0 turns it off) is recounted by
// the reference counter in the per-bucket loop, and any difference aborts the run (see `audit` and `audit_bucket`).
// BM_CUDA_CORRUPT=1 (test hook) flips one count bit in the first tuple of every device bucket, to prove the audit.
// BM_CUDA_FAIL_EVERY=n (test hook) fails every n-th group, to exercise the fallback.

use crate::kmer::Km;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::sync::{Mutex, OnceLock};

type CountFn = unsafe extern "C" fn(
    *const u8, u64, *const u32, *const u64, *const u32, *const u32, u32, u64, u32, u32, u32, u32,
    *mut u64, *mut *const u64, *mut *const u32, *mut *const u32,
) -> i32;
type TimesFn = unsafe extern "C" fn(*mut f64);

struct Lib {
    count: CountFn,
    times: Option<TimesFn>,
    max_occ: u64,
}

static CALL: Mutex<()> = Mutex::new(());
static DEV_BUCKETS: AtomicU64 = AtomicU64::new(0);
static CPU_BUCKETS: AtomicU64 = AtomicU64::new(0);
static GROUPS: AtomicU64 = AtomicU64::new(0);
static FAILED_GROUPS: AtomicU64 = AtomicU64::new(0);
static TUPLES: AtomicU64 = AtomicU64::new(0);
static AUDITED: AtomicU64 = AtomicU64::new(0);
static HOST_NS: AtomicU64 = AtomicU64::new(0);
static CALL_NS: AtomicU64 = AtomicU64::new(0);

#[cfg(unix)]
fn load() -> Option<Lib> {
    use std::ffi::{c_char, c_int, c_void, CString};
    extern "C" {
        fn dlopen(filename: *const c_char, flag: c_int) -> *mut c_void;
        fn dlsym(handle: *mut c_void, symbol: *const c_char) -> *mut c_void;
    }
    let path = std::env::var("BM_CUDA_LIB").ok()?;
    let cpath = CString::new(path.clone()).ok()?;
    let h = unsafe { dlopen(cpath.as_ptr(), 2) };
    if h.is_null() {
        eprintln!("[cuda] cannot load BM_CUDA_LIB={}; counting on the CPU", path);
        return None;
    }
    let f = unsafe { dlsym(h, b"bm_cuda_count_group\0".as_ptr() as *const c_char) };
    if f.is_null() {
        eprintln!("[cuda] {} has no bm_cuda_count_group; counting on the CPU", path);
        return None;
    }
    let t = unsafe { dlsym(h, b"bm_cuda_times\0".as_ptr() as *const c_char) };
    let max_occ = std::env::var("BM_CUDA_MAX_OCC").ok().and_then(|v| v.parse::<u64>().ok()).unwrap_or(16_000_000).clamp(1, 1 << 31);
    eprintln!("[cuda] counter backend loaded from {} (group limit {} occurrences)", path, max_occ);
    Some(Lib {
        count: unsafe { std::mem::transmute::<*mut c_void, CountFn>(f) },
        times: if t.is_null() { None } else { Some(unsafe { std::mem::transmute::<*mut c_void, TimesFn>(t) }) },
        max_occ,
    })
}
#[cfg(not(unix))]
fn load() -> Option<Lib> {
    if std::env::var("BM_CUDA_LIB").is_ok() {
        eprintln!("[cuda] BM_CUDA_LIB is only supported on Linux builds so far; counting on the CPU");
    }
    None
}

fn lib() -> Option<&'static Lib> {
    static L: OnceLock<Option<Lib>> = OnceLock::new();
    L.get_or_init(load).as_ref()
}

#[inline]
pub fn enabled() -> bool {
    lib().is_some()
}

#[derive(Default)]
struct Group {
    bytes: Vec<u8>,
    off: Vec<u32>,
    meta: Vec<u64>,
    bkt: Vec<u32>,
    ks: Vec<u32>,
    n_occ: u64,
    members: Vec<usize>,
}

impl Group {
    fn marks(&self) -> (usize, usize, u64) {
        (self.bytes.len(), self.off.len(), self.n_occ)
    }
    fn rewind(&mut self, m: (usize, usize, u64)) {
        self.bytes.truncate(m.0);
        self.off.truncate(m.1);
        self.meta.truncate(m.1);
        self.bkt.truncate(m.1);
        self.ks.truncate(m.1);
        self.n_occ = m.2;
    }
    fn clear(&mut self) {
        self.rewind((0, 0, 0));
        self.members.clear();
    }
    /// Appends one chunk's records under group-local bucket index `gi`. False on a malformed frame.
    fn walk(&mut self, ch: &[u8], k: usize, gi: u32) -> bool {
        let mut off = 0usize;
        while off < ch.len() {
            if off + 3 > ch.len() {
                return false;
            }
            let slen = (ch[off] as usize) | ((ch[off + 1] as usize) << 8);
            let hdr = ch[off + 2];
            off += 3;
            let mut w = 0u64;
            if hdr & 3 == 3 {
                if off + 2 > ch.len() {
                    return false;
                }
                w = (ch[off] as u64) | ((ch[off + 1] as u64) << 8);
                off += 2;
            }
            let nbytes = (slen + 3) >> 2;
            if slen < k || off + nbytes > ch.len() || self.bytes.len() + nbytes > u32::MAX as usize {
                return false;
            }
            self.off.push(self.bytes.len() as u32);
            self.meta.push(slen as u64 | ((hdr as u64) << 16) | (w << 24));
            self.bkt.push(gi);
            self.ks.push(self.n_occ as u32);
            self.bytes.extend_from_slice(&ch[off..off + nbytes]);
            self.n_occ += (slen - k + 1) as u64;
            off += nbytes;
        }
        true
    }
}

fn flush<const N: usize>(l: &Lib, g: &mut Group, k: usize, min_c: u16, has_junc: bool, out: &[Mutex<Option<Vec<(Km<N>, u16, u8)>>>]) {
    if g.members.is_empty() {
        return;
    }
    let gno = GROUPS.fetch_add(1, Relaxed);
    let t0 = std::time::Instant::now();
    let mut per: Vec<Vec<(Km<N>, u16, u8)>> = (0..g.members.len()).map(|_| Vec::new()).collect();
    let mut ok = g.n_occ > 0;
    // Test hook: BM_CUDA_FAIL_EVERY=n treats every n-th group as a failed device call.
    static FAIL_EVERY: OnceLock<u64> = OnceLock::new();
    let fe = *FAIL_EVERY.get_or_init(|| std::env::var("BM_CUDA_FAIL_EVERY").ok().and_then(|v| v.parse().ok()).unwrap_or(0));
    if fe > 0 && gno % fe == 0 {
        ok = false;
    }
    if ok {
        let _one = CALL.lock().unwrap();
        let mut n: u64 = 0;
        let mut keys: [*const u64; 4] = [std::ptr::null(); 4];
        let mut fin: *const u32 = std::ptr::null();
        let mut bkt: *const u32 = std::ptr::null();
        let rc = unsafe {
            (l.count)(
                g.bytes.as_ptr(), g.bytes.len() as u64, g.off.as_ptr(), g.meta.as_ptr(), g.bkt.as_ptr(), g.ks.as_ptr(),
                g.off.len() as u32, g.n_occ, k as u32, N as u32, min_c as u32, has_junc as u32,
                &mut n, keys.as_mut_ptr(), &mut fin, &mut bkt,
            )
        };
        if rc == 0 {
            // The arrays belong to the library until its next call, which the lock above holds off.
            for i in 0..n as usize {
                let (f, b) = unsafe { (*fin.add(i), *bkt.add(i) as usize) };
                if b >= per.len() {
                    ok = false;
                    break;
                }
                let mut key = [0u64; N];
                for (w, kw) in key.iter_mut().enumerate() {
                    *kw = unsafe { *keys[w].add(i) };
                }
                per[b].push((Km::<N>(key), (f & 0xFFFF) as u16, ((f >> 16) & 0xFF) as u8));
            }
            if ok {
                TUPLES.fetch_add(n, Relaxed);
                static CORRUPT: OnceLock<bool> = OnceLock::new();
                if *CORRUPT.get_or_init(|| std::env::var("BM_CUDA_CORRUPT").map(|v| v == "1").unwrap_or(false)) {
                    for v in per.iter_mut() {
                        if let Some(t) = v.first_mut() {
                            t.1 ^= 1;
                        }
                    }
                }
            }
        } else {
            ok = false;
        }
    }
    CALL_NS.fetch_add(t0.elapsed().as_nanos() as u64, Relaxed);
    if ok {
        DEV_BUCKETS.fetch_add(g.members.len() as u64, Relaxed);
        for (gi, v) in per.into_iter().enumerate() {
            *out[g.members[gi]].lock().unwrap() = Some(v);
        }
    } else {
        FAILED_GROUPS.fetch_add(1, Relaxed);
        CPU_BUCKETS.fetch_add(g.members.len() as u64, Relaxed);
    }
    g.clear();
}

/// Counts every bucket of one bucket batch on the device. Entry `bi` is the bucket's tuples in key order, or `None`
/// when the production counter must do that bucket.
pub fn count_stage<const N: usize>(by_buck: &[Mutex<Vec<Vec<u8>>>], k: usize, min_c: u16, has_junc: bool) -> Vec<Mutex<Option<Vec<(Km<N>, u16, u8)>>>> {
    let out: Vec<Mutex<Option<Vec<(Km<N>, u16, u8)>>>> = (0..by_buck.len()).map(|_| Mutex::new(None)).collect();
    let Some(l) = lib() else { return out };
    let mut g = Group::default();
    let mut t_host = std::time::Instant::now();
    for (bi, m) in by_buck.iter().enumerate() {
        let chunks = m.lock().unwrap();
        if chunks.is_empty() {
            continue;
        }
        let mark = g.marks();
        let gi = g.members.len() as u32;
        let mut ok = chunks.iter().all(|ch| g.walk(ch, k, gi));
        let added = g.n_occ - mark.2;
        if ok && added > l.max_occ {
            ok = false; // an oversized bucket is the CPU's
        }
        if !ok {
            g.rewind(mark);
            CPU_BUCKETS.fetch_add(1, Relaxed);
            continue;
        }
        if g.n_occ > l.max_occ && !g.members.is_empty() {
            // This bucket does not fit with the ones already gathered: send those, then start a group with it.
            g.rewind(mark);
            HOST_NS.fetch_add(t_host.elapsed().as_nanos() as u64, Relaxed);
            flush::<N>(l, &mut g, k, min_c, has_junc, &out);
            t_host = std::time::Instant::now();
            let again = chunks.iter().all(|ch| g.walk(ch, k, 0));
            debug_assert!(again);
        }
        g.members.push(bi);
    }
    HOST_NS.fetch_add(t_host.elapsed().as_nanos() as u64, Relaxed);
    flush::<N>(l, &mut g, k, min_c, has_junc, &out);
    out
}

/// True when this bucket's device tuples must be recounted on the CPU.
pub fn audit(bucket: usize) -> bool {
    static EVERY: OnceLock<usize> = OnceLock::new();
    let e = *EVERY.get_or_init(|| std::env::var("BM_CUDA_AUDIT").ok().and_then(|v| v.parse().ok()).unwrap_or(64));
    e > 0 && bucket % e == 0
}

/// Compares a bucket's device tuples (key order) with the reference counter's. A device that returns wrong counts
/// must not shape an assembly, so a difference ends the run.
pub fn audit_bucket<const N: usize>(k: usize, bucket: usize, got: &[(Km<N>, u16, u8)], want: &[(Km<N>, u16, u8)]) {
    AUDITED.fetch_add(1, Relaxed);
    if got != want {
        let at = got.iter().zip(want.iter()).position(|(a, b)| a != b).unwrap_or(got.len().min(want.len()));
        eprintln!(
            "[cuda] AUDIT FAILED k={} bucket={}: device returned {} tuples, reference {}; first difference at tuple {}. Stopping: rerun without BM_CUDA_LIB.",
            k, bucket, got.len(), want.len(), at
        );
        std::process::abort();
    }
}

pub fn report() {
    let Some(l) = lib() else { return };
    eprintln!(
        "[cuda] device counted {} buckets ({} tuples) in {} groups; {} buckets went to the CPU counter ({} failed groups); {} device buckets recounted on the CPU, all equal",
        DEV_BUCKETS.load(Relaxed), TUPLES.load(Relaxed), GROUPS.load(Relaxed), CPU_BUCKETS.load(Relaxed), FAILED_GROUPS.load(Relaxed), AUDITED.load(Relaxed)
    );
    let mut t = [0f64; 5];
    if let Some(f) = l.times {
        unsafe { f(t.as_mut_ptr()) };
    }
    eprintln!(
        "[cuda] host frame walk {:.1}s, device calls {:.1}s (upload {:.1}s decode {:.1}s sort {:.1}s reduce {:.1}s download {:.1}s)",
        HOST_NS.load(Relaxed) as f64 / 1e9, CALL_NS.load(Relaxed) as f64 / 1e9, t[0], t[1], t[2], t[3], t[4]
    );
}
