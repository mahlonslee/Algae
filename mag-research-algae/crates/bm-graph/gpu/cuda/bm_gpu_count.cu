// bm_gpu_count: standalone conformance and timing harness for the bm-graph counter seam.
//
// Reads a fixture file written by `BM_SEAM_DUMP=<file> BM_SEAM_DUMP_REF=1 bm-graph ...` (see src/seam.rs), counts
// every bucket with an exact sort-and-reduce counter, and compares each bucket with the reference answer stored
// next to it. Two counters share the decode step:
//   --mode cpu   std::sort + linear reduce (also the only mode when built with -DNO_CUDA)
//   --mode gpu   Thrust radix sort + reduce_by_key on the CUDA device
//   --mode both  runs both on every batch and also requires their tuples to be identical; use it for fixtures
//                dumped without stored answers
//
// Build (GPU):  nvcc -O2 -std=c++17 -o bm_gpu_count bm_gpu_count.cu
// Build (CPU):  g++ -O2 -std=c++17 -DNO_CUDA -x c++ -o bm_gpu_count_cpu bm_gpu_count.cu
// Build (device path on the CPU, needs the Thrust headers from NVIDIA/cccl):
//   g++ -O2 -std=c++17 -DBM_THRUST_CPP -DTHRUST_DEVICE_SYSTEM=THRUST_DEVICE_SYSTEM_CPP -DCCCL_DISABLE_CTK_COMPATIBILITY_CHECK
//       -I<cccl>/thrust -I<cccl>/libcudacxx/include -I<cccl>/cub -x c++ -o bm_gpu_count_tcpp bm_gpu_count.cu
//
// This is a test program, not the production backend: it links Thrust, while the planned backend loads the CUDA
// driver API at run time and carries no build-time dependency. Its job is to prove the counting rules on a real
// device and to measure sort-and-reduce throughput per k width before that backend is written.
//
// Counting rules (must match seam::occurrences and seam::reduce):
//   record  = u16 slen | u8 hdr (tag bits 0-1, left flank bits 2-4, right flank bits 5-7; flank >= 4 means none)
//             | u16 weight if tag == 3 | ceil(slen/4) bytes of 2-bit bases, low bits first
//   tag 0 adds 1 to the count, tag 3 adds the weight, tag 1 sets FORCED, tag 2 sets JUNC
//   count   = min(COUNT_SAT, sum); edge bits are OR-ed
//   keep    = count >= min_c || FORCED || (has_junc && JUNC)
//   value   = has_junc ? flags | count : max(count, 1)
//   keys compare word 0 first (word 0 holds the last 32 bases of the forward k-mer)

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <string>
#include <vector>

#ifndef NO_CUDA
#ifdef BM_THRUST_CPP
// Thrust's CPU device backend: runs the device code path on the host, to test its logic without a GPU.
static inline void cudaDeviceSynchronize() {}
#else
#include <cuda_runtime.h>
#endif
#include <thrust/copy.h>
#include <thrust/count.h>
#include <thrust/device_vector.h>
#include <thrust/gather.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/iterator/discard_iterator.h>
#include <thrust/reduce.h>
#include <thrust/scan.h>
#include <thrust/sequence.h>
#include <thrust/sort.h>
#include <thrust/transform.h>
#endif
#ifdef __CUDACC__
#define BM_HD __host__ __device__
#else
#define BM_HD
#endif

static const uint16_t FORCED = 1u << 15;
static const uint16_t JUNC = 1u << 14;
static const uint16_t COUNT_MASK = 0x3FFF;
static const uint64_t COUNT_SAT = 0x3F00;

// Packed per-occurrence value: bits 0-31 count contribution, bit 32 FORCED, bit 33 JUNC, bits 40-47 edge bits.
static const uint64_t V_CNT = 0xFFFFFFFFull;
static const uint64_t V_FORCED = 1ull << 32;
static const uint64_t V_JUNC = 1ull << 33;

struct Combine {
    BM_HD uint64_t operator()(uint64_t a, uint64_t b) const {
        uint64_t c = (a & V_CNT) + (b & V_CNT);
        if (c > V_CNT) c = V_CNT;
        return ((a | b) & ~V_CNT) | c;
    }
};

// Final tuple from a reduced value: bits 0-15 value, bits 16-23 edge bits, bit 31 keep.
struct Finalize {
    uint32_t min_c;
    uint32_t has_junc;
    BM_HD uint32_t operator()(uint64_t r) const {
        uint64_t c = r & V_CNT;
        if (c > COUNT_SAT) c = COUNT_SAT;
        uint32_t fl = ((r & V_FORCED) ? FORCED : 0) | ((r & V_JUNC) ? JUNC : 0);
        bool keep = c >= min_c || (fl & FORCED) || (has_junc && (fl & JUNC));
        uint32_t v = has_junc ? (fl | (uint32_t)c) : (uint32_t)(c > 1 ? c : 1);
        uint32_t obs = (uint32_t)((r >> 40) & 0xFF);
        return v | (obs << 16) | (keep ? 0x80000000u : 0);
    }
};

struct Bucket {
    uint32_t k = 0, words = 0, min_c = 0, has_junc = 0, id = 0;
    std::vector<uint8_t> rec;
    bool has_ref = false;
    uint64_t ref_n = 0;
    std::vector<uint8_t> ref; // ref_n * (8 * words + 3) bytes
};

// Struct-of-arrays occurrence list for one batch.
struct Occ {
    int W = 0;
    std::vector<uint64_t> key[4];
    std::vector<uint64_t> val;
    std::vector<uint32_t> bkt;
    size_t size() const { return val.size(); }
    void clear() {
        for (auto& v : key) v.clear();
        val.clear();
        bkt.clear();
    }
};

// Reduced, filtered tuples of one batch, in (bucket, key) order.
struct Tuples {
    std::vector<uint64_t> key[4];
    std::vector<uint32_t> fin; // Finalize output with the keep bit cleared
    std::vector<uint32_t> bkt;
};

static double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

// Returns false on a malformed frame. Mirrors seam::check_frames + seam::occurrences.
static bool expand(const Bucket& b, uint32_t batch_idx, Occ& o) {
    const int W = (int)b.words;
    const uint32_t k = b.k;
    uint64_t mask[4] = {0, 0, 0, 0};
    for (int j = 0; j < 4; j++) {
        uint32_t lo = 64 * j, bits = 2 * k;
        if (bits >= lo + 64) mask[j] = ~0ull;
        else if (bits > lo) mask[j] = (1ull << (bits - lo)) - 1;
    }
    const uint32_t p = 2 * (k - 1);
    const int top_word = p / 64;
    const uint32_t top_bit = p % 64;
    const std::vector<uint8_t>& ch = b.rec;
    size_t off = 0;
    std::vector<uint8_t> seq;
    while (off < ch.size()) {
        if (off + 3 > ch.size()) return false;
        uint32_t slen = ch[off] | (ch[off + 1] << 8);
        uint8_t hdr = ch[off + 2];
        uint8_t tag = hdr & 3, lb = (hdr >> 2) & 7, rb = (hdr >> 5) & 7;
        off += 3;
        uint32_t w = 0;
        if (tag == 3) {
            if (off + 2 > ch.size()) return false;
            w = ch[off] | (ch[off + 1] << 8);
            off += 2;
        }
        if (slen < k) return false;
        size_t nbytes = (slen + 3) >> 2;
        if (off + nbytes > ch.size()) return false;
        seq.resize(slen);
        for (uint32_t j = 0; j < slen; j++) seq[j] = (ch[off + (j >> 2)] >> (2 * (j & 3))) & 3;
        off += nbytes;
        uint64_t base_val = tag == 0 ? 1 : tag == 3 ? w : tag == 1 ? V_FORCED : V_JUNC;
        uint64_t f[4] = {0, 0, 0, 0}, r[4] = {0, 0, 0, 0};
        for (uint32_t idx = 0; idx < slen; idx++) {
            uint8_t bb = seq[idx];
            for (int j = W - 1; j > 0; j--) f[j] = (f[j] << 2) | (f[j - 1] >> 62);
            f[0] = (f[0] << 2) | bb;
            for (int j = 0; j < W; j++) f[j] &= mask[j];
            for (int j = 0; j < W - 1; j++) r[j] = (r[j] >> 2) | (r[j + 1] << 62);
            r[W - 1] >>= 2;
            r[top_word] |= (uint64_t)(3 - bb) << top_bit;
            if (idx + 1 < k) continue;
            uint32_t pos = idx + 1 - k;
            int o_rc = 0; // 0: forward is canonical (f <= r, word 0 first)
            for (int j = 0; j < W; j++) {
                if (f[j] != r[j]) {
                    o_rc = f[j] > r[j];
                    break;
                }
            }
            uint8_t next = idx + 1 < slen ? seq[idx + 1] : rb;
            uint8_t prev = pos > 0 ? seq[pos - 1] : lb;
            uint32_t ob = 0;
            if (next < 4) ob |= o_rc == 0 ? (1u << next) : (1u << (4 + (3 - next)));
            if (prev < 4) ob |= o_rc == 0 ? (1u << (4 + prev)) : (1u << (3 - prev));
            const uint64_t* key = o_rc ? r : f;
            for (int j = 0; j < W; j++) o.key[j].push_back(key[j]);
            o.val.push_back(base_val | ((uint64_t)ob << 40));
            o.bkt.push_back(batch_idx);
        }
    }
    return true;
}

static void count_cpu(const Occ& o, uint32_t min_c, uint32_t has_junc, Tuples& t) {
    const size_t n = o.size();
    const int W = o.W;
    std::vector<uint32_t> perm(n);
    std::iota(perm.begin(), perm.end(), 0u);
    auto less = [&](uint32_t a, uint32_t b) {
        if (o.bkt[a] != o.bkt[b]) return o.bkt[a] < o.bkt[b];
        for (int j = 0; j < W; j++)
            if (o.key[j][a] != o.key[j][b]) return o.key[j][a] < o.key[j][b];
        return false;
    };
    std::sort(perm.begin(), perm.end(), less);
    Combine comb;
    Finalize fin{min_c, has_junc};
    size_t i = 0;
    while (i < n) {
        uint32_t a = perm[i];
        uint64_t acc = o.val[a];
        size_t j = i + 1;
        while (j < n && !less(a, perm[j])) {
            acc = comb(acc, o.val[perm[j]]);
            j++;
        }
        uint32_t f = fin(acc);
        if (f & 0x80000000u) {
            for (int w = 0; w < W; w++) t.key[w].push_back(o.key[w][a]);
            t.fin.push_back(f & 0x7FFFFFFFu);
            t.bkt.push_back(o.bkt[a]);
        }
        i = j;
    }
}

#ifndef NO_CUDA
struct HeadFlag {
    const uint64_t* k[4];
    const uint32_t* b;
    int W;
    BM_HD uint32_t operator()(uint32_t i) const {
        if (i == 0) return 1;
        if (b[i] != b[i - 1]) return 1;
        for (int j = 0; j < W; j++)
            if (k[j][i] != k[j][i - 1]) return 1;
        return 0;
    }
};
struct IsSet {
    BM_HD bool operator()(uint32_t x) const { return x != 0; }
};
struct KeepBit {
    BM_HD bool operator()(uint32_t x) const { return (x & 0x80000000u) != 0; }
};
struct ClearKeep {
    BM_HD uint32_t operator()(uint32_t x) const { return x & 0x7FFFFFFFu; }
};

struct GpuTimes {
    double upload = 0, sort = 0, reduce = 0, download = 0;
};

static void count_gpu(const Occ& o, uint32_t min_c, uint32_t has_junc, Tuples& t, GpuTimes& tm) {
    const size_t n = o.size();
    const int W = o.W;
    double t0 = now();
    thrust::device_vector<uint64_t> dk[4];
    for (int w = 0; w < W; w++) dk[w] = thrust::device_vector<uint64_t>(o.key[w].begin(), o.key[w].end());
    thrust::device_vector<uint64_t> dval(o.val.begin(), o.val.end());
    thrust::device_vector<uint32_t> dbkt(o.bkt.begin(), o.bkt.end());
    cudaDeviceSynchronize();
    double t1 = now();
    tm.upload += t1 - t0;

    // Least-significant-first stable passes: last key word first, word 0 next to last, bucket last.
    thrust::device_vector<uint32_t> perm(n);
    thrust::sequence(perm.begin(), perm.end());
    {
        thrust::device_vector<uint64_t> tmp(n);
        for (int w = W - 1; w >= 0; w--) {
            thrust::gather(perm.begin(), perm.end(), dk[w].begin(), tmp.begin());
            thrust::stable_sort_by_key(tmp.begin(), tmp.end(), perm.begin());
        }
        thrust::device_vector<uint32_t> tmp32(n);
        thrust::gather(perm.begin(), perm.end(), dbkt.begin(), tmp32.begin());
        thrust::stable_sort_by_key(tmp32.begin(), tmp32.end(), perm.begin());
        dbkt.swap(tmp32);
        for (int w = 0; w < W; w++) {
            thrust::gather(perm.begin(), perm.end(), dk[w].begin(), tmp.begin());
            dk[w].swap(tmp);
        }
        thrust::gather(perm.begin(), perm.end(), dval.begin(), tmp.begin());
        dval.swap(tmp);
    }
    cudaDeviceSynchronize();
    double t2 = now();
    tm.sort += t2 - t1;

    // Run heads, run ids, per-run reduction.
    HeadFlag hf;
    for (int w = 0; w < 4; w++) hf.k[w] = w < W ? thrust::raw_pointer_cast(dk[w].data()) : nullptr;
    hf.b = thrust::raw_pointer_cast(dbkt.data());
    hf.W = W;
    thrust::device_vector<uint32_t>& head = perm; // reuse
    thrust::transform(thrust::counting_iterator<uint32_t>(0), thrust::counting_iterator<uint32_t>((uint32_t)n), head.begin(), hf);
    thrust::device_vector<uint32_t> seg(n);
    thrust::inclusive_scan(head.begin(), head.end(), seg.begin());
    const size_t m = seg[n - 1];
    thrust::device_vector<uint64_t> rval(m);
    thrust::reduce_by_key(seg.begin(), seg.end(), dval.begin(), thrust::make_discard_iterator(), rval.begin(), thrust::equal_to<uint32_t>(), Combine());
    thrust::device_vector<uint32_t> fin(m);
    thrust::transform(rval.begin(), rval.end(), fin.begin(), Finalize{min_c, has_junc});
    const size_t kept = thrust::count_if(fin.begin(), fin.end(), KeepBit());
    // Compact run heads, then kept runs.
    thrust::device_vector<uint64_t> hk(m), ok(kept);
    thrust::device_vector<uint32_t> hb(m), ob(kept), of(kept);
    std::vector<uint64_t> host_k[4];
    for (int w = 0; w < W; w++) {
        thrust::copy_if(dk[w].begin(), dk[w].end(), head.begin(), hk.begin(), IsSet());
        thrust::copy_if(hk.begin(), hk.end(), fin.begin(), ok.begin(), KeepBit());
        cudaDeviceSynchronize();
        double ta = now();
        host_k[w].resize(kept);
        thrust::copy(ok.begin(), ok.end(), host_k[w].begin());
        tm.download += now() - ta;
        tm.reduce -= now() - ta;
    }
    thrust::copy_if(dbkt.begin(), dbkt.end(), head.begin(), hb.begin(), IsSet());
    thrust::copy_if(hb.begin(), hb.end(), fin.begin(), ob.begin(), KeepBit());
    thrust::copy_if(fin.begin(), fin.end(), of.begin(), KeepBit());
    thrust::transform(of.begin(), of.end(), of.begin(), ClearKeep());
    cudaDeviceSynchronize();
    double t3 = now();
    tm.reduce += t3 - t2;
    std::vector<uint32_t> host_b(kept), host_f(kept);
    thrust::copy(ob.begin(), ob.end(), host_b.begin());
    thrust::copy(of.begin(), of.end(), host_f.begin());
    tm.download += now() - t3;
    for (int w = 0; w < W; w++) t.key[w].insert(t.key[w].end(), host_k[w].begin(), host_k[w].end());
    t.bkt.insert(t.bkt.end(), host_b.begin(), host_b.end());
    t.fin.insert(t.fin.end(), host_f.begin(), host_f.end());
}
#endif

// Compares one batch's tuples with the stored reference answers. Returns the number of buckets that differ.
static size_t compare(const std::vector<Bucket>& batch, const Tuples& t, int W, uint64_t& n_checked, uint64_t& n_noref) {
    size_t bad = 0, pos = 0;
    const size_t total = t.fin.size();
    for (uint32_t bi = 0; bi < batch.size(); bi++) {
        const Bucket& b = batch[bi];
        size_t start = pos;
        while (pos < total && t.bkt[pos] == bi) pos++;
        if (!b.has_ref) {
            n_noref++;
            continue;
        }
        n_checked++;
        const size_t stride = 8 * (size_t)W + 3;
        bool ok = (pos - start) == b.ref_n;
        for (size_t i = 0; ok && i < b.ref_n; i++) {
            const uint8_t* p = b.ref.data() + i * stride;
            for (int w = 0; w < W; w++) {
                uint64_t kw;
                memcpy(&kw, p + 8 * w, 8);
                if (kw != t.key[w][start + i]) ok = false;
            }
            uint16_t v;
            memcpy(&v, p + 8 * W, 2);
            uint8_t obs = p[8 * W + 2];
            uint32_t f = t.fin[start + i];
            if ((f & 0xFFFF) != v || ((f >> 16) & 0xFF) != obs) ok = false;
        }
        if (!ok) {
            if (bad < 5) fprintf(stderr, "MISMATCH k=%u bucket=%u: got %zu tuples, want %llu\n", b.k, b.id, pos - start, (unsigned long long)b.ref_n);
            bad++;
        }
    }
    if (pos != total) {
        fprintf(stderr, "MISMATCH: %zu tuples carry a bucket index outside the batch\n", total - pos);
        bad++;
    }
    return bad;
}

struct KStat {
    uint64_t buckets = 0, bytes = 0, occ = 0, kept = 0;
    double expand = 0, count = 0;
#ifndef NO_CUDA
    GpuTimes g;
#endif
};

int main(int argc, char** argv) {
    std::string path, mode = "cpu";
    size_t max_occ = 8u << 20;
    long only_k = -1;
    for (int i = 1; i < argc; i++) {
        std::string a = argv[i];
        if (a == "--mode" && i + 1 < argc) mode = argv[++i];
        else if (a == "--max-occ" && i + 1 < argc) max_occ = strtoull(argv[++i], nullptr, 10);
        else if (a == "--k" && i + 1 < argc) only_k = strtol(argv[++i], nullptr, 10);
        else path = a;
    }
    if (path.empty() || (mode != "cpu" && mode != "gpu" && mode != "both")) {
        fprintf(stderr, "usage: bm_gpu_count [--mode cpu|gpu|both] [--max-occ N] [--k K] <dump file>\n");
        return 2;
    }
#ifdef NO_CUDA
    if (mode != "cpu") {
        fprintf(stderr, "built with NO_CUDA: only --mode cpu is available\n");
        return 2;
    }
#endif
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) {
        perror("open");
        return 2;
    }
    std::vector<KStat> stats(256);
    uint64_t n_checked = 0, n_noref = 0, n_bad = 0, n_malformed = 0, n_pairs = 0, n_pair_bad = 0;
    double cpu_count_s = 0;
    std::vector<Bucket> batch;
    Occ occ;
    auto flush = [&]() {
        if (batch.empty()) return;
        const Bucket& b0 = batch[0];
        KStat& st = stats[b0.k & 255];
        Tuples t;
        if (occ.size() > 0) {
            double t0 = now();
#ifndef NO_CUDA
            if (mode != "cpu") count_gpu(occ, b0.min_c, b0.has_junc, t, st.g);
            else
#endif
                count_cpu(occ, b0.min_c, b0.has_junc, t);
            st.count += now() - t0;
            if (mode == "both") {
                Tuples c;
                double t1 = now();
                count_cpu(occ, b0.min_c, b0.has_junc, c);
                cpu_count_s += now() - t1;
                bool same = c.fin == t.fin && c.bkt == t.bkt;
                for (int w = 0; w < occ.W; w++) same = same && c.key[w] == t.key[w];
                n_pairs++;
                if (!same) {
                    if (n_pair_bad < 5) fprintf(stderr, "MISMATCH cpu vs gpu in a k=%u batch: %zu vs %zu tuples\n", b0.k, c.fin.size(), t.fin.size());
                    n_pair_bad++;
                }
            }
        }
        st.kept += t.fin.size();
        n_bad += compare(batch, t, occ.W, n_checked, n_noref);
        batch.clear();
        occ.clear();
    };
    bool pending = false;
    Bucket nb;
#ifndef NO_CUDA
    try {
#endif
    for (;;) {
        char magic[4];
        if (!pending) {
            if (fread(magic, 1, 4, f) != 4) break;
            if (memcmp(magic, "BMSK", 4) != 0) {
                fprintf(stderr, "bad frame magic at offset %ld\n", ftell(f) - 4);
                return 3;
            }
            uint32_t h[5];
            uint64_t total;
            if (fread(h, 4, 5, f) != 5 || fread(&total, 8, 1, f) != 1) return 3;
            nb = Bucket();
            nb.k = h[0];
            nb.words = h[1];
            nb.min_c = h[2];
            nb.has_junc = h[3];
            nb.id = h[4];
            nb.rec.resize(total);
            if (total && fread(nb.rec.data(), 1, total, f) != total) return 3;
            long at = ftell(f);
            if (fread(magic, 1, 4, f) == 4 && memcmp(magic, "BMRF", 4) == 0) {
                if (fread(&nb.ref_n, 8, 1, f) != 1) return 3;
                nb.has_ref = true;
                nb.ref.resize(nb.ref_n * (8 * (size_t)nb.words + 3));
                if (!nb.ref.empty() && fread(nb.ref.data(), 1, nb.ref.size(), f) != nb.ref.size()) return 3;
            } else {
                fseek(f, at, SEEK_SET);
            }
        }
        pending = false;
        if (nb.words < 1 || nb.words > 4 || nb.k < 2 || nb.k > 32 * nb.words) {
            fprintf(stderr, "unsupported k=%u words=%u\n", nb.k, nb.words);
            return 3;
        }
        if (only_k >= 0 && (long)nb.k != only_k) continue;
        if (!batch.empty()) {
            const Bucket& b0 = batch[0];
            if (b0.k != nb.k || b0.words != nb.words || b0.min_c != nb.min_c || b0.has_junc != nb.has_junc || occ.size() >= max_occ) flush();
        }
        KStat& st = stats[nb.k & 255];
        occ.W = (int)nb.words;
        double t0 = now();
        size_t before = occ.size();
        if (!expand(nb, (uint32_t)batch.size(), occ)) {
            // A malformed bucket is the backend's cue to hand that bucket back to the CPU path: drop what it added.
            for (int w = 0; w < occ.W; w++) occ.key[w].resize(before);
            occ.val.resize(before);
            occ.bkt.resize(before);
            n_malformed++;
            continue;
        }
        st.expand += now() - t0;
        st.buckets++;
        st.bytes += nb.rec.size();
        st.occ += occ.size() - before;
        nb.rec.clear();
        nb.rec.shrink_to_fit();
        batch.push_back(std::move(nb));
    }
    flush();
#ifndef NO_CUDA
    } catch (const std::exception& e) {
        // Out of device memory or a lost device. The backend's rule is to hand the batch back to the CPU path;
        // this test program stops so the failure is visible.
        fprintf(stderr, "DEVICE ERROR: %s\n", e.what());
        printf("RESULT: DEVICE ERROR\n");
        return 4;
    }
#endif
    fclose(f);

    printf("mode %s, batch limit %zu occurrences\n", mode.c_str(), max_occ);
    printf("%4s %8s %10s %12s %12s %9s %9s", "k", "buckets", "MB", "occurrences", "kept", "expand_s", "count_s");
#ifndef NO_CUDA
    if (mode != "cpu") printf(" %9s %9s %9s %9s", "upload_s", "sort_s", "reduce_s", "down_s");
#endif
    printf(" %12s\n", "Mocc/s");
    KStat tot;
    for (int k = 0; k < 256; k++) {
        const KStat& s = stats[k];
        if (!s.buckets) continue;
        printf("%4d %8llu %10.1f %12llu %12llu %9.2f %9.2f", k, (unsigned long long)s.buckets, s.bytes / 1e6, (unsigned long long)s.occ, (unsigned long long)s.kept, s.expand, s.count);
#ifndef NO_CUDA
        if (mode != "cpu") printf(" %9.2f %9.2f %9.2f %9.2f", s.g.upload, s.g.sort, s.g.reduce, s.g.download);
#endif
        printf(" %12.1f\n", s.count > 0 ? s.occ / s.count / 1e6 : 0.0);
        tot.buckets += s.buckets;
        tot.occ += s.occ;
        tot.kept += s.kept;
        tot.expand += s.expand;
        tot.count += s.count;
    }
    printf("total: %llu buckets, %llu occurrences, %llu tuples kept, expand %.2f s, count %.2f s\n", (unsigned long long)tot.buckets, (unsigned long long)tot.occ, (unsigned long long)tot.kept, tot.expand, tot.count);
    printf("checked %llu buckets against stored answers, %llu without an answer, %llu malformed, %llu MISMATCHED\n", (unsigned long long)n_checked, (unsigned long long)n_noref, (unsigned long long)n_malformed, (unsigned long long)n_bad);
    if (mode == "both")
        printf("cpu vs gpu: %llu batches compared, %llu MISMATCHED; cpu sort-and-reduce on the same batches took %.2f s\n", (unsigned long long)n_pairs, (unsigned long long)n_pair_bad, cpu_count_s);
    const bool any = n_checked > 0 || n_pairs > 0;
    const bool pass = any && n_bad == 0 && n_pair_bad == 0;
    printf("RESULT: %s\n", pass ? "PASS" : any ? "FAIL" : "NOTHING CHECKED");
    return pass ? 0 : 1;
}
