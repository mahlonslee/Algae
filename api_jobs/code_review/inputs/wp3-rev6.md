# Change to review: Package 3 (Revision 6) of the solver changes, branch algae/wp3-merge: eukaryote marker penalty in the merge step

## Diff (part 1 of 3: wp3_rev6.part1-rust.diff)

```diff
Package 3 full diff, algae/wp3-merge vs windows-port (d56dd18), part 1 of 3: Rust and rust_bridge.py (Revision 6). Context trimmed by the PC; every changed line kept.

diff --git a/crates/bm-onephase/src/bucket.rs b/crates/bm-onephase/src/bucket.rs
@@ -9,4 +9,4 @@ use std::thread;
 use crate::solver::{
-    merge_depth_cost_one, np_arg_introselect_pub, np_dot_f32_rows, scg_pot, sgemm_nt_par,
-    smin2_np, vh, Rank1Scratch, SolverCtx,
+    merge_depth_cost_one, is_euk_class, np_arg_introselect_pub, np_dot_f32_rows, scg_pot, sgemm_nt_par,
+    smin2_np, vh, EukMatrix, Rank1Scratch, SolverCtx,
 };
@@ -775,2 +775,4 @@ fn bucket_pair_terms_par(
     let het_ref = &het_map;
+    let euk = EukMatrix::new(ctx);
+    let euk = euk.as_ref();
 
@@ -864,4 +866,4 @@ fn bucket_pair_terms_par(
                     }
-                    let is_euk_sparse = (comb_bp > 5.0e6 && nbac < 38 && nar < 15)
-                        || (comb_bp > 3.0e6 && nbac < 20 && nar < 11);
+                    let (pos, cs_euk) = euk.map_or((false, 0.0), |m| m.terms(a, b, nbac, nar, &ctx.p));
+                    let is_euk_sparse = is_euk_class(comb_bp, nbac, nar);
 
@@ -928,5 +930,5 @@ fn bucket_pair_terms_par(
                     .max(0.0);
-                    let cs = if is_euk_sparse { 0.0 } else { d_scg };
+                    let cs = (if is_euk_sparse { 0.0 } else { d_scg }) + cs_euk;
 
-                    let max_bp_pair = if is_euk_sparse { p.max_genome_bp_euk } else { p.max_genome_bp };
+                    let max_bp_pair = if is_euk_sparse || pos { p.max_genome_bp_euk } else { p.max_genome_bp };
                     let mut size = if comb_bp > max_bp_pair { 1e3 } else { 0.0 };
diff --git a/crates/bm-onephase/src/lib.rs b/crates/bm-onephase/src/lib.rs
@@ -24,3 +24,3 @@
-pub const ABI_VERSION: i32 = 7;
+pub const ABI_VERSION: i32 = 8;
@@ -450,2 +450,23 @@ pub unsafe extern "C" fn bm_solver_set_adj_final(
 
+/// Eukaryote markers, apart from the INLOOP marker matrix: CSR by unitig over `n_euk` columns.
+#[no_mangle]
+pub unsafe extern "C" fn bm_solver_set_euk_markers(
+    handle: *mut c_void,
+    n_euk: usize,
+    ptr: *const i64,
+    id: *const i64,
+    w: *const f64,
+    n_hits: usize,
+) -> i32 {
+    let res = catch_unwind(AssertUnwindSafe(|| {
+        let ctx = &mut *(handle as *mut SolverCtx);
+        ctx.n_euk = n_euk;
+        ctx.ek_ptr = slice::from_raw_parts(ptr, ctx.n + 1).to_vec();
+        ctx.ek_id = if n_hits > 0 { slice::from_raw_parts(id, n_hits).to_vec() } else { Vec::new() };
+        ctx.ek_w = if n_hits > 0 { slice::from_raw_parts(w, n_hits).to_vec() } else { Vec::new() };
+        0
+    }));
+    res.unwrap_or(-1)
+}
+
 #[no_mangle]
diff --git a/crates/bm-onephase/src/solver.rs b/crates/bm-onephase/src/solver.rs
@@ -89,2 +89,7 @@ pub struct SolverParams {
     pub s1_knn_seq_guard: i32,
+    // eukaryote markers (ABI v8)
+    pub euk_gamma: f64,
+    pub euk_free_frac: f64,
+    pub euk_markers: i32,
+    pub euk_min_present: i32,
 }
@@ -143,2 +148,74 @@ pub fn smin2_np(a: f64, b: f64) -> f64 {
 
+/// `engine.euk_ploidy` of one row of eukaryote marker copies.
+fn euk_ploidy(x: &[f64]) -> f64 {
+    let n = x.iter().filter(|&&v| v > 0.3).count();
+    let two = x.iter().filter(|&&v| v >= 1.6).count();
+    if n >= 10 && two as f64 >= 0.6 * n as f64 { 2.0 } else { 1.0 }
+}
+
+/// `engine.euk_merge_terms` of one pair: (union is eukaryote-positive, nats against the merge).
+pub fn euk_merge_terms(a: &[f64], b: &[f64], nbac: i32, nar: i32, p: &SolverParams) -> (bool, f64) {
+    let both = a.iter().zip(b).filter(|(x, y)| *x + *y > 0.3).count();
+    if (both as i32) < p.euk_min_present || nbac >= 38 || nar >= 15 {
+        return (false, 0.0);
+    }
+    let allow = euk_ploidy(a).max(euk_ploidy(b)) + p.scg_slack;
+    let dup = np_sum_f64(0, a.len(), &|k| ((a[k] + b[k]) - allow).max(0.0)) - np_dup_sum(a, allow) - np_dup_sum(b, allow);
+    let pres = |x: &[f64]| x.iter().filter(|&&v| v > 0.3).count() as f64;
+    let free = (p.euk_free_frac * pres(a).min(pres(b))).max(1.0);
+    (true, p.euk_gamma * (dup - free).max(0.0))
+}
+
+/// Eukaryote marker copies of every polymer that carries any (`engine.euk_matrix`); row 0 is the empty row.
+pub struct EukMatrix {
+    n_euk: usize,
+    row: Vec<u32>,
+    ek: Vec<f64>,
+}
+
+impl EukMatrix {
+    /// None when the markers are off or absent.
+    pub fn new(ctx: &SolverCtx) -> Option<EukMatrix> {
+        if ctx.p.euk_markers == 0 || ctx.n_euk == 0 {
+            return None;
+        }
+        let ne = ctx.n_euk;
+        let mut m = EukMatrix { n_euk: ne, row: vec![0; ctx.n + 1024], ek: vec![0.0; ne] };
+        for second in [false, true] {
+            for u in 0..ctx.n {
+                let (h0, h1) = (ctx.ek_ptr[u] as usize, ctx.ek_ptr[u + 1] as usize);
+                let (z1, z2) = (ctx.z1[u], ctx.z2[u]);
+                if h0 == h1 || (second && (z2 < 0 || z2 == z1)) {
+                    continue;
+                }
+                let g = (if second { z2 } else { z1 }) as usize;
+                if m.row[g] == 0 {
+                    m.row[g] = (m.ek.len() / ne) as u32;
+                    m.ek.resize(m.ek.len() + ne, 0.0);
+                }
+                let r = m.row[g] as usize * ne;
+                let mult = if !second && z2 == z1 { 2.0 } else { 1.0 };
+                for h in h0..h1 {
+                    m.ek[r + ctx.ek_id[h] as usize] += ctx.ek_w[h] * mult;
+                }
+            }
+        }
+        Some(m)
+    }
+
+    pub fn terms(&self, a: usize, b: usize, nbac: i32, nar: i32, p: &SolverParams) -> (bool, f64) {
+        let (ra, rb) = (self.row[a] as usize * self.n_euk, self.row[b] as usize * self.n_euk);
+        if ra == 0 && rb == 0 {
+            return (false, 0.0);
+        }
+        euk_merge_terms(&self.ek[ra..ra + self.n_euk], &self.ek[rb..rb + self.n_euk], nbac, nar, p)
+    }
+}
+
+/// Sparse-SCG eukaryote class (`engine.is_euk_class`): too few bacterial and archaeal INLOOP markers for the size.
+#[inline(always)]
+pub fn is_euk_class(bp: f64, nbac: i32, nar: i32) -> bool {
+    (bp > 5.0e6 && nbac < 38 && nar < 15) || (bp > 3.0e6 && nbac < 20 && nar < 11)
+}
+
 #[inline(always)]
@@ -1128,2 +1205,7 @@ pub struct SolverCtx {
     pub mk_is_ar: Vec<u8>,
+    // eukaryote markers, kept apart so that no reader of `mk` can see them (empty: none)
+    pub n_euk: usize,
+    pub ek_ptr: Vec<i64>,
+    pub ek_id: Vec<i64>,
+    pub ek_w: Vec<f64>,
     pub has_any_bac: bool,
@@ -1267,2 +1349,6 @@ impl SolverCtx {
             mk_is_ar: mk_is_ar.to_vec(),
+            n_euk: 0,
+            ek_ptr: Vec::new(),
+            ek_id: Vec::new(),
+            ek_w: Vec::new(),
             has_any_bac,
@@ -2536,5 +2622,3 @@ impl SolverCtx {   (scg_cost_fast_sub)
         }
-        if ((comb_bp > 5.0e6) && (nbac < 38) && (nar < 15))
-            || ((comb_bp > 3.0e6) && (nbac < 20) && (nar < 11))
-        {
+        if is_euk_class(comb_bp, nbac, nar) {
             return 0.0;
@@ -4688,2 +4772,4 @@ impl SolverCtx {   (pair_terms_par)
         let ctx = self;
+        let euk = EukMatrix::new(ctx);
+        let euk = euk.as_ref();
 
@@ -4822,5 +4908,5 @@ impl SolverCtx {
                         };
-                        let is_euk = ((comb_bp > 5.0e6) && (nbac < 38) && (nar < 15))
-                            || ((comb_bp > 3.0e6) && (nbac < 20) && (nar < 11));
-                        let cs_v = if is_euk { 0.0 } else { d_scg };
+                        let (pos, cs_euk) = euk.map_or((false, 0.0), |m| m.terms(a, b, nbac, nar, &ctx.p));
+                        let is_euk = is_euk_class(comb_bp, nbac, nar);
+                        let cs_v = (if is_euk { 0.0 } else { d_scg }) + cs_euk;
                         cs_c[loc] = cs_v;
@@ -4829,3 +4915,3 @@ impl SolverCtx {
                         // 4. Size ceiling
-                        let max_bp = if is_euk { p.max_genome_bp_euk } else { p.max_genome_bp };
+                        let max_bp = if is_euk || pos { p.max_genome_bp_euk } else { p.max_genome_bp };
                         mbp_c[loc] = max_bp;
diff --git a/python/opus_onephase/rust_bridge.py b/python/opus_onephase/rust_bridge.py
-EXPECTED_ABI_VERSION = 7
+EXPECTED_ABI_VERSION = 8
@@ -96,2 +96,6 @@ class SolverParamsC(C.Structure):
         ("s1_knn_seq_guard", C.c_int32),
+        ("euk_gamma", C.c_double),          # eukaryote markers (ABI v8)
+        ("euk_free_frac", C.c_double),
+        ("euk_markers", C.c_int32),
+        ("euk_min_present", C.c_int32),
     ]
@@ -296,2 +300,5 @@ def _bind_signatures(lib: C.CDLL) -> None:
+    lib.bm_solver_set_euk_markers.argtypes = [C.c_void_p, C.c_size_t, _PTR_I64, _PTR_I64, _PTR_F64, C.c_size_t]
+    lib.bm_solver_set_euk_markers.restype = C.c_int32
+
@@ -854,2 +861,6 @@ def _make_solver_params(nd, P, threads: int = 0) -> SolverParamsC:
         s1_knn_seq_guard=int(bool(P.s1_knn_seq_guard)),
+        euk_gamma=float(P.euk_gamma),
+        euk_free_frac=float(P.euk_free_frac),
+        euk_markers=int(bool(P.euk_markers)),
+        euk_min_present=int(P.euk_min_present),
     )
@@ -941,2 +952,8 @@ class RustSolver:
             self.set_adj_final(fp, fe, fw)
+        if nd.n_euk:
+            ep = np.ascontiguousarray(nd.ek_ptr, dtype=np.int64)
+            ei = np.ascontiguousarray(nd.ek_id, dtype=np.int64)
+            ew = np.ascontiguousarray(nd.ek_w, dtype=np.float64)
+            _check_rc(lib.bm_solver_set_euk_markers(self._handle, int(nd.n_euk), _ptr(ep, C.c_int64), _ptr(ei, C.c_int64),
+                                                    _ptr(ew, C.c_double), int(ei.size)), "bm_solver_set_euk_markers")
```

## Diff (part 2 of 3: wp3_rev6.part2-python.diff)

```diff
Package 3 full diff, algae/wp3-merge vs windows-port (d56dd18), part 2 of 3: engine.py and bucket_solver.py (Revision 6). Context trimmed by the PC; every changed line kept.

diff --git a/python/opus_onephase/bucket_solver.py b/python/opus_onephase/bucket_solver.py
@@ -575,5 +575,5 @@ def _bucket_pair_terms(...)
     thr = 1.0 + P.scg_slack
-    dupA = np.maximum(MA - thr, 0.0).sum(1)
-    dupB = np.maximum(MB - thr, 0.0).sum(1)
-    dupAB = np.maximum(MAB - thr, 0.0).sum(1)
+    dupA = E.scg_dup_sum(MA, thr)
+    dupB = E.scg_dup_sum(MB, thr)
+    dupAB = E.scg_dup_sum(MAB, thr)
     comb_bp = st.BP[pa] + st.BP[pb]
@@ -581,3 +581,4 @@ def _bucket_pair_terms(...)
-    is_euk_sparse = ((comb_bp > 5.0e6) & (nbac < 38) & (nar < 15)) | ((comb_bp > 3.0e6) & (nbac < 20) & (nar < 11))
+    is_euk_sparse = E.is_euk_class(comb_bp, nbac, nar)
+    pos_e, cs_euk = E.euk_pair_terms(nd, st, P, pa, pb, nbac, nar) if E.euk_on(nd, P) else (False, 0.0)
@@ -623,5 +624,5 @@ def _bucket_pair_terms(...)
-    cs = np.where(is_euk_sparse, 0.0, d_scg)
+    cs = np.where(is_euk_sparse, 0.0, d_scg) + cs_euk
 
-    max_bp_pair = np.where(is_euk_sparse, P.max_genome_bp_euk, P.max_genome_bp)
+    max_bp_pair = np.where(is_euk_sparse | pos_e, P.max_genome_bp_euk, P.max_genome_bp)
     size = np.where(comb_bp > max_bp_pair, 1e3, 0.0)
@@ -985,5 +986,5 @@ def _eval_sets_merge_df(...)   and   @@ -1150,5 +1151,5 @@ def _eval_sets_merge_df_stats(...)   (same change in both)
-    dup1 = float(np.maximum(m1 - thr, 0.0).sum())
-    dup2 = float(np.maximum(m2 - thr, 0.0).sum())
-    dup12 = float(np.maximum(mab - thr, 0.0).sum())
+    dup1 = float(E.scg_dup_sum(m1, thr))
+    dup2 = float(E.scg_dup_sum(m2, thr))
+    dup12 = float(E.scg_dup_sum(mab, thr))
@@ -991,6 +992,6 @@   and   @@ -1156,6 +1157,6 @@   (same change in both)
-    is_euk = ((comb_bp > 5.0e6) & (nbac < 38) & (nar < 15)) or ((comb_bp > 3.0e6) & (nbac < 20) & (nar < 11))
+    is_euk = E.is_euk_class(comb_bp, nbac, nar)
     d_scg = max(E._scg_pot(dup12, P.gamma1, P.gamma) - E._scg_pot(dup1, P.gamma1, P.gamma)
                 - E._scg_pot(dup2, P.gamma1, P.gamma), 0.0)
-    cs = 0.0 if is_euk else d_scg
+    cs = (0.0 if is_euk else d_scg) + E.euk_set_cost(nd, P, u1, u2, nbac, nar)
diff --git a/python/opus_onephase/engine.py b/python/opus_onephase/engine.py
@@ -219,2 +219,7 @@ class Params:
     euk_join_require_depth: bool = True  # route L also needs GC bias to explain the depth gap
+    # universal BUSCO markers as extra marker columns of the solver (needs euk_busco_dirs), and what they will do there
+    euk_markers: bool = False
+    euk_min_present: int = 10            # eukaryote markers present (> 0.3) that make a polymer eukaryote-positive
+    euk_gamma: float = 4.0               # nats per marker two eukaryotes both carry, beyond the free ones
+    euk_free_frac: float = 0.05          # free duplicates, as a share of the smaller side's markers (at least 1)
     euk_busco_dirs: str = ""             # comma-separated BUSCO folders: the universal set, then the algal lineages
@@ -355,2 +360,7 @@ class NodeData:
+    # eukaryote markers (Params.euk_markers), apart from MK: CSR by unitig (int64[n + 1], int64, float64) over n_euk columns
+    ek_ptr: Optional[np.ndarray] = None
+    ek_id: Optional[np.ndarray] = None
+    ek_w: Optional[np.ndarray] = None
+    n_euk: int = 0
@@ -703,4 +713,13 @@ def prepare(...)
     # INLOOP_BAC60 / INLOOP_AR26 markers CSR (domain-stratified cohort paralog filter; cap per-unitig at 1.0)
+    from .features import nonparalog_marker_mask, split_markers
+    f, f_euk = split_markers(f)          # every reader of MK sees bacterial / archaeal columns only
+    ek_ptr, ek_id, ek_w, n_euk = np.zeros(n + 1, np.int64), np.zeros(0, np.int64), np.zeros(0, np.float64), 0
+    if f_euk is not None and len(f_euk.scg_u):
+        n_euk = len(f_euk.scg_names)
+        keep = nonparalog_marker_mask(f_euk)[0][f_euk.scg_m]
+        o = np.lexsort((f_euk.scg_m[keep], f_euk.scg_u[keep]))
+        ek_id = f_euk.scg_m[keep][o].astype(np.int64)
+        ek_w = np.minimum(f_euk.scg_w[keep][o].astype(np.float64), 1.0)
+        ek_ptr = np.concatenate([[0], np.cumsum(np.bincount(f_euk.scg_u[keep], minlength=n))]).astype(np.int64)
     if len(f.scg_u):
-        from .features import nonparalog_marker_mask
         M = int(len(f.scg_names))
@@ -845,3 +864,4 @@ def prepare(...)
-                  bub_left=bl_, bub_right=br_)
+                  bub_left=bl_, bub_right=br_,
+                  ek_ptr=ek_ptr, ek_id=ek_id, ek_w=ek_w, n_euk=n_euk)
@@ -1335,2 +1355,15 @@ (before _scg_pot / _scg_cost)
+def is_euk_class(bp, nbac, nar):
+    """Sparse-SCG eukaryote class: too few bacterial and archaeal INLOOP markers for the size (scalars or arrays)."""
+    return ((bp > 5.0e6) & (nbac < 38) & (nar < 15)) | ((bp > 3.0e6) & (nbac < 20) & (nar < 11))
+
+
+_is_euk_class_nb = nb.njit(cache=True, inline="always")(is_euk_class)
+
+
+def scg_dup_sum(M, thr):
+    """Marker copies above thr, summed over the markers of one polymer (1-D) or of each row (2-D)."""
+    return np.maximum(M - thr, 0.0).sum(-1)
+
+
@@ -1371,3 +1404,3 @@ def _scg_cost(...)
-    if ((comb_bp > 5.0e6) and (nbac < 38) and (nar < 15)) or ((comb_bp > 3.0e6) and (nbac < 20) and (nar < 11)):
+    if _is_euk_class_nb(comb_bp, nbac, nar):
         return 0.0
@@ -2099,2 +2132,80 @@ (before _pair_terms)
+def euk_on(nd: NodeData, P: Params) -> bool:
+    return bool(P.euk_markers) and nd.n_euk > 0
+
+
+def euk_matrix(nd: NodeData, z1: np.ndarray, z2: np.ndarray, G: int) -> Tuple[np.ndarray, np.ndarray]:
+    """-> (copies of every eukaryote marker, one row per polymer that carries any; row of each polymer label).
+    Row 0 is the empty row.  Copy-2 unitigs count twice, as in MK."""
+    owner = np.repeat(np.arange(nd.n), np.diff(nd.ek_ptr))
+    copy2 = z2 == z1
+    o2 = ((z2 >= 0) & ~copy2)[owner]
+    labs = np.unique(np.concatenate([z1[owner], z2[owner][o2]]))
+    row = np.zeros(G, np.int64)
+    row[labs] = 1 + np.arange(len(labs))
+    EK = np.zeros((len(labs) + 1, nd.n_euk))
+    np.add.at(EK, (row[z1[owner]], nd.ek_id), nd.ek_w * np.where(copy2[owner], 2.0, 1.0))
+    np.add.at(EK, (row[z2[owner][o2]], nd.ek_id[o2]), nd.ek_w[o2])
+    return EK, row
+
+
+def euk_ploidy(X: np.ndarray) -> np.ndarray:
+    """Base copy number of each row: 2 when 10 or more markers are present and at least 60% of them read 1.6 or more
+    (a diploid stored at haplotype depth), else 1."""
+    n = (X > 0.3).sum(-1)
+    return np.where((n >= 10) & ((X >= 1.6).sum(-1) >= 0.6 * n), 2.0, 1.0)
+
+
+def euk_merge_terms(XA: np.ndarray, XB: np.ndarray, nbac: np.ndarray, nar: np.ndarray, P: Params):
+    """Eukaryote markers of both sides (rows) and the prokaryote markers present in the union
+    -> (union is eukaryote-positive, nats against the merge for markers both sides carry beyond ploidy)."""
+    XAB = XA + XB
+    pos = ((XAB > 0.3).sum(1) >= P.euk_min_present) & (nbac < 38) & (nar < 15)
+    allow = (np.maximum(euk_ploidy(XA), euk_ploidy(XB)) + P.scg_slack)[:, None]
+    dup = scg_dup_sum(XAB, allow) - scg_dup_sum(XA, allow) - scg_dup_sum(XB, allow)
+    free = np.maximum(1.0, P.euk_free_frac * np.minimum((XA > 0.3).sum(1), (XB > 0.3).sum(1)))
+    return pos, np.where(pos, P.euk_gamma * np.maximum(dup - free, 0.0), 0.0)
+
+
+def euk_pair_terms(nd: NodeData, st: State, P: Params, pa: np.ndarray, pb: np.ndarray, nbac: np.ndarray, nar: np.ndarray):
+    """euk_merge_terms of candidate merges; pairs too poor in markers to be eukaryote-positive are skipped."""
+    pos, cost = np.zeros(len(pa), bool), np.zeros(len(pa))
+    EK, row = euk_matrix(nd, st.z1, st.z2, st.G)
+    some = (EK > 0.0).sum(1)
+    i = np.flatnonzero(some[row[pa]] + some[row[pb]] >= P.euk_min_present)
+    for k in range(0, len(i), 20000):
+        j = i[k:k + 20000]
+        pos[j], cost[j] = euk_merge_terms(EK[row[pa[j]]], EK[row[pb[j]]], nbac[j], nar[j], P)
+    return pos, cost
+
+
+def euk_vec(nd: NodeData, nodes: np.ndarray) -> np.ndarray:
+    """Places of every eukaryote marker on a set of unitigs: the weights summed, each unitig once."""
+    v = np.zeros(nd.n_euk)
+    for u in nodes:
+        a, b = nd.ek_ptr[u], nd.ek_ptr[u + 1]
+        if b > a:
+            np.add.at(v, nd.ek_id[a:b], nd.ek_w[a:b])
+    return v
+
+
+def euk_set_cost(nd: NodeData, P: Params, u1: np.ndarray, u2: np.ndarray, nbac: int, nar: int) -> float:
+    """The cost of euk_merge_terms for two sets of unitigs."""
+    if not euk_on(nd, P):
+        return 0.0
+    return float(euk_merge_terms(euk_vec(nd, u1)[None], euk_vec(nd, u2)[None], np.array([nbac]), np.array([nar]), P)[1][0])
+
+
+def two_eukaryotes_flag(nd: NodeData, P: Params, unitigs: np.ndarray) -> Optional[dict]:
+    """{present, duplication} of a bin whose eukaryote markers sit at more places (the weights summed, each unitig once)
+    than one genome's would, else None.  A warning for the manifest: nothing in the solver acts on it."""
+    if not euk_on(nd, P):
+        return None
+    v = euk_vec(nd, np.unique(unitigs))
+    pres, dup = int((v > 0.3).sum()), float(scg_dup_sum(v, 1.0 + P.scg_slack))
+    if pres < P.euk_min_present or dup < max(6.0, 0.10 * pres):
+        return None
+    return {"present": pres, "duplication": round(dup, 2)}
+
+
@@ -2140,5 +2251,5 @@ def _pair_terms(...)
-    dupA = np.maximum(MA - thr, 0.0).sum(1)
-    dupB = np.maximum(MB - thr, 0.0).sum(1)
-    dupAB = np.maximum(MAB - thr, 0.0).sum(1)
+    dupA = scg_dup_sum(MA, thr)
+    dupB = scg_dup_sum(MB, thr)
+    dupAB = scg_dup_sum(MAB, thr)
@@ -2146,3 +2257,4 @@ def _pair_terms(...)
-    is_euk_sparse = ((comb_bp > 5.0e6) & (nbac < 38) & (nar < 15)) | ((comb_bp > 3.0e6) & (nbac < 20) & (nar < 11))
+    is_euk_sparse = is_euk_class(comb_bp, nbac, nar)
+    pos, cs_euk = euk_pair_terms(nd, st, P, pa, pb, nbac, nar) if euk_on(nd, P) else (False, 0.0)
@@ -2150,6 +2262,6 @@ def _pair_terms(...)
-    cs = np.where(is_euk_sparse, 0.0, d_scg)
+    cs = np.where(is_euk_sparse, 0.0, d_scg) + cs_euk
-    max_bp_pair = np.where(is_euk_sparse, P.max_genome_bp_euk, P.max_genome_bp)
+    max_bp_pair = np.where(is_euk_sparse | pos, P.max_genome_bp_euk, P.max_genome_bp)
@@ -2414,4 +2526,4 @@ def completion_round(...)
-    dup_h = np.maximum(st.MK[host] - (1.0 + P.scg_slack), 0.0).sum(1)
-    dup_g = np.maximum(st.MK[guest] - (1.0 + P.scg_slack), 0.0).sum(1)
+    dup_h = scg_dup_sum(st.MK[host], 1.0 + P.scg_slack)
+    dup_g = scg_dup_sum(st.MK[guest], 1.0 + P.scg_slack)
@@ -2689,5 +2801,5 @@ def collapsed_core_round(...)
-    dupA = np.maximum(MA - thr, 0.0).sum(1)
-    dupB = np.maximum(MB - thr, 0.0).sum(1)
-    dupAB = np.maximum(MA + MB - thr, 0.0).sum(1)
+    dupA = scg_dup_sum(MA, thr)
+    dupB = scg_dup_sum(MB, thr)
+    dupAB = scg_dup_sum(MA + MB, thr)
@@ -2935,3 +3047,3 @@ def copy_absorb_round(...)
-    dup_h = np.maximum(st.MK[host] - (1.0 + P.scg_slack), 0.0).sum(1)
+    dup_h = scg_dup_sum(st.MK[host], 1.0 + P.scg_slack)
@@ -3032,5 +3144,5 @@ def _eval_single_merge_df(...)
-    dup1 = float(np.maximum(m1 - thr, 0.0).sum())
-    dup2 = float(np.maximum(m2 - thr, 0.0).sum())
-    dup12 = float(np.maximum(mab - thr, 0.0).sum())
+    dup1 = float(scg_dup_sum(m1, thr))
+    dup2 = float(scg_dup_sum(m2, thr))
+    dup12 = float(scg_dup_sum(mab, thr))
@@ -3038,5 +3150,5 @@ def _eval_single_merge_df(...)
-    is_euk = ((comb_bp > 5.0e6) & (nbac < 38) & (nar < 15)) or ((comb_bp > 3.0e6) & (nbac < 20) & (nar < 11))
+    is_euk = is_euk_class(comb_bp, nbac, nar)
-    cs = 0.0 if is_euk else d_scg
+    cs = (0.0 if is_euk else d_scg) + euk_set_cost(nd, P, u1, u2, nbac, nar)
@@ -3099,6 +3211,6 @@ def split_soup_round(...)   (only the helpers; same behaviour)
-        dup = float(np.maximum(mk - thr, 0.0).sum())
+        dup = float(scg_dup_sum(mk, thr))
-        is_euk = ((st.BP[A] > 5.0e6) & (nbac < 38) & (nar < 15)) or ((st.BP[A] > 3.0e6) & (nbac < 20) & (nar < 11))
+        is_euk = is_euk_class(st.BP[A], nbac, nar)
```

## Diff (part 3 of 3: wp3_rev6.part3-markers-tests.diff)

```diff
Package 3 full diff, algae/wp3-merge vs windows-port (d56dd18), part 3 of 3: markers, features, output, tests (Revision 6). Context trimmed by the PC; besides the notes in brackets, only context lines, docstring and comment edits, and test-list entries are left out. tools/algae/bacteria_blind.py and the T7 entry in tiers.json are outside the solver files and not included.

diff --git a/python/opus_onephase/euk_markers.py b/python/opus_onephase/euk_markers.py
+BACTERIA_BLIND = "bacteria_blind.txt"        # kept list beside a set: no hit in bacteria, archaea, plastids, mitochondria
+
+
+def kept_markers(busco_dir: Path, min_cutoff: float = 0.0) -> List[str]:
+    """marker_ids without those that also fit prokaryote or organelle proteins (tools/algae/bacteria_blind.py); all of
+    them when the set has no kept list."""
+    ids, p = marker_ids(busco_dir, min_cutoff), Path(busco_dir) / BACTERIA_BLIND
+    if not p.is_file():
+        return ids
+    keep = set(p.read_text().split())
+    return [m for m in ids if m in keep]
+
+
 def rescore(...)
+    if not Path(aa_fasta).stat().st_size:
+        return []
-    files = {p.stem.split("at")[0]: p for p in (Path(busco_dir) / "hmms").glob("*.hmm")}
+    files = _profile_files(busco_dir)
@@ after rescore
+MIN_INLOOP_BITS = 20.0                       # the 5 universal markers under it match random sequence
+
+
+def inloop_markers(busco_dir: str) -> List[str]:
+    """Markers of the universal set the solver may use, sorted: cutoff >= MIN_INLOOP_BITS, in the kept list if there is one."""
+    if not (Path(busco_dir) / BACTERIA_BLIND).is_file():
+        print(f"[euk_markers] no {BACTERIA_BLIND} in {busco_dir}: some markers may also hit bacteria", flush=True)
+    return kept_markers(Path(busco_dir), MIN_INLOOP_BITS)
+
+
+def _profile_files(busco_dir: Path) -> Dict[str, Path]:
+    return {p.stem.split("at")[0]: p for p in sorted((Path(busco_dir) / "hmms").glob("*.hmm"))}
+
+
+def inloop_sha256(busco_dir: str) -> str:
+    """Hash of everything the in-loop eukaryote hits depend on: this file, marker names, cutoffs, profiles."""
+    cut, files = cutoffs(Path(busco_dir)), _profile_files(Path(busco_dir))
+    h = hashlib.sha256(Path(__file__).read_bytes())
+    for m in inloop_markers(busco_dir):
+        h.update(f"{m} {cut[m]}\n".encode() + files[m].read_bytes())
+    return h.hexdigest()
+
+
+def rescored_hits(hits_tsv: Path, aa_fasta: Path, busco_dir: Path) -> List[dict]:
+    """Eukaryote hits of a scan that real HMMER confirms -> [{contig, dna_start, dna_end, m, bitscore, cov}]; cov is the
+    protein's length over the profile's (the DNA span would count introns)."""
+    with open(hits_tsv, newline="") as fh:
+        rows = [{**r, "row": i} for i, r in enumerate(csv.DictReader(fh, delimiter="\t"))]
+    aa, name = Counter(), -1
+    with open(aa_fasta) as fh:
+        for ln in fh:
+            if ln[0] == ">":
+                name = int(ln[1:])
+            else:
+                aa[name] += len(ln.strip())
+    leng = {}
+    for m, p in _profile_files(busco_dir).items():
+        with open(p) as fh:
+            leng[m] = next(int(ln.split()[1]) for ln in fh if ln.startswith("LENG"))
+    return [{"contig": int(r["contig"]), "dna_start": int(r["dna_start"]), "dna_end": int(r["dna_end"]), "m": r["name"],
+             "bitscore": r["bitscore"], "cov": min(max(aa[r["row"]] / leng[r["name"]], 0.05), 1.0)}
+            for r in rescore(rows, aa_fasta, busco_dir)]
+
+
 def scan_bins(...)
-    """bin -> Counter(marker -> hits) at the official cutoffs; contigs: bin -> [(piece, circular, sequence)]."""
-    names = list(contigs)
+    """bin -> Counter(kept marker -> hits) at the official cutoffs; contigs: bin -> [(piece, circular, sequence)]."""
+    names, keep = list(contigs), set(kept_markers(busco_dir))
-                out[names[int(r["contig"].split(":")[0])]][r["name"]] += 1
+                if r["name"] in keep:
+                    out[names[int(r["contig"].split(":")[0])]][r["name"]] += 1
 def lineage_markers(...)
-    return pick, half, {d: sum(map(in_join_half, marker_ids(Path(d)))) for d in used}
+    return pick, half, {d: sum(map(in_join_half, kept_markers(Path(d)))) for d in used}
diff --git a/python/opus_onephase/features.py b/python/opus_onephase/features.py
+import copy
-FEATURES_VERSION = 3
+FEATURES_VERSION = 4
-def _run_bm_scg(records, threads: int = SCAN_THREADS, min_bits: float = SCG_MIN_BITS):
+def _run_bm_scg(records, threads: int = SCAN_THREADS, min_bits: float = SCG_MIN_BITS, euk_set: str = ""):
     (docstring: with euk_set, its in-loop eukaryote markers are appended to names, neither bacterial nor archaeal)
@@ after the four prokaryote --bank arguments
+        if euk_set:
+            from .euk_markers import inloop_markers, rescored_hits
+            euk = inloop_markers(euk_set)
+            (tdp / "euk.txt").write_text("\n".join(euk) + "\n")
+            cmd += ["--bank", f"euk:{Path(euk_set) / 'hmms'}:{tdp/'euk.txt'}", "--emit-aa", str(tdp / "euk.faa")]
@@ after h = pd.read_csv(hits, sep="\t")
+        he = pd.DataFrame(rescored_hits(hits, tdp / "euk.faa", Path(euk_set))) if euk_set else None
@@ before return h, names, is_bac, is_ar
+    if euk_set:
+        if len(he):
+            he["mi"] = he["m"].map({m: len(names) + i for i, m in enumerate(euk)}).astype(np.int32)
+            h = pd.concat([h, he], ignore_index=True) if len(h) else he
+        names, no = names + euk, np.zeros(len(euk), bool)
+        is_bac, is_ar = np.r_[is_bac, no], np.r_[is_ar, no]
-def scan_inloop_scg_paths(g: Graph, threads: int = SCAN_THREADS, backend: Optional[str] = None):
+def scan_inloop_scg_paths(g: Graph, threads: int = SCAN_THREADS, backend: Optional[str] = None, **euk):
     (docstring: popped alleles don't inherit eukaryote markers, or a diploid's two haplotypes would look like two genomes)
-    h, names, isb, isa = _run_bm_scg(_iter_walk_records(), threads)
+    h, names, isb, isa = _run_bm_scg(_iter_walk_records(), threads, **euk)
+    prok = np.asarray(isb, bool) | np.asarray(isa, bool)
-        if y is not None and not walked[y]:
+        if y is not None and not walked[y] and prok[mi]:
             inh[(y, mi)] = max(inh.get((y, mi), 0.0), wv)
 class Features:
+    scg_is_euk: Optional[np.ndarray] = None
+
+
+def split_markers(f):
+    """-> (f with its bacterial / archaeal marker columns only, f with its eukaryote columns only or None).
+    Every reader of the INLOOP markers takes the first, so eukaryote columns can never reach it."""
+    is_euk = getattr(f, "scg_is_euk", None)
+    if is_euk is None or not np.any(is_euk):
+        return f, None
+    is_euk = np.asarray(is_euk, bool)
+    out = []
+    for cols in (~is_euk, is_euk):
+        hit, new = cols[f.scg_m], np.cumsum(cols) - 1
+        part = copy.copy(f)
+        part.scg_u, part.scg_m, part.scg_w = f.scg_u[hit], new[f.scg_m[hit]].astype(f.scg_m.dtype), f.scg_w[hit]
+        part.scg_names = [x for x, c in zip(f.scg_names, cols) if c]
+        part.scg_is_bac, part.scg_is_ar = np.asarray(f.scg_is_bac)[cols], np.asarray(f.scg_is_ar)[cols]
+        part.scg_is_euk = is_euk[cols]
+        out.append(part)
+    return out[0], out[1]
 def nonparalog_marker_mask(...)
-    pres_all = tot_m[tot_m > 0]
+    # eukaryote columns are a cohort of their own, and the medians above never see them
+    is_euk = ~(is_bac | is_ar) if getattr(f, "scg_is_euk", None) is None else np.asarray(f.scg_is_euk, bool)
+    pres_all = tot_m[(tot_m > 0) & ~is_euk]
@@ before cap
+    if is_euk.any():
+        pres_euk = tot_m[is_euk & (tot_m > 0)]
+        exp_med[is_euk] = float(np.median(pres_euk)) if len(pres_euk) else 0.0
+
     cap = np.maximum(1.8 * exp_med, exp_med + 4.0)
+    if is_euk.any():                     # a marker with copies of its own would count against one alga's own pieces
+        cap[is_euk] = np.maximum(1.5 * exp_med, exp_med + 0.6)[is_euk]
     good = (tot_m <= cap) & (multi <= 0.15 * np.maximum(tot_m, 1.0))
-def feature_code_key() -> dict:
+def feature_code_key(euk_set: str = "") -> dict:
+    if euk_set:
+        from .euk_markers import inloop_sha256
+        comp["euk_markers_sha256"] = inloop_sha256(euk_set)
 def load_features(...)
-                  skip_uemb_handle: Optional[UembAsyncHandle] = None) -> Features:
+                  skip_uemb_handle: Optional[UembAsyncHandle] = None, euk_set: str = "") -> Features:
-    ck = feature_code_key()
+    ck = feature_code_key(euk_set)
-    su, sm, sw, names, isb, isa = scan_inloop_scg_paths(g, threads=scg_threads, backend=backend)
+    su, sm, sw, names, isb, isa = scan_inloop_scg_paths(g, threads=scg_threads, backend=backend,
+                                                         **({"euk_set": euk_set} if euk_set else {}))
-                 scg_is_bac=isb, scg_is_ar=isa, read_len=rl)
+                 scg_is_bac=isb, scg_is_ar=isa, read_len=rl, scg_is_euk=~(np.asarray(isb, bool) | np.asarray(isa, bool)))
diff --git a/python/opus_onephase/readout.py b/python/opus_onephase/readout.py   (set-aside bins)
-                                "n_circular": n_circ, "reason": reject_reason}
+                                "n_circular": n_circ, "reason": reject_reason,
+                                **{k: bm[k] for k in ("may_hold_two_eukaryotes",) if k in bm}}
diff --git a/python/opus_onephase/replicon_filter.py b/python/opus_onephase/replicon_filter.py
 def build_context(...)
+    from .features import nonparalog_marker_mask, split_markers
+    f = split_markers(f)[0]
     if len(f.scg_u):
-        from .features import nonparalog_marker_mask
 def _strain_load(...)
+    from .engine import is_euk_class
-    euk = (bp > 5.0e6 and nbac < 38 and nar < 15) or (bp > 3.0e6 and nbac < 20 and nar < 11)
-    return frac, float(euk)
+    return frac, float(is_euk_class(bp, nbac, nar))
diff --git a/python/opus_onephase/run.py b/python/opus_onephase/run.py
 def emit_walk_bins(...)   (end of the loop over final bins)
+        two = E.two_eukaryotes_flag(nd, P, np.array([u for ct in contigs[b] for u, _ in ct[0]], np.int64))
+        if two:
+            meta[b]["may_hold_two_eukaryotes"] = two
+            print(f"[euk_markers] {b} may hold two eukaryotes: {two}", flush=True)
 def main():
+    if P.euk_markers and not P.euk_busco_dirs.split(",")[0]:
+        ap.error("euk_markers needs --set euk_busco_dirs=UNIVERSAL[,LINEAGE...]")
-    f = load_features(g, refresh=a.fresh_features, backend=eff_backend)
+    f = load_features(g, refresh=a.fresh_features, backend=eff_backend,
+                      euk_set=P.euk_busco_dirs.split(",")[0] if P.euk_markers else "")
diff --git a/python/opus_onephase/test_engine.py b/python/opus_onephase/test_engine.py
+def test_euk_merge_terms():              (unchanged from part 3 of the earlier diff)
+def test_euk_markers_hidden_and_flag():  (setup and matrix checks unchanged from the earlier ..._soup_split; its split checks are replaced by:)
+    # every marker at two places: two algae in one bin; a copy-2 unitig is one place; either alga alone is clean
+    assert E.two_eukaryotes_flag(nd, P, np.arange(n)) == {"present": 30, "duplication": round(30 * (1.0 - P.scg_slack), 2)}
+    assert E.two_eukaryotes_flag(nd, P, np.r_[np.arange(30), np.arange(30)]) is None
+    assert E.two_eukaryotes_flag(nd, P, np.arange(30, 60)) is None
+    assert E.two_eukaryotes_flag(nd0, E.Params(), np.arange(n)) is None
diff --git a/python/opus_onephase/test_rust_parity.py b/python/opus_onephase/test_rust_parity.py
-    assert RB.EXPECTED_ABI_VERSION == 7
+    assert RB.EXPECTED_ABI_VERSION == 8
+def test_euk_markers_parity():           (unchanged from part 3 of the earlier diff)
diff --git a/python/opus_onephase/test_modules.py b/python/opus_onephase/test_modules.py
 (test_feature_cache_v3_code_key_no_legacy_reads: the literal version 3 became FT.FEATURES_VERSION, 4 places)
 test_scan_inloop_scg_paths_spans_and_siblings:
+    def fake_euk(records, threads=32, euk_set=""):           # the same hit for a bacterial and a eukaryote marker
+        list(records)
+        h = pd.DataFrame({"contig": ["0", "0"], "dna_start": [400, 400], "dna_end": [600, 600], "mi": [0, 1], "cov": [1.0, 1.0]})
+        return h, ["m0", "e0"], np.array([True, False]), np.array([False, False])
+    try:
+        FT._run_bm_scg = fake_euk
+        u, m, w, *_ = FT.scan_inloop_scg_paths(g, threads=1, euk_set="x")
+    finally:
+        FT._run_bm_scg = saved
+    assert set(u[m == 0].tolist()) == {0, 1, 2, 3} and set(u[m == 1].tolist()) == {0, 1, 3}, \
+        "a eukaryote marker must not be copied to the popped allele"
 test_nonparalog_marker_mask_domain_stratified:
+    # eukaryote columns: a cohort of their own that leaves the prokaryote verdicts and medians alone
+    e = [(uid + 10 * i + c, M + i, 1.0) for i in range(10) for c in range(50 if i == 0 else 1)]
+    no = np.zeros(10, bool)
+    f_e = dataclasses.replace(f, scg_u=np.array(su + [x[0] for x in e], np.int64), scg_m=np.array(sm + [x[1] for x in e], np.int64),
+                              scg_w=np.array(sw + [x[2] for x in e], np.float32), scg_names=np.r_[names, [f"E{i}" for i in range(10)]],
+                              scg_is_bac=np.r_[is_bac, no], scg_is_ar=np.r_[is_ar, no], scg_is_euk=np.r_[np.zeros(M, bool), ~no])
+    good_e, st_e = F.nonparalog_marker_mask(f_e)
+    assert np.array_equal(good_e[:M], good) and st_e == st and not good_e[M] and good_e[M + 1:].all()
```

## Results (wp3_rev6.results.md)

# Package 3 (Revision 6) results, euk_markers on, filtered marker lists

Completeness / purity, %.

| Test | Package 2 | Package 3 |
|---|---|---|
| T3a, two algae 1:1 | neither recovered | 97.59/97.96 and 95.23/98.22 |
| T3b, two algae 1:2 | 98.71/100 and 98.72/99.85 | identical |
| T1, one alga | 98.79/98.33 | identical |
| T2, Nannochloropsis | 76.97/77.98 | identical |
| T3s, two strains of one species | one bin | identical |
| T4, Chlamydomonas | 98.31/100 | identical (solver peak 1.02 GB) |
| T5, T6, T6s | n/a | identical |
| T7, diatom (hold-out) | not run | 79.56/78.04, recognised as diploid |

## Checks
- euk_gamma = 0: byte-identical to package 2 on T1, T2, T3a, T3b, T3s, T5, T6, T6s (T4 not run this way).
- Switch off: T1, T3b, T3s, T5, T6, T6s equal baseline.
- may_hold_two_eukaryotes: set on a deliberately merged T3a bin (59 present, duplication 31.55); off in every run with the penalty on, including T1, T4, T7.
- Python vs Rust: identical on T1, T3a, T3b, T6s.
- Unit tests: 94 pass, 14 fail (same 14 pre-existing failures that need Xu's data).

## Notes for the reviewer
- Tighter eukaryote copy cap costs a little on T3a: with the old cap and old rule it was 97.79/99.54 and 96.81/98.25. Not yet isolated which of the two changes caused it.
- T7 has now been used once as the hold-out; it must not guide tuning.
- algae/wp1a-blind was merged into algae/wp3-merge (filtered lists used everywhere). Both local.
- Nothing merged into windows-port or pushed. --algae does not yet enable euk_markers; would add at merge if the review agrees.
