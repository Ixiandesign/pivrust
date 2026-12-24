//! A matrix-product kernel for the solver's small matrices (a few hundred rows and columns at most), x86-64 with AVX2
//! and FMA: 6 x 8 tiles, the right factor packed into panels of eight columns, the left factor read in place.
//!
//! Each element is accumulated with fused multiply-adds in the order of the inner index, then added to (or written
//! over) the output, which is what `matrixmultiply`'s FMA kernel does for inner dimensions up to its block size.

use std::arch::x86_64::*;
use std::cell::RefCell;

/// The largest dimension this kernel is used for (matrixmultiply blocks beyond 256, which would change the rounding).
pub(crate) const LARGEST: usize = 256;
const MR: usize = 6;
const NR: usize = 8;

thread_local! {
    static PACKED: RefCell<Vec<f64>> = const { RefCell::new(Vec::new()) };
}

/// One tile of `ROWS x 8`: `c += a b` (`add`) or `c = a b`, `a` with strides `rs`, `cs`, `b` a packed panel.
#[inline]
#[target_feature(enable = "avx2,fma")]
unsafe fn tile<const ROWS: usize>(
    k: usize,
    a: *const f64,
    rs: isize,
    cs: isize,
    mut b: *const f64,
    c: *mut f64,
    ld: usize,
    add: bool,
) {
    let mut acc = [[_mm256_setzero_pd(); 2]; ROWS];
    let mut a = a;
    for _ in 0..k {
        let (b0, b1) = (_mm256_loadu_pd(b), _mm256_loadu_pd(b.add(4)));
        for r in 0..ROWS {
            let x = _mm256_broadcast_sd(&*a.offset(r as isize * rs));
            acc[r][0] = _mm256_fmadd_pd(x, b0, acc[r][0]);
            acc[r][1] = _mm256_fmadd_pd(x, b1, acc[r][1]);
        }
        a = a.offset(cs);
        b = b.add(NR);
    }
    for r in 0..ROWS {
        let out = c.add(r * ld);
        for h in 0..2 {
            let mut v = acc[r][h];
            if add {
                v = _mm256_add_pd(_mm256_loadu_pd(out.add(4 * h)), v);
            }
            _mm256_storeu_pd(out.add(4 * h), v);
        }
    }
}

#[inline]
#[target_feature(enable = "avx2,fma")]
unsafe fn tile_rows(
    rows: usize,
    k: usize,
    a: *const f64,
    rs: isize,
    cs: isize,
    b: *const f64,
    c: *mut f64,
    ld: usize,
    add: bool,
) {
    match rows {
        6 => tile::<6>(k, a, rs, cs, b, c, ld, add),
        5 => tile::<5>(k, a, rs, cs, b, c, ld, add),
        4 => tile::<4>(k, a, rs, cs, b, c, ld, add),
        3 => tile::<3>(k, a, rs, cs, b, c, ld, add),
        2 => tile::<2>(k, a, rs, cs, b, c, ld, add),
        _ => tile::<1>(k, a, rs, cs, b, c, ld, add),
    }
}

/// `c = a b` (`add` false) or `c += a b`; `a` is `m x k`, `b` is `k x n`, both with any strides, `c` row-major with
/// leading dimension `ld`.
///
/// # Safety
/// The processor must have AVX2 and FMA, every element of the three matrices must be readable (`c` writable), and `c`
/// must not overlap `a` or `b`.
#[target_feature(enable = "avx2,fma")]
pub(crate) unsafe fn product(
    m: usize,
    k: usize,
    n: usize,
    a: *const f64,
    rsa: isize,
    csa: isize,
    b: *const f64,
    rsb: isize,
    csb: isize,
    c: *mut f64,
    ld: usize,
    add: bool,
) {
    PACKED.with(|buffer| {
        let mut packed = buffer.borrow_mut();
        let panels = n.div_ceil(NR);
        packed.resize(panels * k * NR, 0.0);
        for q in 0..panels {
            let width = NR.min(n - q * NR);
            let panel = &mut packed[q * k * NR..(q + 1) * k * NR];
            for (p, row) in panel.chunks_exact_mut(NR).enumerate() {
                let source = b.offset(p as isize * rsb + (q * NR) as isize * csb);
                for (j, value) in row.iter_mut().enumerate() {
                    *value = if j < width { *source.offset(j as isize * csb) } else { 0.0 };
                }
            }
        }
        for q in 0..panels {
            let width = NR.min(n - q * NR);
            let panel = packed.as_ptr().add(q * k * NR);
            let mut i = 0;
            while i < m {
                let rows = MR.min(m - i);
                let left = a.offset(i as isize * rsa);
                let out = c.add(i * ld + q * NR);
                if width == NR {
                    tile_rows(rows, k, left, rsa, csa, panel, out, ld, add);
                } else {
                    let mut edge = [0.0f64; MR * NR];
                    tile_rows(rows, k, left, rsa, csa, panel, edge.as_mut_ptr(), NR, false);
                    for r in 0..rows {
                        for j in 0..width {
                            let target = out.add(r * ld + j);
                            *target = if add { *target + edge[r * NR + j] } else { edge[r * NR + j] };
                        }
                    }
                }
                i += rows;
            }
        }
    });
}
