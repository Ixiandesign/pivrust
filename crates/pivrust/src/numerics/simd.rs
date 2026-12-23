//! Compile a function twice, for AVX2 and for the baseline processor, and pick at run time.
//!
//! Rust neither fuses nor reorders floating point operations, so both copies give the same bits; the AVX2 one only
//! works on four numbers at a time where the other works on two.

/// `vectorized! { fn name(a: &[f64], b: &mut [f64]) -> f64 { ... } }`: the function, compiled for both. Visibility and
/// doc comments go on the function as usual; generics are not supported.
macro_rules! vectorized {
    ($(#[$attribute:meta])* $visibility:vis fn $name:ident($($argument:ident : $kind:ty),* $(,)?) $(-> $result:ty)? $body:block) => {
        $(#[$attribute])*
        #[allow(clippy::too_many_arguments)]
        $visibility fn $name($($argument: $kind),*) $(-> $result)? {
            #[inline(always)]
            #[allow(clippy::too_many_arguments)]
            fn body($($argument: $kind),*) $(-> $result)? $body
            #[cfg(target_arch = "x86_64")]
            {
                #[target_feature(enable = "avx2")]
                #[allow(clippy::too_many_arguments)]
                unsafe fn wide($($argument: $kind),*) $(-> $result)? {
                    body($($argument),*)
                }
                if ::std::arch::is_x86_feature_detected!("avx2") {
                    // SAFETY: the processor has AVX2.
                    return unsafe { wide($($argument),*) };
                }
            }
            body($($argument),*)
        }
    };
}
pub(crate) use vectorized;
