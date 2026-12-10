//! ngcore's own elementary functions (`libsrc/core/simd_math.hpp`).
//!
//! netgen does **not** use the platform libm for `sin`, `cos`, `atan2`, `acos`
//! and `cbrt`: `include/mydefs.hpp` has `using ngcore::math::sin;` (etc.), so
//! every unqualified call in `namespace netgen` resolves to these Cephes-based
//! polynomial versions. Porting them (rather than calling `f64::sin`) keeps
//! results bit-identical to netgen, and makes them identical across platforms,
//! which libm never is.
//!
//! These are the scalar (`SIMD<double,1>`) instantiations. They belong to
//! ngcore and will move to a `netgen-core` crate once one exists.
//!
//! Edge cases: upstream converts the rounded quadrant with `lround`, whose
//! result for NaN or values beyond `i64` is unspecified; here it saturates
//! (`as i64`). Only `|x| > 5.8e18` and NaN are affected.

/// `sincof`: sine polynomial on `[-pi/4, pi/4]` (Cephes).
const SINCOF: [f64; 6] = [
    1.58962301576546568060E-10,
    -2.50507477628578072866E-8,
    2.75573136213857245213E-6,
    -1.98412698295895385996E-4,
    8.33333333332211858878E-3,
    -1.66666666666666307295E-1,
];

/// `coscof`: cosine polynomial on `[-pi/4, pi/4]` (Cephes).
const COSCOF: [f64; 6] = [
    -1.13585365213876817300E-11,
    2.08757008419747316778E-9,
    -2.75573141792967388112E-7,
    2.48015872888517045348E-5,
    -1.38888888888730564116E-3,
    4.16666666666665929218E-2,
];

#[inline]
fn sincos_reduced(x: f64) -> (f64, f64) {
    let x2 = x * x;
    let s = ((((SINCOF[0] * x2 + SINCOF[1]) * x2 + SINCOF[2]) * x2 + SINCOF[3]) * x2 + SINCOF[4]) * x2 + SINCOF[5];
    let s = x + x * x * x * s;
    let c = ((((COSCOF[0] * x2 + COSCOF[1]) * x2 + COSCOF[2]) * x2 + COSCOF[3]) * x2 + COSCOF[4]) * x2 + COSCOF[5];
    let c = 1.0 - 0.5 * x2 + x2 * x2 * c;
    (s, c)
}

/// `(sin x, cos x)` with Cody-Waite reduction by `pi/2` (`ngcore::sincos`).
#[inline]
pub fn sincos(x: f64) -> (f64, f64) {
    // Cody-Waite: pi/2 split into a 33-bit part and correction (fdlibm)
    const PIO2_HI: f64 = 1.57079632673412561417E0;
    const PIO2_LO: f64 = 6.07710050650619224932E-11;

    let y = ((2.0 / std::f64::consts::PI) * x).round();
    let q = y as i64;
    let (s1, c1) = sincos_reduced(x - y * PIO2_HI - y * PIO2_LO);

    let s2 = if q & 1 == 0 { s1 } else { c1 };
    let s = if q & 2 == 0 { s2 } else { -s2 };
    let c2 = if q & 1 == 0 { c1 } else { -s1 };
    let c = if q & 2 == 0 { c2 } else { -c2 };
    (s, c)
}

/// `ngcore::math::sin`.
#[inline]
pub fn sin(x: f64) -> f64 {
    sincos(x).0
}

/// `ngcore::math::cos`.
#[inline]
pub fn cos(x: f64) -> f64 {
    sincos(x).1
}

#[inline]
fn sign_bit(x: f64) -> bool {
    (x.to_bits() as i64) < 0
}

/// `ngcore::math::atan2`: reduction to `[0, tan(pi/8)]` and a rational
/// approximation (Moshier, sec. 4.9).
// PIO2_HI and PI_HI round to FRAC_PI_2 and PI; kept as upstream writes them.
#[allow(clippy::approx_constant)]
pub fn atan2(y: f64, x: f64) -> f64 {
    const T3P8: f64 = 2.41421356237309504880; // tan(3pi/8)
    const TP8: f64 = 0.41421356237309504880; // tan(pi/8)
    const PIO2_HI: f64 = 1.57079632679489655800e+00;
    const PIO2_LO: f64 = 6.12323399573676603587e-17;
    const PI_HI: f64 = 3.14159265358979311600e+00;
    const PI_LO: f64 = 1.22464679914735317720e-16;

    let ysign = sign_bit(y);
    let xsign = sign_bit(x);
    // inf/inf: use +-1/+-1; 0/0: use y/1 to keep the sign of zero
    let (bx, by) = (x.to_bits() << 1, y.to_bits() << 1);
    let bothinf = bx == (0x7ff << 53) && by == (0x7ff << 53);
    let bothzero = bx == 0 && by == 0;
    let sgn = |neg: bool| if neg { -1.0 } else { 1.0 };
    let num = if bothinf { sgn(ysign) } else { y };
    let den = if bothinf {
        sgn(xsign)
    } else if bothzero {
        1.0
    } else {
        x
    };
    let t = num / den;

    let at = t.abs();
    let big = at > T3P8;
    let mid = at > TP8;
    let xr = if big {
        -1.0 / at
    } else if mid {
        (at - 1.0) / (at + 1.0)
    } else {
        at
    };
    let z = xr * xr;
    let p = ((-0.8409808780644997716001 * z - 8.83860837023772394279) * z - 21.8476213081316705724) * z
        - 14.8307050340438946993;
    let q = (((z + 15.4974124675307267552) * z + 62.7906555762653017263) * z + 92.2381329856214406485) * z
        + 44.4921151021319438465;
    let r = xr + xr * z * (p / q);
    let (hi, lo) = if big {
        (PIO2_HI, PIO2_LO)
    } else if mid {
        (0.5 * PIO2_HI, 0.5 * PIO2_LO)
    } else {
        (0.0, 0.0)
    };
    let r = hi + (r + lo);
    let r = if sign_bit(t) { -r } else { r };

    // x < 0 (including -0): shift by +-pi
    let rx = if ysign { (r - PI_HI) - PI_LO } else { (r + PI_HI) + PI_LO };
    if xsign {
        rx
    } else {
        r
    }
}

/// `ngcore::math::acos`: clamps to `[-1, 1]`, then
/// `atan2(sqrt((1-x)(1+x)), x)`.
pub fn acos(x: f64) -> f64 {
    let x = if x > 1.0 { 1.0 } else { x };
    let x = if -1.0 > x { -1.0 } else { x };
    atan2(((1.0 - x) * (1.0 + x)).sqrt(), x)
}

/// `ngcore::math::cbrt`: polynomial start plus three Newton steps.
pub fn cbrt(x: f64) -> f64 {
    let mut a = if x < 0.0 { -x } else { x };
    let mut correction = 0;
    if a < f64::MIN_POSITIVE {
        a *= 2f64.powi(54);
        correction = -54;
    }
    let bits = a.to_bits();
    // 0, inf and nan return x
    let special = ((bits >> 52) & 2047) == 2047 || (bits << 1) == 0;
    let e = ((bits >> 52) & 2047) as i64 - 1023 + correction;
    let q = (e + 1074) / 3 - 358;
    let mantissa = f64::from_bits((bits & 0xfffffffffffff) | (((1023 + e - 3 * q) as u64) << 52));
    let scale = f64::from_bits(((1023 + q) as u64) << 52);

    let a = mantissa;
    let mut r = ((((6.067507661319302e-05 * a + -0.0016718798884351356) * a + 0.018694798810849338) * a
        + -0.11290585995314265)
        * a
        + 0.4880841295041025)
        * a
        + 0.6105363149353815;
    for _ in 0..3 {
        r = r + (a / (r * r) - r) / 3.0;
    }
    r *= scale;
    let r = if 0.0 > x { -r } else { r };
    if special {
        x
    } else {
        r
    }
}

/// The functions netgen does take from the platform's C library (`pow`,
/// `exp`, `log`, ...; upstream calls `std::pow` and friends, and the
/// `sin`/`cos`/`atan2` here are the port's direct `std` calls, not ngcore's).
///
/// By default each calls the `std` method of the same name, which calls the
/// platform's libm: the bits C++ netgen gets on the same machine. Those differ
/// by an ulp or so between Apple's libm, glibc, the MSVC CRT and wasm. With the
/// `portable-math` feature they call the vendored pure-Rust libm, the one `std`
/// uses on `wasm32-unknown-unknown`, so every platform gets the bits a browser
/// build gets.
pub mod libm {
    /// Whether these functions are the vendored libm (`portable-math`).
    /// Golden tests whose C++ output depends on the platform's libm compare
    /// only when this is `false`.
    pub const PORTABLE: bool = cfg!(feature = "portable-math");

    macro_rules! pick {
        ($(#[$doc:meta] $name:ident($($a:ident),+) => $std:expr, $lm:path;)*) => {$(
            #[$doc]
            #[inline]
            #[must_use]
            pub fn $name($($a: f64),+) -> f64 {
                #[cfg(feature = "portable-math")]
                {
                    $lm($($a),+)
                }
                #[cfg(not(feature = "portable-math"))]
                {
                    $std
                }
            }
        )*};
    }
    pick! {
        /// `x^y` (`f64::powf`).
        pow(x, y) => x.powf(y), ::libm::pow;
        /// `e^x` (`f64::exp`).
        exp(x) => x.exp(), ::libm::exp;
        /// The natural logarithm (`f64::ln`).
        ln(x) => x.ln(), ::libm::log;
        /// `sqrt(x^2 + y^2)` (`f64::hypot`).
        hypot(x, y) => x.hypot(y), ::libm::hypot;
        /// The platform's `sin` (`f64::sin`), not ngcore's [`super::sin`].
        sin(x) => x.sin(), ::libm::sin;
        /// The platform's `cos` (`f64::cos`), not ngcore's [`super::cos`].
        cos(x) => x.cos(), ::libm::cos;
        /// The platform's `atan2(y, x)` (`f64::atan2`), not ngcore's [`super::atan2`].
        atan2(y, x) => y.atan2(x), ::libm::atan2;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn close_to_libm() {
        for k in -2000..2000 {
            let x = k as f64 * 0.01;
            assert!((sin(x) - x.sin()).abs() < 1e-15, "sin {x}");
            assert!((cos(x) - x.cos()).abs() < 1e-15, "cos {x}");
            let y = 0.37 * x - 1.0;
            assert!((atan2(y, x) - y.atan2(x)).abs() < 2e-15, "atan2 {y} {x}");
            let c = x / 20.0;
            if c.abs() <= 1.0 {
                assert!((acos(c) - c.acos()).abs() < 2e-15, "acos {c}");
            }
            assert!((cbrt(x) - x.cbrt()).abs() < 1e-15 * x.abs().max(1.0), "cbrt {x}");
        }
    }

    #[test]
    fn atan2_special_values() {
        assert_eq!(atan2(0.0, 0.0), 0.0);
        assert!(sign_bit(atan2(-0.0, 0.0)));
        assert_eq!(atan2(0.0, -0.0), std::f64::consts::PI);
        assert_eq!(atan2(f64::INFINITY, f64::INFINITY), std::f64::consts::FRAC_PI_4);
        assert_eq!(acos(2.0), 0.0);
        assert_eq!(cbrt(-27.0), -3.0);
        assert_eq!(cbrt(0.0), 0.0);
    }
}
