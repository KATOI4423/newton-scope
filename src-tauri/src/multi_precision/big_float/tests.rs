//! 正しい値は、dashu で結果より高い精度で計算して求める

use dashu_float::{
    round::mode::HalfAway,
    FBig,
};
use formulac::core::Real;
use num_traits::{
    One,
    Zero,
};
use std::str::FromStr;

use super::BigFloat;
use crate::multi_precision::{
    RealMath,
    MD,
};

/// 検証に使う型. F512 の結果の誤差を十分に区別できる精度にする
type Exact = MD<704>;

fn exact<const N: usize>(x: BigFloat<N>) -> Exact {
    x.to_fbig().into()
}

/// # 正しい値との差を、最下位の桁を単位として求める
fn ulps<const N: usize>(actual: BigFloat<N>, expected: &Exact) -> f64 {
    if expected.is_zero() {
        return if actual.is_zero() { 0.0 } else { f64::INFINITY };
    }
    let error = (exact(actual) - expected.clone()) / expected.clone();
    // F512 の誤差は f64 でも表せる
    error.to_f64().abs() / BigFloat::<N>::EPSILON
}

/// 再現できる擬似乱数 (xorshift)
struct Random(u64);

impl Random {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    /// 仮数のすべての桁が埋まった、絶対値が 2^(-exp_range) から 2^exp_range までの値
    ///
    /// 桁上がりや桁借りが連続する場合も調べるために、すべてのビットが 0 または 1 の桁を混ぜる
    fn big<const N: usize>(&mut self, exp_range: i32) -> BigFloat<N> {
        let limbs: [u64; N] = std::array::from_fn(|_| match self.next() % 6 {
            0 => 0,
            1 => u64::MAX,
            _ => self.next(),
        });
        let exp = (self.next() % (2 * exp_range as u64 + 1)) as i32 - exp_range;
        let magnitude = BigFloat::from_mantissa(&limbs) + BigFloat::pow2(-1);
        let value = magnitude.mul_pow2(exp);
        if self.next() % 2 == 0 { value } else { -value }
    }
}

/// 四則演算と平方根の誤差が、最下位の桁の半分 (丸め誤差) を超えないこと
fn check_arithmetic<const N: usize>() {
    /// 0.5 に、省いた桁による誤差と検証側の誤差を加えた値. 仮数が 0.5 に近いときに、相対誤差が最大になる
    const MAX_ULPS: f64 = 0.500_001;
    let mut random = Random(0x9e37_79b9_7f4a_7c15);
    for i in 0..4000 {
        // 指数が近い場合と、片方が結果にほとんど影響しない場合の両方を調べる
        let range = [1, 3, 70, 32 * N as i32 + 2][i % 4];
        let (a, b): (BigFloat<N>, BigFloat<N>) = (random.big(range), random.big(range));
        let (x, y) = (exact(a), exact(b));
        // 和と差は、検証側の精度を超える桁が必要なことがあるので、丸めずに計算する
        let sum = |b: BigFloat<N>| -> Exact {
            let (a, b) = (a.to_fbig(), b.to_fbig());
            let unlimited = |v: FBig<HalfAway, 2>| v.with_precision(0).value();
            (unlimited(a) + unlimited(b)).into()
        };
        for (name, actual, expected) in [
            ("+", a + b, sum(b)),
            ("-", a - b, sum(-b)),
            ("*", a * b, x.clone() * y.clone()),
            ("/", a / b, x.clone() / y),
            ("sqrt", a.abs().sqrt(), x.abs().sqrt()),
        ] {
            let limit = if name == "sqrt" { 1.0 } else { MAX_ULPS };
            let error = ulps(actual, &expected);
            assert!(error <= limit, "{name}: {error} ulps\na = {a:e}\nb = {b:e}");
        }
    }
}

#[test]
fn arithmetic_is_correctly_rounded() {
    check_arithmetic::<2>();
    check_arithmetic::<4>();
    check_arithmetic::<8>();
    check_arithmetic::<9>();
}

/// 近い値の差で、桁が大量に打ち消し合っても正確なこと
#[test]
fn subtraction_is_exact_for_close_values() {
    let one = BigFloat::<4>::one();
    for k in 1..256 {
        let d = BigFloat::pow2(-k);
        assert_eq!((one + d) - one, d, "{k}");
        assert_eq!(one - (one - d), d, "{k}");
    }
    assert_eq!(one + BigFloat::pow2(-300), one);
    assert_eq!(one - BigFloat::pow2(-300), one);
    assert!(!(one - one).is_sign_negative());
}

/// 無限大, NaN, 0 の扱いが、f64 と同じこと
#[test]
fn special_values_behave_like_f64() {
    fn same(a: BigFloat<4>, b: f64) -> bool {
        let a = a.to_f64();
        if b.is_nan() { a.is_nan() } else { a == b && a.is_sign_negative() == b.is_sign_negative() }
    }

    let values = [0.0, -0.0, 1.0, -1.0, 0.5, -2.0, f64::INFINITY, f64::NEG_INFINITY, f64::NAN];
    let big = BigFloat::<4>::from_f64;
    for a in values {
        for b in values {
            let (x, y) = (big(a), big(b));
            for (name, actual, expected) in [
                ("+", x + y, a + b), ("-", x - y, a - b), ("*", x * y, a * b), ("/", x / y, a / b), ("%", x % y, a % b),
                ("hypot", x.hypot(y), if a.is_infinite() || b.is_infinite() { f64::INFINITY } else { (a * a + b * b).sqrt() }),
            ] {
                assert!(same(actual, expected) || (expected - actual.to_f64()).abs() < 1e-15, "{a} {name} {b}: {actual:e}");
            }
            assert_eq!(x.partial_cmp(&y), a.partial_cmp(&b), "{a} {b}");
            let (actual, expected) = (x.atan2(y).to_f64(), a.atan2(b));
            assert!(
                actual.is_nan() && expected.is_nan()
                    || ((actual - expected).abs() < 1e-15 && actual.is_sign_negative() == expected.is_sign_negative()),
                "atan2({a}, {b}): {actual} != {expected}",
            );
        }

        type Pair = (&'static str, fn(BigFloat<4>) -> BigFloat<4>, fn(f64) -> f64);
        let functions: [Pair; 17] = [
            ("exp", RealMath::exp, f64::exp), ("exp_m1", RealMath::exp_m1, f64::exp_m1), ("ln", RealMath::ln, f64::ln),
            ("ln_1p", RealMath::ln_1p, f64::ln_1p),
            ("sqrt", RealMath::sqrt, f64::sqrt), ("sin", RealMath::sin, f64::sin), ("cos", RealMath::cos, f64::cos),
            ("tan", RealMath::tan, f64::tan), ("asin", RealMath::asin, f64::asin), ("acos", RealMath::acos, f64::acos),
            ("atan", RealMath::atan, f64::atan), ("sinh", RealMath::sinh, f64::sinh), ("cosh", RealMath::cosh, f64::cosh),
            ("tanh", RealMath::tanh, f64::tanh), ("asinh", RealMath::asinh, f64::asinh),
            ("acosh", RealMath::acosh, f64::acosh), ("atanh", RealMath::atanh, f64::atanh),
        ];
        for (name, f, g) in functions {
            let (actual, expected) = (f(big(a)), g(a));
            let is_close = (actual.to_f64() - expected).abs() <= 1e-15 * expected.abs().max(1.0);
            assert!(same(actual, expected) || (expected.is_finite() && is_close), "{name}({a}): {actual:e} != {expected}");
        }
    }
}

/// 結果が表せる範囲を超えても、無限大または 0 になること
#[test]
fn out_of_range_results_saturate() {
    let huge = BigFloat::<4>::from_f64(1e30);
    assert_eq!(huge.exp(), BigFloat::INFINITY);
    assert_eq!((-huge).exp(), BigFloat::ZERO);
    assert_eq!((-huge).exp_m1(), -BigFloat::one());
    assert_eq!(huge.tanh(), BigFloat::one());
    let large = BigFloat::<4>::from_f64(3.0e8).exp(); // 2^(4.3e8)
    assert_eq!(large * large, BigFloat::INFINITY);
    assert_eq!(BigFloat::one() / large / large, BigFloat::ZERO);
}

#[test]
fn f64_conversion_round_trips() {
    for v in [0.1, -1.5, 1e300, f64::MAX, f64::MIN_POSITIVE, 5e-324, 1.234e-310, 3.0] {
        assert_eq!(BigFloat::<4>::from_f64(v).to_f64(), v);
        assert_eq!(BigFloat::<8>::from_f64(v).to_f64(), v);
    }
    // 1 + 2^-53 は最近接偶数への丸めで 1 になるが、下に桁が残っていれば切り上がる
    let half_ulp = BigFloat::<4>::one() + BigFloat::pow2(-53);
    assert_eq!(half_ulp.to_f64(), 1.0);
    assert_eq!((half_ulp + BigFloat::pow2(-200)).to_f64(), 1.0 + f64::EPSILON);
    assert_eq!(BigFloat::<4>::pow2(2000).to_f64(), f64::INFINITY);
    assert_eq!(BigFloat::<4>::pow2(-2000).to_f64(), 0.0);
}

fn check_constants<const N: usize>() {
    type Pair<const N: usize> = (&'static str, fn() -> BigFloat<N>, fn() -> Exact);
    let constants: [Pair<N>; 19] = [
        ("e", Real::e, Real::e), ("1/π", Real::frac_1_pi, Real::frac_1_pi),
        ("1/√2", Real::frac_1_sqrt_2, Real::frac_1_sqrt_2), ("2/π", Real::frac_2_pi, Real::frac_2_pi),
        ("2/√π", Real::frac_2_sqrt_pi, Real::frac_2_sqrt_pi), ("π/2", Real::frac_pi_2, Real::frac_pi_2),
        ("π/3", Real::frac_pi_3, Real::frac_pi_3), ("π/4", Real::frac_pi_4, Real::frac_pi_4),
        ("π/6", Real::frac_pi_6, Real::frac_pi_6), ("π/8", Real::frac_pi_8, Real::frac_pi_8),
        ("ln2", Real::ln_2, Real::ln_2), ("ln10", Real::ln_10, Real::ln_10), ("log2(10)", Real::log2_10, Real::log2_10),
        ("log2(e)", Real::log2_e, Real::log2_e), ("log10(2)", Real::log10_2, Real::log10_2),
        ("log10(e)", Real::log10_e, Real::log10_e), ("π", Real::pi, Real::pi), ("√2", Real::sqrt_2, Real::sqrt_2),
        ("2π", Real::tau, Real::tau),
    ];
    for (name, actual, expected) in constants {
        let error = ulps(actual(), &expected());
        assert!(error <= 2.0, "{name}: {error} ulps");
    }
}

#[test]
fn constants_are_accurate() {
    check_constants::<4>();
    check_constants::<8>();
}

/// 初等関数の誤差が、最下位の桁の数倍に収まること
fn check_functions<const N: usize>() {
    const MAX_ULPS: f64 = 8.0;
    type Pair<const N: usize> = (&'static str, fn(BigFloat<N>) -> BigFloat<N>, fn(Exact) -> Exact, fn(f64) -> bool);
    let functions: [Pair<N>; 15] = [
        ("exp", RealMath::exp, RealMath::exp, |_| true),
        ("exp_m1", RealMath::exp_m1, RealMath::exp_m1, |_| true),
        ("ln", RealMath::ln, RealMath::ln, |x| x > 0.0),
        ("ln_1p", RealMath::ln_1p, RealMath::ln_1p, |x| x > -1.0),
        ("log10", RealMath::log10, RealMath::log10, |x| x > 0.0),
        ("sin", RealMath::sin, RealMath::sin, |_| true),
        ("cos", RealMath::cos, RealMath::cos, |_| true),
        ("atan", RealMath::atan, RealMath::atan, |_| true),
        ("asin", RealMath::asin, RealMath::asin, |x| x.abs() < 1.0),
        ("acos", RealMath::acos, RealMath::acos, |x| x.abs() < 1.0),
        ("sinh", RealMath::sinh, RealMath::sinh, |_| true),
        ("cosh", RealMath::cosh, RealMath::cosh, |_| true),
        ("tanh", RealMath::tanh, RealMath::tanh, |_| true),
        ("asinh", RealMath::asinh, RealMath::asinh, |_| true),
        ("atanh", RealMath::atanh, RealMath::atanh, |x| x.abs() < 1.0),
    ];
    let mut random = Random(0x1234_5678_9abc_def1);
    let mut points: Vec<BigFloat<N>> = [1.0, -1.0, 0.5, 2.0, 1.5, -0.7, 3.0, 10.0, -20.5, 0.999, 1.001, 100.0, 1e-3]
        .map(BigFloat::from_f64).to_vec();
    points.extend((0..12).map(|_| random.big::<N>(4)));
    for (name, f, g, is_valid) in functions {
        for &x in &points {
            if !is_valid(x.to_f64()) {
                continue;
            }
            let error = ulps(f(x), &g(exact(x)));
            assert!(error <= MAX_ULPS, "{name}({x:e}): {error} ulps");
        }
    }
}

#[test]
fn f256_functions_are_accurate() {
    check_functions::<4>();
}

#[test]
fn f512_functions_are_accurate() {
    check_functions::<8>();
}

/// 特殊関数の途中の計算に使う精度
#[test]
fn guarded_functions_are_accurate() {
    check_functions::<5>();
    check_functions::<9>();
}

/// 引数が小さくても、相対誤差が大きくならないこと. 級数の先頭の数項と比較する
#[test]
fn functions_keep_relative_accuracy_near_zero() {
    type Series = (&'static str, fn(BigFloat<4>) -> BigFloat<4>, [f64; 2]);
    // f(x) = x + c2 x^2 + c3 x^3 + O(x^4)
    let functions: [Series; 10] = [
        ("exp_m1", RealMath::exp_m1, [2.0, 6.0]),
        ("ln_1p", RealMath::ln_1p, [-2.0, 3.0]),
        ("sin", RealMath::sin, [f64::INFINITY, -6.0]),
        ("tan", RealMath::tan, [f64::INFINITY, 3.0]),
        ("asin", RealMath::asin, [f64::INFINITY, 6.0]),
        ("atan", RealMath::atan, [f64::INFINITY, -3.0]),
        ("sinh", RealMath::sinh, [f64::INFINITY, 6.0]),
        ("tanh", RealMath::tanh, [f64::INFINITY, -3.0]),
        ("asinh", RealMath::asinh, [f64::INFINITY, -6.0]),
        ("atanh", RealMath::atanh, [f64::INFINITY, 3.0]),
    ];
    for (name, f, [d2, d3]) in functions {
        for exp in [-90, -300, -1100] {
            let x = BigFloat::<4>::from_f64(1.0 / 3.0).mul_pow2(exp);
            let expected = x + x * x / BigFloat::from_f64(d2) + x * x * x / BigFloat::from_f64(d3);
            let error = ((f(x) - expected) / expected).to_f64().abs() / BigFloat::<4>::EPSILON;
            assert!(error <= 8.0, "{name}(2^{exp} / 3): {error} ulps");
        }
    }
    let d = BigFloat::<4>::pow2(-100);
    let expected = d - (d * d).mul_pow2(-1) + d * d * d / BigFloat::from_f64(3.0);
    assert!((((BigFloat::one() + d).ln() - expected) / expected).to_f64().abs() < 1e-75);
}

/// 大きい引数でも、三角関数が周期を正しく引くこと
#[test]
fn trigonometric_functions_reduce_large_arguments() {
    let k = BigFloat::<4>::from_f64(1e15) * BigFloat::from_f64(1e15);
    let x = BigFloat::from_f64(0.7);
    let (sin, cos) = (k * BigFloat::tau() + x).sin_cos();
    // k * 2π の丸め誤差が残るので、その分だけ許容する
    assert!((sin - x.sin()).to_f64().abs() < 1e-44);
    assert!((cos - x.cos()).to_f64().abs() < 1e-44);
    for x in [1e40, 1e300, -1e300] {
        let (sin, cos) = BigFloat::<4>::from_f64(x).sin_cos();
        assert!(((sin * sin + cos * cos).to_f64() - 1.0).abs() < 1e-15);
    }
}

#[test]
fn atan2_is_accurate_in_all_quadrants() {
    for (y, x) in [(1.0, 3.0), (2.5, -1.0), (-0.3, -4.0), (-7.0, 0.2), (1e-200, 1.0), (1e-200, -1.0), (1.0, 1e-200), (1e300, 1e-300)] {
        let actual = BigFloat::<8>::from_f64(y).atan2(BigFloat::from_f64(x));
        let error = ulps(actual, &Exact::from_f64(y).atan2(Exact::from_f64(x)));
        assert!(error <= 8.0, "atan2({y}, {x}): {error} ulps");
    }
}

#[test]
fn powers_match_repeated_multiplication() {
    let x = BigFloat::<4>::from_f64(1.7);
    assert_eq!(x.powi(0), BigFloat::one());
    assert_eq!(x.powi(3), x * x * x);
    assert_eq!(x.powi(-2), BigFloat::one() / (x * x));
    assert_eq!((-x).pow(BigFloat::from_f64(3.0)), -(x * x * x));
    let root = x.pow(BigFloat::from_f64(0.5));
    assert!(((root * root - x) / x).to_f64().abs() < 1e-75);
    assert!((-x).pow(BigFloat::from_f64(0.5)).is_nan());
}

#[test]
fn integer_conversion() {
    let big = BigFloat::<4>::from_f64;
    for v in [0, 1, -1, 42, i32::MAX, i32::MIN] {
        assert_eq!(BigFloat::<4>::from_i32(v).to_i32(), v);
        assert!(BigFloat::<4>::from_i32(v).is_i32_compatible());
    }
    assert_eq!((big(2.9).to_i32(), big(-2.9).to_i32()), (2, -2));
    assert_eq!((big(1e20).to_i32(), big(-1e20).to_i32()), (i32::MAX, i32::MIN));
    assert_eq!((BigFloat::<4>::INFINITY.to_i32(), BigFloat::<4>::NAN.to_i32()), (0, 0));
    for v in [0.5, 1e20, f64::INFINITY, f64::NAN] {
        assert!(!big(v).is_i32_compatible(), "{v}");
    }
}

#[test]
fn trunc_and_fract() {
    let big = BigFloat::<4>::from_f64;
    for v in [0.0, 0.3, 1.0, 1.75, -2.5, 1e18, 123456.789, 1e100] {
        assert_eq!(big(v).trunc().to_f64(), v.trunc(), "{v}");
        assert_eq!(big(v).fract().to_f64(), v.fract(), "{v}");
    }
}

#[test]
fn decimal_strings_are_parsed_and_formatted() {
    let tenth = BigFloat::<4>::from_str("0.1").unwrap();
    assert_eq!(tenth, BigFloat::one() / BigFloat::from_f64(10.0));
    assert_eq!(BigFloat::<4>::from_str("-1.25e-3").unwrap(), -BigFloat::from_f64(1.25) / BigFloat::from_f64(1000.0));
    assert!(BigFloat::<4>::from_str("abc").is_err());

    assert_eq!(format!("{:.5e}", BigFloat::<4>::pi()), "3.14159e+00");
    assert_eq!(format!("{:.3e}", tenth), "1.000e-01");
    assert_eq!(format!("{:.3e}", -BigFloat::<4>::from_f64(9.9996e20)), "-1.000e+21");
    assert_eq!(format!("{:.3e}", BigFloat::<4>::ZERO), "0.000e+00");
    assert_eq!(format!("{:e} {:e}", BigFloat::<4>::NAN, -BigFloat::<4>::INFINITY), "NaN -inf");
    let pi = "3.14159265358979323846264338327950288419716939937510582097494459230781640628620";
    assert_eq!(format!("{:e}", BigFloat::<4>::pi()), format!("{pi}e+00"));
}

/// 保存と読み込みで、1ビットも変わらないこと
#[test]
fn serialization_round_trips() {
    let mut random = Random(42);
    let mut values: Vec<BigFloat<8>> = (0..100).map(|_| random.big(1000)).collect();
    values.extend([BigFloat::ZERO, -BigFloat::ZERO, BigFloat::one(), -BigFloat::INFINITY]);
    for x in values {
        let json = serde_json::to_string(&x).unwrap();
        let loaded: BigFloat<8> = serde_json::from_str(&json).unwrap();
        assert_eq!(loaded, x);
        assert_eq!(loaded.is_sign_negative(), x.is_sign_negative());
    }
}

/// 壊れた値を読み込まないこと
#[test]
fn malformed_values_are_rejected() {
    let valid = serde_json::to_string(&BigFloat::<2>::one()).unwrap();
    assert_eq!(valid, "\"80000000000000000000000000000000p1\"");
    for text in [
        "\"\"", "\"p1\"", "1.5", "\"80000000000000000000000000000000\"", "\"8000000000000000p1\"",
        "\"00000000000000000000000000000000p1\"", "\"80000000000000000000000000000000p99999999999\"",
        "\"+0000000000000008000000000000000p1\"", "\"--80000000000000000000000000000000p1\"",
        "\"8000000000000000000000000000000あp1\"",
    ] {
        assert!(serde_json::from_str::<BigFloat<2>>(text).is_err(), "{text}");
    }
}
