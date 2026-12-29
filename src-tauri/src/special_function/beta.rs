//! beta.rs
//!
//! 複素数引数の Beta 関数 B(a, b) = Γ(a) Γ(b) / Γ(a + b) と、その偏導関数
//!
//! Γ を個別に計算すると、次の問題が起きるので、打ち消し合う部分を除いた式で計算する
//!  - |a| が大きいと、B(a, b) が表せる値でも、Γ(a) と Γ(a + b) がオーバーフローする
//!  - 偏導関数に現れる ψ(a) - ψ(a + b) が、|a| が大きいと桁落ちする

use num_complex::Complex;
use num_traits::{
    NumAssign,
    One,
    Zero,
};
use once_cell::sync::Lazy;

use super::gamma_big::{
    resize,
    BERNOULLI,
};
use crate::multi_precision::{
    big_float::BigFloat,
    ComplexF106,
    ComplexMath,
    RealMath,
    WrappedComplex,
    F106,
};
use crate::precision::convert_real;

pub(crate) trait Beta: Sized {
    fn beta(a: Self, b: Self) -> Self;
    /// ∂B/∂a (a, b). B は対称なので、 ∂B/∂b (a, b) = ∂B/∂a (b, a)
    fn beta_derivative(a: Self, b: Self) -> Self;
}

/// 漸近展開の係数を持つ実数型
pub(super) trait Asymptotic: RealMath + NumAssign + Copy + 'static {
    fn coefficients() -> &'static Coefficients<Self>;
}

pub(super) struct Coefficients<T> {
    /// ψ(z) の展開の係数 B_2k / 2k (k = 1, 2, ...)
    pub(super) digamma: Vec<T>,
    /// ln Γ(z) の展開の係数 B_2k / (2k (2k - 1))
    pub(super) ln_gamma: Vec<T>,
    sqrt_tau: T,
}

impl<T: RealMath + Copy> Coefficients<T> {
    fn new() -> Self {
        let digamma: Vec<T> = BERNOULLI.iter().map(convert_real).collect();
        let ln_gamma = digamma.iter().enumerate()
            .map(|(i, &c)| c / T::from_f64((2 * i + 1) as f64))
            .collect();
        Self { digamma, ln_gamma, sqrt_tau: T::tau().sqrt() }
    }
}

macro_rules! impl_asymptotic {
    ($($t:ty),*) => {
        $(
            impl Asymptotic for $t {
                fn coefficients() -> &'static Coefficients<Self> {
                    static COEFFICIENTS: Lazy<Coefficients<$t>> = Lazy::new(Coefficients::new);
                    &COEFFICIENTS
                }
            }
        )*
    };
}
impl_asymptotic!(f64, F106, BigFloat<5>, BigFloat<9>);

fn real<T: RealMath>(v: f64) -> Complex<T> {
    Complex::new(T::from_f64(v), T::zero())
}

fn norm<T: RealMath>(z: &Complex<T>) -> f64 {
    z.re.to_f64().hypot(z.im.to_f64())
}

/// # factor * exp(exponent)
///
/// 途中の値がオーバーフローしないように、指数を分けて持つ
#[derive(Clone, Copy)]
pub(super) struct Scaled<T> {
    pub(super) factor: Complex<T>,
    pub(super) exponent: Complex<T>,
}

impl<T: Asymptotic> Scaled<T> {
    fn mul(self, rhs: Self) -> Self {
        Self { factor: self.factor * rhs.factor, exponent: self.exponent + rhs.exponent }
    }

    fn div(self, rhs: Self) -> Self {
        Self { factor: self.factor / rhs.factor, exponent: self.exponent - rhs.exponent }
    }

    fn times(self, z: Complex<T>) -> Self {
        Self { factor: self.factor * z, ..self }
    }

    fn value(self) -> Complex<T> {
        self.factor * ComplexMath::exp(self.exponent)
    }
}

impl<T: Asymptotic> From<Complex<T>> for Scaled<T> {
    fn from(factor: Complex<T>) -> Self {
        Self { factor, exponent: Complex::zero() }
    }
}

/// z に最も近い整数が奇数かどうかと、その整数を引いた残りを求める
fn split_nearest_integer<T: Asymptotic>(z: Complex<T>) -> (bool, Complex<T>) {
    let half = T::from_f64(0.5);
    let n = (z.re + if z.re.is_sign_negative() { -half } else { half }).trunc();
    let is_odd = !(n * half).fract().is_zero();
    (is_odd, Complex::new(z.re - n, z.im))
}

fn is_integer<T: Asymptotic>(z: Complex<T>) -> bool {
    split_nearest_integer(z).1.is_zero()
}

/// # sin(πz) と cos(πz) を求める
///
/// πz のまま計算すると、整数の近くで πz の丸め誤差が拡大されるので、最も近い整数を引いてから計算する
pub(super) fn sin_cos_pi<T: Asymptotic>(z: Complex<T>) -> (Scaled<T>, Scaled<T>) {
    let (is_odd, rest) = split_nearest_integer(z);
    let half = T::from_f64(0.5);
    let (sin, cos) = (rest.re * T::pi()).sin_cos();
    let (sin, cos) = if is_odd { (-sin, -cos) } else { (sin, cos) };

    // exp(-π|y|) cosh(πy) と exp(-π|y|) sinh(πy)
    let exponent = T::pi() * rest.im.abs();
    let em1 = (-(exponent + exponent)).exp_m1();
    let cosh = T::one() + em1 * half;
    let sinh = if rest.im.is_sign_negative() { em1 * half } else { -em1 * half };

    let exponent = Complex::new(exponent, T::zero());
    (
        Scaled { factor: Complex::new(sin * cosh, cos * sinh), exponent },
        Scaled { factor: Complex::new(cos * cosh, -sin * sinh), exponent },
    )
}

/// ln(1 + z). |z| が小さくても桁落ちしない
fn ln_1p<T: Asymptotic>(z: Complex<T>) -> Complex<T> {
    // |1 + z|^2 - 1
    let x = z.re * (z.re + T::from_f64(2.0)) + z.im * z.im;
    Complex::new(x.ln_1p() * T::from_f64(0.5), z.im.atan2(T::one() + z.re))
}

/// ln(z / (z + d)). z と z + d の実部は正
fn ln_ratio<T: Asymptotic>(z: Complex<T>, d: Complex<T>) -> Complex<T> {
    let w = d / z;
    if norm(&w) < 0.5 { -ln_1p(w) } else { ComplexMath::ln(z / (z + d)) }
}

/// 漸近展開を使える大きさにするために、z に 1 を足す回数. 実部が 0 以上であること
pub(super) fn shift_count<T: Asymptotic>(z: &Complex<T>) -> u32 {
    // 展開の誤差は exp(-2π|z|) 程度までしか小さくならないので、必要なビット数に比例して大きくする
    let min_norm = 0.16 * (1.0 - T::EPSILON.log2());
    let (re, im) = (z.re.to_f64(), z.im.to_f64());
    // NaN の場合は 0 になる. F106 では、無限大の計算が NaN になって実部が負のまま渡されることがあるので、上限を設ける
    ((min_norm * min_norm - im * im).max(0.0).sqrt() - re).clamp(0.0, min_norm).ceil() as u32
}

/// Σ coefficients[k - 1] / z^2k
fn asymptotic_series<T: Asymptotic>(z: Complex<T>, coefficients: &[T]) -> Complex<T> {
    let z_inv = Complex::<T>::one() / z;
    let z2_inv = z_inv * z_inv;
    let mut power = Complex::<T>::one();
    let mut sum = Complex::<T>::zero();
    for &c in coefficients {
        power *= z2_inv;
        let term = power * c;
        sum += term;
        // NaN の場合も終わる
        let is_significant = norm(&term) > T::EPSILON * norm(&sum);
        if !is_significant {
            break;
        }
    }
    sum
}

/// # 実部が正の a, b について、B(a, b) を求める
fn beta_right_half<T: Asymptotic>(mut a: Complex<T>, mut b: Complex<T>) -> Scaled<T> {
    let one = Complex::<T>::one();
    let half = real::<T>(0.5);
    let mut c = a + b;

    // B(a, b) = B(a + 1, b) (a + b) / a. 除算を減らすために、分子と分母をまとめる
    let mut factor = Complex::new(T::coefficients().sqrt_tau, T::zero());
    let (mut numerator, mut denominator) = (one, one);
    let mut shift = |z: &mut Complex<T>, c: &mut Complex<T>, count: u32| {
        /// 除算の途中でオーバーフローしないための上限
        const MAX_NORM: f64 = 1e30;
        for _ in 0..count {
            numerator *= *c;
            denominator *= *z;
            *c += one;
            *z += one;
            if norm(&numerator).max(norm(&denominator)) > MAX_NORM {
                factor *= numerator / denominator;
                (numerator, denominator) = (one, one);
            }
        }
    };
    let count = shift_count(&a);
    shift(&mut a, &mut c, count);
    let count = shift_count(&b);
    shift(&mut b, &mut c, count);
    // a と b の虚部が打ち消し合うと、a と b が大きくても c は小さい
    let count = shift_count(&c);
    shift(&mut a, &mut c, count);
    factor *= numerator / denominator;

    // ln B = (a - 1/2) ln(a/c) + b ln(b/c) - (ln b)/2 + ln(2π)/2 + S(a) + S(b) - S(c)
    let series = |z| z * asymptotic_series(z, &T::coefficients().ln_gamma);
    let exponent = (a - half) * ln_ratio(a, b) + b * ln_ratio(b, a) - half * ComplexMath::ln(b)
        + series(a) + series(b) - series(c);
    Scaled { factor, exponent }
}

/// # 実部が正の z と z + d について、ψ(z) - ψ(z + d) を求める
fn digamma_difference_right_half<T: Asymptotic>(z: Complex<T>, d: Complex<T>) -> Complex<T> {
    let one = Complex::<T>::one();
    let (mut p, mut q) = (z, z + d);

    // ψ(p) - ψ(q) = ψ(p + 1) - ψ(q + 1) - (1/p - 1/q), 1/p - 1/q = d / pq
    let mut sum = Complex::<T>::zero();
    for _ in 0..shift_count(&p).max(shift_count(&q)) {
        sum += one / (p * q);
        p += one;
        q += one;
    }

    // ψ(p) = ln p - 1/2p - Σ B_2k / (2k p^2k)
    let series = |z| asymptotic_series(z, &T::coefficients().digamma);
    ln_ratio(p, d) - d * (sum + real::<T>(0.5) / (p * q)) - (series(p) - series(q))
}

/// 相反公式で実部を 0.5 以上にする必要があるかどうか
fn needs_reflection<T: Asymptotic>(z: Complex<T>) -> bool {
    z.re < T::from_f64(0.5)
}

/// # Γ(a) Γ(b) / Γ(a + b) を求める
///
/// 相反公式 Γ(z) = π / (sin(πz) Γ(1 - z)) で、すべての引数の実部を正にする
///
/// ## Params
///  - sin_c: sin(π(a + b)). 導関数を求める場合は、他の値に置き換える
fn beta_with<T: Asymptotic>(a: Complex<T>, b: Complex<T>, sin_c: Scaled<T>) -> Complex<T> {
    let one = Complex::<T>::one();
    let pi = Scaled::from(Complex::new(T::pi(), T::zero()));
    let c = a + b;
    let sin = |z| sin_cos_pi(z).0;
    match (needs_reflection(a), needs_reflection(b)) {
        (false, false) => beta_right_half(a, b),
        (false, true) => return beta_with(b, a, sin_c),
        (true, false) if needs_reflection(c) => {
            let (is_odd, rest) = split_nearest_integer(b);
            // b が整数なら、a と c が両方とも Γ の極でも、sin(πc) / sin(πa) = ±1 になる
            let ratio = if rest.is_zero() { real(if is_odd { -1.0 } else { 1.0 }).into() } else { sin_c.div(sin(a)) };
            beta_right_half(b, one - c).mul(ratio)
        },
        (true, false) => pi.div(sin(a)).div(beta_right_half(one - a, c).times(b)),
        (true, true) => {
            pi.mul(sin_c).div(sin(a)).div(sin(b)).div(beta_right_half(one - a, one - b).times(one - c))
        },
    }.value()
}

fn beta<T: Asymptotic>(a: Complex<T>, b: Complex<T>) -> Complex<T> {
    beta_with(a, b, sin_cos_pi(a + b).0)
}

/// # ψ(a) - ψ(a + b) を求める
fn digamma_difference<T: Asymptotic>(a: Complex<T>, b: Complex<T>) -> Complex<T> {
    let one = Complex::<T>::one();
    let pi = Complex::new(T::pi(), T::zero());
    let c = a + b;
    let pi_cot = |z| {
        let (sin, cos) = sin_cos_pi(z);
        pi * cos.factor / sin.factor
    };
    // ψ(z) = ψ(1 - z) - π cot(πz)
    match (needs_reflection(a), needs_reflection(c)) {
        (false, false) => digamma_difference_right_half(a, b),
        (true, false) => digamma_difference_right_half(one - a, a + c - one) - pi_cot(a),
        (false, true) => digamma_difference_right_half(a, one - a - c) + pi_cot(c),
        (true, true) => {
            // cot(πa) - cot(πc) = sin(πb) / (sin(πa) sin(πc)). b が整数なら、a と c が極でも差は 0 になる
            let cot_difference = if is_integer(b) {
                Complex::zero()
            } else {
                sin_cos_pi(b).0.div(sin_cos_pi(a).0).div(sin_cos_pi(c).0).value()
            };
            digamma_difference_right_half(one - a, -b) - pi * cot_difference
        },
    }
}

/// ∂B/∂a
fn beta_derivative<T: Asymptotic>(a: Complex<T>, b: Complex<T>) -> Complex<T> {
    let c = a + b;
    if needs_reflection(c) && is_integer(c) && !is_integer(b) {
        // c が Γ の極なら B(a, b) = 0 で、ψ(c) は発散する. 積の極限は、sin(πc) をその微分に置き換えた値になる
        return beta_with(a, b, sin_cos_pi(c).1.times(Complex::new(T::pi(), T::zero())));
    }
    beta(a, b) * digamma_difference(a, b)
}

impl Beta for Complex<f64> {
    fn beta(a: Self, b: Self) -> Self { beta(a, b) }
    fn beta_derivative(a: Self, b: Self) -> Self { beta_derivative(a, b) }
}

impl Beta for ComplexF106 {
    fn beta(a: Self, b: Self) -> Self { Self(beta(a.0, b.0)) }
    fn beta_derivative(a: Self, b: Self) -> Self { Self(beta_derivative(a.0, b.0)) }
}

/// 仮数の桁数 => 途中の計算に使う桁数. 指数の丸め誤差が拡大されるので、Gamma 関数と同じく1桁多くする
macro_rules! impl_beta {
    ($($n:literal => $guarded:literal),*) => {
        $(
            impl Beta for WrappedComplex<BigFloat<$n>> {
                fn beta(a: Self, b: Self) -> Self {
                    Self(resize(beta::<BigFloat<$guarded>>(resize(a.0), resize(b.0))))
                }
                fn beta_derivative(a: Self, b: Self) -> Self {
                    Self(resize(beta_derivative::<BigFloat<$guarded>>(resize(a.0), resize(b.0))))
                }
            }
        )*
    };
}
impl_beta!(4 => 5, 8 => 9);

#[cfg(test)]
mod tests {
    use super::*;
    use crate::multi_precision::{
        CalcComplex,
        F256,
        F512,
    };
    use crate::special_function::gamma::Gamma;
    use formulac::core::Real;

    type C64 = Complex<f64>;
    type C256 = WrappedComplex<F256>;
    type C512 = WrappedComplex<F512>;

    /// a, b, a + b の実部の符号のすべての組み合わせと、大きさが極端に異なる場合を含む
    const POINTS: [(C64, C64); 18] = [
        (C64::new(0.7, 0.3), C64::new(1.2, -0.4)), (C64::new(3.5, 1.0), C64::new(2.0, 0.0)),
        (C64::new(12.0, -7.0), C64::new(0.6, 9.0)), (C64::new(-0.3, 0.8), C64::new(2.6, 0.1)),
        (C64::new(-4.7, 0.2), C64::new(1.4, -0.3)), (C64::new(1.4, -0.3), C64::new(-4.7, 0.2)),
        (C64::new(-1.3, 0.6), C64::new(-2.2, 0.5)), (C64::new(0.3, 0.2), C64::new(0.4, 0.1)),
        (C64::new(0.2, 0.1), C64::new(0.1, -0.3)), (C64::new(2.7, 0.0), C64::new(-6.4, 0.0)),
        (C64::new(300.0, 20.0), C64::new(2.0, 0.0)), (C64::new(-250.3, 4.0), C64::new(1.5, 0.5)),
        (C64::new(1.0e7, 3.0e6), C64::new(1.7, 0.2)), (C64::new(-2.0e5, 7.0e5), C64::new(2.0, 0.0)),
        (C64::new(0.5, 40.0), C64::new(0.8, -39.0)), (C64::new(2.0, 200.0), C64::new(3.0, 150.0)),
        (C64::new(-3.4, 90.0), C64::new(1.2, -88.0)), (C64::new(-20.3, 0.01), C64::new(-7.6, 0.02)),
    ];

    fn c<C: CalcComplex>(z: C64) -> C {
        C::from_c64(z)
    }

    fn convert<C: CalcComplex, D: CalcComplex>(z: C) -> D {
        D::from_parts(convert_real(&z.re()), convert_real(&z.im()))
    }

    fn error<C: CalcComplex>(actual: C, expected: C) -> f64 {
        ((actual - expected.clone()).abs() / expected.abs()).to_f64()
    }

    fn check_known_values<C: CalcComplex + Beta>(epsilon: f64) {
        let one = || C::from_c64(C64::ONE);
        let int = |n: i32| C::from_c64(C64::new(n.into(), 0.0));
        let pi = C::from_parts(C::Real::pi(), C::Real::zero());
        assert!(error(C::beta(c(C64::new(0.5, 0.0)), c(C64::new(0.5, 0.0))), pi) < epsilon);
        // B(m, n) = (m - 1)! (n - 1)! / (m + n - 1)!
        assert!(error(C::beta(int(5), int(7)), one() / int(2310)) < epsilon);

        for (z, _) in POINTS {
            // B(z, 1) = 1/z, B(z, 2) = 1/(z (z + 1))
            let z: C = c(z);
            let inverse = one() / z.clone();
            let error_1 = error(C::beta(z.clone(), one()), inverse.clone());
            assert!(error_1 < epsilon, "B({z:?}, 1): {error_1}");
            let error_d = error(C::beta_derivative(z.clone(), one()), C::zero() - inverse.clone() * inverse.clone());
            assert!(error_d < epsilon, "∂B/∂a({z:?}, 1): {error_d}");
            let error_2 = error(C::beta(int(2), z.clone()), inverse / (z.clone() + one()));
            assert!(error_2 < epsilon, "B(2, {z:?}): {error_2}");
        }
    }

    #[test]
    fn matches_known_values() {
        check_known_values::<C64>(1e-12);
        check_known_values::<ComplexF106>(1e-28);
        check_known_values::<C256>(1e-75);
        check_known_values::<C512>(1e-152);
    }

    /// Gamma 関数から求めた値と一致すること
    #[test]
    fn matches_gamma() {
        for (a, b) in POINTS {
            let (a, b): (C512, C512) = (c(a), c(b));
            let error = error(C512::beta(a, b), a.gamma() * b.gamma() / (a + b).gamma());
            // |a| が大きいほど、Gamma 関数の引数の丸め誤差が拡大される
            assert!(error < 1e-144, "B({a:?}, {b:?}): {error}");
        }
    }

    /// 偏導関数が、数値微分と一致すること
    #[test]
    fn derivatives_match_finite_differences() {
        // 誤差は、刻み幅の2乗と、桁落ちによる 1e-154 / 刻み幅 の大きいほうになる
        let h: C512 = c(C64::new(1e-50, 0.0));
        for (a, b) in POINTS {
            let (a, b): (C512, C512) = (c(a), c(b));
            let da = (C512::beta(a + h, b) - C512::beta(a - h, b)) / (h + h);
            let db = (C512::beta(a, b + h) - C512::beta(a, b - h)) / (h + h);
            let errors = (error(C512::beta_derivative(a, b), da), error(C512::beta_derivative(b, a), db));
            assert!(errors.0 < 1e-85 && errors.1 < 1e-85, "({a:?}, {b:?}): {errors:?}");
        }
    }

    /// 低い精度でも、F512 で求めた値と一致すること
    #[test]
    fn precisions_agree() {
        fn check<C: CalcComplex + Beta>(epsilon: f64) {
            for (a, b) in POINTS {
                let exact = (C512::beta(c(a), c(b)), C512::beta_derivative(c(a), c(b)));
                let errors = (
                    error(C::beta(c(a), c(b)), convert(exact.0)),
                    error(C::beta_derivative(c(a), c(b)), convert(exact.1)),
                );
                assert!(errors.0 < epsilon && errors.1 < epsilon, "({a}, {b}): {errors:?}");
            }
        }
        check::<C64>(1e-12);
        check::<ComplexF106>(1e-28);
        check::<C256>(1e-73);
    }

    /// a と a + b が両方とも Γ の極になる点と、a + b だけが極になる点でも、有限の値になること
    #[test]
    fn stays_finite_at_removable_singularities() {
        fn check<C: CalcComplex + Beta>() {
            let z = |re: f64| C::from_c64(C64::new(re, 0.0));
            // B(z, 1) = 1/z, B(z, 2) = 1/(z (z + 1))
            for (a, b, value, derivative) in [(-2.0, 1.0, -0.5, -0.25), (-3.0, 2.0, 1.0 / 6.0, 5.0 / 36.0)] {
                assert!((C::beta(z(a), z(b)).to_c64() - value).norm() < 1e-14, "B({a}, {b})");
                assert!((C::beta(z(b), z(a)).to_c64() - value).norm() < 1e-14, "B({b}, {a})");
                assert!((C::beta_derivative(z(a), z(b)).to_c64() - derivative).norm() < 1e-14, "∂B/∂a({a}, {b})");
            }
            // B(-1/2, -1/2) = 0. すぐ隣の点の値と連続すること
            for (a, b) in [(-0.5, -0.5), (-1.5, 0.5), (0.75, -1.75)] {
                assert_eq!(C::beta(z(a), z(b)).to_c64().norm(), 0.0, "B({a}, {b})");
                let (at, near) = (C::beta_derivative(z(a), z(b)), C::beta_derivative(z(a + 1e-7), z(b)));
                assert!(error(at, near) < 1e-5, "∂B/∂a({a}, {b})");
            }
        }
        check::<C64>();
        check::<ComplexF106>();
        check::<C256>();
    }

    #[test]
    fn terminates_for_special_arguments() {
        let values = [0.0, -4.0, 1e30, -1e30, 1e300, f64::NAN, f64::INFINITY, f64::NEG_INFINITY];
        for a in values {
            for b in values {
                let (a, b) = (C64::new(a, 0.0), C64::new(1.5, b));
                let _ = (C64::beta(a, b), C64::beta_derivative(a, b));
                let _ = (ComplexF106::beta(c(a), c(b)), ComplexF106::beta_derivative(c(a), c(b)));
                let _ = (C256::beta(c(a), c(b)), C256::beta_derivative(c(a), c(b)));
            }
        }
        assert!(C64::beta(C64::new(f64::NAN, 0.0), C64::ONE).re.is_nan());
    }
}
