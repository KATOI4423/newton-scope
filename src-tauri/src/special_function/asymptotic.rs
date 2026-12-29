//! asymptotic.rs
//!
//! ln Γ(z) と ψ(z) の漸近展開と、相反公式に必要な関数
//!
//! すべての精度で使えるように、実数型について共通の実装にする

use num_complex::Complex;
use num_traits::{
    NumAssign,
    One,
    Zero,
};
use once_cell::sync::Lazy;

use super::gamma_big::BERNOULLI;
use crate::multi_precision::{
    big_float::BigFloat,
    ComplexMath,
    RealMath,
    F106,
};
use crate::precision::convert_real;

/// 漸近展開の係数を持つ実数型
pub(super) trait Asymptotic: RealMath + NumAssign + Copy + 'static {
    fn coefficients() -> &'static Coefficients<Self>;
}

pub(super) struct Coefficients<T> {
    /// ψ(z) の展開の係数 B_2k / 2k (k = 1, 2, ...)
    pub(super) digamma: Vec<T>,
    /// ln Γ(z) の展開の係数 B_2k / (2k (2k - 1))
    pub(super) ln_gamma: Vec<T>,
    pub(super) sqrt_tau: T,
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

pub(super) fn norm<T: RealMath>(z: &Complex<T>) -> f64 {
    z.re.to_f64().hypot(z.im.to_f64())
}

/// |Re(z)| + |Im(z)|. 級数を打ち切る判定に使うので、|z| より速く計算できるもので済ませる
pub(super) fn norm_l1<T: RealMath>(z: &Complex<T>) -> f64 {
    z.re.to_f64().abs() + z.im.to_f64().abs()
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
    pub(super) fn mul(self, rhs: Self) -> Self {
        Self { factor: self.factor * rhs.factor, exponent: self.exponent + rhs.exponent }
    }

    pub(super) fn div(self, rhs: Self) -> Self {
        Self { factor: self.factor / rhs.factor, exponent: self.exponent - rhs.exponent }
    }

    pub(super) fn times(self, z: Complex<T>) -> Self {
        Self { factor: self.factor * z, ..self }
    }

    pub(super) fn value(self) -> Complex<T> {
        self.factor * ComplexMath::exp(self.exponent)
    }
}

impl<T: Asymptotic> From<Complex<T>> for Scaled<T> {
    fn from(factor: Complex<T>) -> Self {
        Self { factor, exponent: Complex::zero() }
    }
}

/// z に最も近い整数が奇数かどうかと、その整数を引いた残りを求める
pub(super) fn split_nearest_integer<T: Asymptotic>(z: Complex<T>) -> (bool, Complex<T>) {
    let half = T::from_f64(0.5);
    let n = (z.re + if z.re.is_sign_negative() { -half } else { half }).trunc();
    let is_odd = !(n * half).fract().is_zero();
    (is_odd, Complex::new(z.re - n, z.im))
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

/// 漸近展開を使える大きさにするために、z に 1 を足す回数. 実部が 0 以上か、虚部の絶対値が十分大きいこと
pub(super) fn shift_count<T: Asymptotic>(z: &Complex<T>) -> u32 {
    // 展開の誤差は exp(-2π|z|) 程度までしか小さくならないので、必要なビット数に比例して大きくする
    let min_norm = 0.16 * (1.0 - T::EPSILON.log2());
    let (re, im) = (z.re.to_f64(), z.im.to_f64());
    // 虚部だけで十分大きければ、実部が負でも足す必要はない
    if im.abs() >= min_norm {
        return 0;
    }
    // NaN の場合は 0 になる. F106 では、無限大の計算が NaN になって実部が負のまま渡されることがあるので、上限を設ける
    ((min_norm * min_norm - im * im).max(0.0).sqrt() - re).clamp(0.0, min_norm).ceil() as u32
}

/// Σ coefficients[k - 1] / z^2k
pub(super) fn asymptotic_series<T: Asymptotic>(z: Complex<T>, coefficients: &[T]) -> Complex<T> {
    let z_inv = Complex::<T>::one() / z;
    let z2_inv = z_inv * z_inv;
    let mut power = Complex::<T>::one();
    let mut sum = Complex::<T>::zero();
    for &c in coefficients {
        power *= z2_inv;
        let term = power * c;
        sum += term;
        // NaN の場合も終わる
        let is_significant = norm_l1(&term) > T::EPSILON * norm_l1(&sum);
        if !is_significant {
            break;
        }
    }
    sum
}
