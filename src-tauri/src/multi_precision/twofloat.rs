use std::fmt::LowerExp;
use std::ops::{
    Add, AddAssign,
    Sub, SubAssign,
    Mul, MulAssign,
    Div, DivAssign,
    Rem, RemAssign,
    Neg,
};
use std::str::FromStr;

use formulac::core::{
    ComplexNum,
    Real,
};
use num_complex::Complex;
use num_traits::{
    Float,
    Num,
    ToPrimitive,
    One,
    Zero,
};
use serde::{Deserialize, Serialize};
use twofloat::{
    TwoFloat,
    TwoFloatError,
};

use crate::multi_precision::{
    ComplexMath,
    MD,
    RealMath,
};

#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Serialize, Deserialize)]
pub(crate) struct F106 {
    inner: TwoFloat,
}

impl F106 {
    pub fn to_md128(&self) -> MD<128> {
        MD::<128>::from_f64(self.inner.hi()) + MD::<128>::from_f64(self.inner.lo())
    }
    pub fn to_f64(&self) -> f64 {
        self.inner.hi() + self.inner.lo()
    }
    pub fn is_sign_negative(&self) -> bool {
        self.inner.is_sign_negative()
    }
    pub fn infinity() -> Self {
        Self { inner: TwoFloat::infinity() }
    }
    pub fn is_finite(&self) -> bool {
        self.inner.is_finite()
    }
    pub fn is_infinite(&self) -> bool {
        self.inner.is_infinite()
    }
    pub fn floor(&self) -> Self {
        self.inner.floor().into()
    }
    pub fn new_add(lhs: f64, rhs: f64) -> Self {
        TwoFloat::new_add(lhs, rhs).into()
    }
    pub fn new_sub(lhs: f64, rhs: f64) -> Self {
        TwoFloat::new_sub(lhs, rhs).into()
    }
    pub fn new_mul(lhs: f64, rhs: f64) -> Self {
        TwoFloat::new_mul(lhs, rhs).into()
    }
    pub fn new_div(lhs: f64, rhs: f64) -> Self {
        TwoFloat::new_div(lhs, rhs).into()
    }

    /// # exp(-x) (x > 0) の値を高精度で計算する
    ///
    /// exp(-x) (x > 0) の精度が exp(x) の半分の桁程度しかないため、負の引数の場合は独自アルゴリズムにする.
    ///
    /// ``` math
    /// exp(-x) = ( exp(-x/(2^k)) )^(2^k)
    ///         = ( 1 / exp(x/(2^k)) )^(2^k)
    /// ```
    ///
    /// exp(x) と除算は高精度で計算可能、かつ、exp( x/(2^k) ) がオーバーフローしないように k を選ぶことで、
    /// exp(-x) を高精度かつ安全に計算できる。
    fn exp_narrowed_range(self) -> Self {
        let x = -self;

        // exp(x / 2^k) の引数を安全な範囲に収める
        let reduction_limit = Self::from_f64(300.0);
        let half = Self::from_f64(0.5);
        let mut z = x;
        let mut squarings = 0;

        while z > reduction_limit {
            z *= half;
            squarings += 1;
        }

        // exp(-z) = 1 / exp(z)
        let mut z = Self::one() / z.exp();

        // exp(-x) = exp(-z) ^ (2^k)
        for _ in 0..squarings {
            z *= z;
        }

        Self::from(z)
    }

    /// |x| < 0.5 の場合の asinh をマクローリン展開で近似する
    ///
    /// ``` math
    ///                  1   x^3    1*3   x^5     1*3*5   x^7
    /// asinh(x) = x  -  ― * ―――  + ――― * ―――  -  ――――― * ――― + ...
    ///                  2    3     2*4    5      2*4*6    7
    ///
    /// ```
    fn asinh_expand(self) -> Self {
        let x2 = self * self;
        let mut sum = self;
        let mut term = self;

        for n in 0..128 {
            let odd = Self::from_f64((2 * n + 1) as f64);
            let denominator = Self::from_f64((2 * (n + 1) * (2 * n + 3)) as f64);

            term = -(term * x2 * odd * odd / denominator);

            let next = sum + term;
            if next == sum {
                break;
            }

            sum = next;
        }

        sum
    }
}

impl LowerExp for F106 {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let md = self.to_md128();
        LowerExp::fmt(&md, f)
    }
}

impl From<TwoFloat> for F106 {
    fn from(value: TwoFloat) -> Self {
        Self { inner: value }
    }
}

impl Default for F106 {
    fn default() -> Self {
        Self { inner: TwoFloat::default() }
    }
}

impl Neg for F106 {
    type Output = Self;
    fn neg(self) -> Self::Output {
        Self::from(self.inner.neg())
    }
}

impl Add for F106 {
    type Output = Self;
    fn add(self, rhs: Self) -> Self::Output {
        Self::from(self.inner.add(rhs.inner))
    }
}

impl Sub for F106 {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self::Output {
        Self::from(self.inner.sub(rhs.inner))
    }
}

impl Mul for F106 {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self::Output {
        Self::from(self.inner.mul(rhs.inner))
    }
}

impl Div for F106 {
    type Output = Self;
    fn div(self, rhs: Self) -> Self::Output {
        // 筆算と同様に、f64 の商を剰余から順に3桁分求める
        let (a, b) = (self.inner, rhs.inner);
        let q1 = a.hi() / b.hi();
        if !q1.is_finite() || !b.hi().is_finite() {
            return Self::from_f64(q1);
        }
        let r = a - b * q1;
        let q2 = r.hi() / b.hi();
        let r = r - b * q2;
        let q3 = r.hi() / b.hi();
        Self::from(TwoFloat::new_add(q1, q2) + q3)
    }
}

impl Rem for F106 {
    type Output = Self;
    fn rem(self, rhs: Self) -> Self::Output {
        Self::from(self.inner.rem(rhs.inner))
    }
}

impl AddAssign for F106 {
    fn add_assign(&mut self, rhs: Self) {
        *self = self.add(rhs);
    }
}

impl SubAssign for F106 {
    fn sub_assign(&mut self, rhs: Self) {
        *self = self.sub(rhs);
    }
}

impl MulAssign for F106 {
    fn mul_assign(&mut self, rhs: Self) {
        *self = self.mul(rhs)
    }
}

impl DivAssign for F106 {
    fn div_assign(&mut self, rhs: Self) {
        *self = self.div(rhs)
    }
}

impl RemAssign for F106 {
    fn rem_assign(&mut self, rhs: Self) {
        *self = self.rem(rhs)
    }
}

impl Zero for F106 {
    fn is_zero(&self) -> bool {
        self.inner.is_zero()
    }
    fn set_zero(&mut self) {
        self.inner.set_zero();
    }
    fn zero() -> Self {
        Self::from(TwoFloat::zero())
    }
}

impl One for F106 {
    fn is_one(&self) -> bool {
        self.inner.is_one()
    }
    fn one() -> Self {
        Self::from(TwoFloat::one())
    }
    fn set_one(&mut self) {
        self.inner.set_one();
    }
}

impl Num for F106 {
    type FromStrRadixErr = TwoFloatError;

    /// twofloat v0.8.4 のfrom_str_radix は必ずエラーとなっている
    fn from_str_radix(str: &str, radix: u32) -> Result<Self, Self::FromStrRadixErr> {
        Ok(Self::from(TwoFloat::from_str_radix(str, radix)?))
    }
}

impl FromStr for F106 {
    type Err = TwoFloatError;

    /// twofloat v0.8.4 は from_str 未実装
    /// from_strMD<128>を経由してパースする
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let md = MD::<128>::from_str(s)
            .map_err(|_| TwoFloatError::ParseError)?;

        // 上位 f64 はそのまま変換し、 下位 f64 は元の値から引き算して求める
        let hi = md.to_f64();
        let md_hi = MD::<128>::from_f64(hi);
        let lo = (md - md_hi).to_f64();

        Ok(Self::from(TwoFloat::new_add(hi, lo)))
    }
}

mod consts {
    use super::*;
    pub const E: F106               = F106 { inner: twofloat::consts::E };
    pub const FRAC_1_PI: F106       = F106 { inner: twofloat::consts::FRAC_1_PI };
    pub const FRAC_1_SQRT_2: F106   = F106 { inner: twofloat::consts::FRAC_1_SQRT_2 };
    pub const FRAC_2_PI: F106       = F106 { inner: twofloat::consts::FRAC_2_PI };
    pub const FRAC_2_SQRT_PI: F106  = F106 { inner: twofloat::consts::FRAC_2_SQRT_PI };
    pub const FRAC_PI_2: F106       = F106 { inner: twofloat::consts::FRAC_PI_2 };
    pub const FRAC_PI_3: F106       = F106 { inner: twofloat::consts::FRAC_PI_3 };
    pub const FRAC_PI_4: F106       = F106 { inner: twofloat::consts::FRAC_PI_4 };
    pub const FRAC_PI_6: F106       = F106 { inner: twofloat::consts::FRAC_PI_6 };
    pub const FRAC_PI_8: F106       = F106 { inner: twofloat::consts::FRAC_PI_8 };
    pub const LN_2: F106            = F106 { inner: twofloat::consts::LN_2 };
    pub const LN_10: F106           = F106 { inner: twofloat::consts::LN_10 };
    pub const LOG10_2: F106         = F106 { inner: twofloat::consts::LOG10_2 };
    pub const LOG10_E: F106         = F106 { inner: twofloat::consts::LOG10_E };
    pub const LOG2_10: F106         = F106 { inner: twofloat::consts::LOG2_10 };
    pub const LOG2_E: F106          = F106 { inner: twofloat::consts::LOG2_E };
    pub const PI: F106              = F106 { inner: twofloat::consts::PI };
    pub const SQRT_2: F106          = F106 { inner: twofloat::consts::SQRT_2 };
    pub const TAU: F106             = F106 { inner: twofloat::consts::TAU };
}

impl Real for F106 {
    // Basic
    fn from_i32(v: i32) -> Self {
        Self { inner: TwoFloat::from(v) }
    }

    fn to_i32(&self) -> i32 {
        if !self.is_finite() {
            return 0;
        }

        // TwoFloat::to_i32 は小数部を切り捨て、範囲外なら None を返す
        self.inner.to_i32()
            .unwrap_or(if self.is_sign_negative() { i32::MIN } else { i32::MAX })
    }

    fn is_i32_compatible(&self) -> bool {
        // TwoFloat::to_i32 は小数部を切り捨てて Some を返すので、整数かどうかも確認する
        self.is_finite() && self.inner.fract().is_zero() && self.inner.to_i32().is_some()
    }

    // Constatns
    fn e()              -> Self { consts::E }
    fn frac_1_pi()      -> Self { consts::FRAC_1_PI }
    fn frac_1_sqrt_2()  -> Self { consts::FRAC_1_SQRT_2 }
    fn frac_2_pi()      -> Self { consts::FRAC_2_PI }
    fn frac_2_sqrt_pi() -> Self { consts::FRAC_2_SQRT_PI }
    fn frac_pi_2()      -> Self { consts::FRAC_PI_2 }
    fn frac_pi_3()      -> Self { consts::FRAC_PI_3 }
    fn frac_pi_4()      -> Self { consts::FRAC_PI_4 }
    fn frac_pi_6()      -> Self { consts::FRAC_PI_6 }
    fn frac_pi_8()      -> Self { consts::FRAC_PI_8 }
    fn ln_2()           -> Self { consts::LN_2 }
    fn ln_10()          -> Self { consts::LN_10 }
    fn log2_10()        -> Self { consts::LOG2_10 }
    fn log2_e()         -> Self { consts::LOG2_E }
    fn log10_2()        -> Self { consts::LOG10_2 }
    fn log10_e()        -> Self { consts::LOG10_E }
    fn pi()             -> Self { consts::PI }
    fn sqrt_2()         -> Self { consts::SQRT_2 }
    fn tau()            -> Self { consts::TAU }
}

impl RealMath for F106 {
    // Basic
    fn from_f64(v: f64) -> Self {
        Self { inner: TwoFloat::from_f64(v) }
    }

    fn fract(self) -> Self {
        Self::from(self.inner.fract())
    }

    fn trunc(self) -> Self {
        Self::from(self.inner.trunc())
    }

    // Trigonometric functions
    fn sin(self) -> Self {
        Self::from(self.inner.sin())
    }
    fn cos(self) -> Self {
        Self::from(self.inner.cos())
    }
    fn tan(self) -> Self {
        Self::from(self.inner.tan())
    }
    fn asin(self) -> Self {
        Self::from(self.inner.asin())
    }
    fn acos(self) -> Self {
        Self::from(self.inner.acos())
    }
    fn atan(self) -> Self {
        Self::from(self.inner.atan())
    }
    fn atan2(self, other: Self) -> Self {
        Self::from(self.inner.atan2(other.inner))
    }
    fn sin_cos(self) -> (Self, Self) {
        let (sin, cos) = self.inner.sin_cos();
        (Self::from(sin), Self::from(cos))
    }

    // Hyperbolic functions
    fn sinh(self) -> Self {
        if self.is_zero() {
            return self;
        }

        let exp = self.exp();
        let exp_neg = (-self).exp();
        (exp - exp_neg) * Self::from_f64(0.5)
    }
    fn cosh(self) -> Self {
        let exp = self.exp();
        let exp_neg = (-self).exp();
        (exp + exp_neg) * Self::from_f64(0.5)
    }
    /// - |x| <= 0.5: tanh(x) = sinh(x) / cosh(x)
    /// - |x| >  0.5: tanh(x) = sgn(x) * (1 - exp(-2|x|)) / (1 + exp(-2|x|))
    fn tanh(self) -> Self {
        let abs_x = self.abs();

        if abs_x <= Self::from_f64(0.5) {
            return self.sinh() / self.cosh();
        }

        let exp = (Self::from_f64(-2.0) * abs_x).exp();
        let result = (Self::one() - exp) / (Self::one() + exp);

        if self.is_sign_negative() {
            -result
        } else {
            result
        }
    }
    /// - |x| <= 0.5: asinh(x) = x - x^3 / 6 + 3x^5 / 40 - 5x^7 / 112 + ...
    /// - |x| > 0.5: asinh(x) = ln(x + √(x^2 + 1)) = sgn(x) * [ln(|x|) + ln(1 + √(1 + 1/|x|^2))]
    fn asinh(self) -> Self {
        let abs_x = self.abs();
        if abs_x <= Self::from_f64(0.5) {
            return self.asinh_expand();
        }

        let inv_x = Self::one() / abs_x;
        let result = abs_x.ln() + (Self::one() + (Self::one() + inv_x * inv_x).sqrt()).ln();

        if self.is_sign_negative() {
            -result
        } else {
            result
        }
    }
    fn acosh(self) -> Self {
        Self::from(self.inner.acosh())
    }
    fn atanh(self) -> Self {
        Self::from(self.inner.atanh())
    }

    // Exponential and Logarithmic
    fn exp(self) -> Self {
        if !self.is_finite() {
            // ! finite の場合は、 TwoFloat の処理に任せる
            Self::from(self.inner.exp())
        } else if self.is_sign_negative() {
            // 負の場合は TwoFloat の精度が低いので、特別処理
            self.exp_narrowed_range()
        } else {
            Self::from(self.inner.exp())
        }
    }
    fn ln(self) -> Self {
        Self::from(self.inner.ln())
    }
    fn log10(self) -> Self {
        Self::from(self.inner.log10())
    }

    // Others
    fn sqrt(self) -> Self {
        Self::from(self.inner.sqrt())
    }
    fn abs(self) -> Self {
        Self::from(self.inner.abs())
    }
    fn hypot(self, other: Self) -> Self {
        Self::from(self.inner.hypot(other.inner))
    }

    // Power
    fn pow(self, rhs: Self) -> Self {
        Self::from(self.inner.powf(rhs.inner))
    }
    fn powi(self, n: i32) -> Self {
        Self::from(self.inner.powi(n))
    }
}

/// formulac で使用する、F106 の複素数型
///
/// `Complex<F106>` には `ComplexNum` を直接実装できない（orphan rule）ため、newtype にする。
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct ComplexF106(pub(crate) Complex<F106>);

impl From<Complex<F106>> for ComplexF106 {
    fn from(value: Complex<F106>) -> Self {
        Self(value)
    }
}

impl From<F106> for ComplexF106 {
    fn from(value: F106) -> Self {
        Self(Complex::from(value))
    }
}

impl Neg for ComplexF106 {
    type Output = Self;
    fn neg(self) -> Self::Output {
        Self(-self.0)
    }
}

impl Add for ComplexF106 {
    type Output = Self;
    fn add(self, rhs: Self) -> Self::Output {
        Self(self.0 + rhs.0)
    }
}

impl Sub for ComplexF106 {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self::Output {
        Self(self.0 - rhs.0)
    }
}

impl Mul for ComplexF106 {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self::Output {
        Self(self.0 * rhs.0)
    }
}

impl Div for ComplexF106 {
    type Output = Self;
    fn div(self, rhs: Self) -> Self::Output {
        // num_complex の除算は実数の除算が2回必要なので、逆数を1回だけ求めて掛ける
        let (a, b) = (self.0, rhs.0);
        let inv = F106::one() / (b.re * b.re + b.im * b.im);
        Self(Complex::new(
            (a.re * b.re + a.im * b.im) * inv,
            (a.im * b.re - a.re * b.im) * inv,
        ))
    }
}

impl Zero for ComplexF106 {
    fn is_zero(&self) -> bool {
        self.0.is_zero()
    }
    fn zero() -> Self {
        Self(Complex::zero())
    }
}

impl One for ComplexF106 {
    fn one() -> Self {
        Self(Complex::one())
    }
}

impl ComplexNum for ComplexF106 {
    type Real = F106;

    // Basic
    fn re(&self) -> Self::Real { self.0.re }
    fn im(&self) -> Self::Real { self.0.im }
    fn from_parts(re: Self::Real, im: Self::Real) -> Self { Self(Complex::new(re, im)) }

    // Arithmetic operator
    fn div(self, rhs: Self) -> Self { self / rhs }

    // Trigonometric functions
    fn sin(self) -> Self { Self(ComplexMath::sin(self.0)) }
    fn cos(self) -> Self { Self(ComplexMath::cos(self.0)) }
    fn sin_cos(self) -> (Self, Self) {
        let (sin, cos) = ComplexMath::sin_cos(self.0);
        (Self(sin), Self(cos))
    }
    fn tan(self) -> Self { Self(ComplexMath::tan(self.0)) }
    fn asin(self) -> Self { Self(ComplexMath::asin(self.0)) }
    fn acos(self) -> Self { Self(ComplexMath::acos(self.0)) }
    fn atan(self) -> Self { Self(ComplexMath::atan(self.0)) }

    // Hyperbolic functions
    fn sinh(self) -> Self { Self(ComplexMath::sinh(self.0)) }
    fn cosh(self) -> Self { Self(ComplexMath::cosh(self.0)) }
    fn tanh(self) -> Self { Self(ComplexMath::tanh(self.0)) }
    fn asinh(self) -> Self { Self(ComplexMath::asinh(self.0)) }
    fn acosh(self) -> Self { Self(ComplexMath::acosh(self.0)) }
    fn atanh(self) -> Self { Self(ComplexMath::atanh(self.0)) }

    // Exponential and Logarithmic
    fn exp(self) -> Self { Self(ComplexMath::exp(self.0)) }
    fn ln(self) -> Self { Self(ComplexMath::ln(self.0)) }
    fn log10(self) -> Self { Self(ComplexMath::log10(self.0)) }

    // Others
    fn sqrt(self) -> Self { Self(ComplexMath::sqrt(self.0)) }
    fn abs(self) -> Self::Real { ComplexMath::abs(self.0).re }
    fn conj(self) -> Self { Self(ComplexMath::conj(self.0)) }

    // Power
    fn powc(self, rhs: Self) -> Self { Self(ComplexMath::powc(self.0, rhs.0)) }
    fn powi(self, n: i32) -> Self { Self(ComplexMath::powi(self.0, n)) }
}

#[cfg(test)]
mod twofloat_tests {
    use std::io::Write;

use super::*;

    fn report_hyperbolic_accuracy(
        name: &str,
        x: f64,
        f106: F106,
        md: MD<128>,
    ) {
        print!("{name:<5} x={x:>22.14e} ");
        let actual = f106.to_md128();
        print!("F106={actual:.35e} MD={md:.35e} ");
        std::io::stdout().flush().unwrap();
        if ! md.is_finite() {
            println!(" # WARN: MD is not finite.");
            return;
        }

        let delta = actual.clone() - md.clone();
        print!("delta={delta:.8e} ");
        let abs_error = delta.clone().abs();
        print!("abs_err={abs_error:.8e} ");
        let zero = MD::<128>::from_f64(0.0);
        if md == zero {
            println!("rel_err=N/A");
        } else {
            let relative_error = abs_error.clone() / md.clone().abs();
            println!("rel_err={relative_error:.8e}");
        }
    }

    fn check_hyperbolic_unrestricted(x: f64) {
        let xf = F106::from_f64(x);
        let xm = MD::<128>::from_f64(x);

        report_hyperbolic_accuracy("sinh", x, xf.sinh(), xm.clone().sinh());
        report_hyperbolic_accuracy("cosh", x, xf.cosh(), xm.clone().cosh());
        report_hyperbolic_accuracy("tanh", x, xf.tanh(), xm.clone().tanh());
        report_hyperbolic_accuracy("asinh", x, xf.asinh(), xm.asinh());
    }

    #[test]
    fn test_hyperbolic_function_accuracy_against_md128() {
        // sinh / cosh / tanh / asinh
        let general_inputs: &[f64] = &[
            -100.0,
            -20.0,
            -10.0,
            -1.0,
            -0.5,
            -1e-8,
            -1e-20,
            -1e-30,
            0.0,
            1e-30,
            1e-20,
            1e-8,
            0.1,
            0.5,
            1.0,
            std::f64::consts::FRAC_PI_2,
            2.0,
            10.0,
            20.0,
            100.0,
        ];

        for &x in general_inputs {
            check_hyperbolic_unrestricted(x);
        }

        // asinh: 極端に大きい入力も追加
        for &x in &[-1e100, 1e100] {
            let xf = F106::from_f64(x);
            let xm = MD::<128>::from_f64(x);

            report_hyperbolic_accuracy("asinh", x, xf.asinh(), xm.asinh());
        }

        // acosh: 実数の定義域は x >= 1
        let one_next_up = f64::from_bits(1.0_f64.to_bits() + 1);

        let acosh_inputs: &[f64] = &[
            1.0,
            one_next_up,
            1.0 + 1e-12,
            1.0001,
            1.1,
            1.5,
            2.0,
            10.0,
            100.0,
            1e100,
        ];

        for &x in acosh_inputs {
            let xf = F106::from_f64(x);
            let xm = MD::<128>::from_f64(x);

            report_hyperbolic_accuracy("acosh", x, xf.acosh(), xm.acosh());
        }

        // atanh: 実数の定義域は -1 < x < 1
        // ±1 に最も近い f64 の内部値も調べる
        let one_next_down = f64::from_bits(1.0_f64.to_bits() - 1);

        let atanh_inputs: &[f64] = &[
            -one_next_down,
            -0.9,
            -0.5,
            -0.1,
            -1e-8,
            -1e-20,
            -1e-30,
            0.0,
            1e-30,
            1e-20,
            1e-8,
            0.1,
            0.5,
            0.9,
            one_next_down,
        ];

        for &x in atanh_inputs {
            let xf = F106::from_f64(x);
            let xm = MD::<128>::from_f64(x);

            report_hyperbolic_accuracy("atanh", x, xf.atanh(), xm.atanh());
        }
    }
}

#[cfg(test)]
mod formulac_tests {
    use super::*;

    /// formulac::core::Real が要求する整数変換の仕様を満たすこと
    #[test]
    fn integer_conversion() {
        for v in [i32::MIN, -1, 0, 1, i32::MAX] {
            assert_eq!(F106::from_i32(v).to_i32(), v);
            assert!(F106::from_i32(v).is_i32_compatible());
        }
        // 小数部は0方向に切り捨てる
        for (v, expected) in [(2.5, 2), (-2.5, -2), (0.5, 0), (1e300, i32::MAX), (-1e300, i32::MIN)] {
            let v = F106::from_f64(v);
            assert_eq!(v.to_i32(), expected);
            assert!(!v.is_i32_compatible());
        }
    }

    #[test]
    fn integer_conversion_of_non_finite() {
        for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let v = F106::from_f64(v);
            assert_eq!(v.to_i32(), 0);
            assert!(!v.is_i32_compatible());
        }
    }

    /// newtype を通して formulac で数式を評価できること
    #[test]
    fn eval_formula() {
        let parts = |re: f64, im: f64| ComplexF106::from_parts(F106::from_f64(re), F106::from_f64(im));
        let (f, df) = formulac::Builder::<ComplexF106, 1>::new("z^3 / 2 - 1", ["z"])
            .compile_with_derivative("z").unwrap();
        let args = [parts(1.0, 2.0)];
        assert_eq!(f.eval(&args), parts(-6.5, -1.0));
        assert_eq!(df.eval(&args), parts(-4.5, 6.0));
    }
}

/// 初等関数の値を、より高精度な MD<256> の値と比較する
#[cfg(test)]
mod precision_tests {
    use super::*;

    type M = MD<256>;

    const EPSILON: f64 = 1e-30;

    fn to_md(x: F106) -> M {
        M::from_f64(x.inner.hi()) + M::from_f64(x.inner.lo())
    }

    /// 下位 f64 も 0 でない値を使う
    fn samples(scale: f64) -> impl Iterator<Item = F106> {
        (-60..60).map(move |i| F106::from_f64((i as f64 + 0.37) * scale) / F106::from_f64(3.0))
    }

    fn check(name: &str, x: F106, actual: F106, expected: M) {
        let error = ((to_md(actual) - expected.clone()) / expected).abs().to_f64();
        // exp などでは、x 自体の丸め誤差が |x| 倍に拡大される
        let tolerance = EPSILON * x.to_f64().abs().clamp(1.0, 1e3);
        assert!(error < tolerance, "{name}({:e}): relative error = {error:e}", x.to_f64());
    }

    /// 桁数の少ない小数も、F106 の精度で読み込めること
    #[test]
    fn parse_decimal() {
        for (s, num, den) in [("0.1", 1.0, 10.0), ("0.3", 3.0, 10.0), ("1e-30", 1.0, 1e30), ("-2.5", -5.0, 2.0),
                              ("0.3333", 3333.0, 10000.0), ("123456789", 123456789.0, 1.0)] {
            let expected = M::from_f64(num) / M::from_f64(den);
            // 1e30 は f64 で正確に表せないので、f64 の精度で比較する
            let tolerance = if den == 1e30 { 1e-16 } else { EPSILON };
            let actual = F106::from_str(s).unwrap();
            let error = ((to_md(actual) - expected.clone()) / expected).abs().to_f64();
            assert!(error < tolerance, "{s}: relative error = {error:e}");
        }
    }

    #[test]
    fn division() {
        for scale in [1e-100, 1.0, 1e100] {
            for x in samples(scale) {
                let y = F106::from_f64(0.7) / F106::from_f64(1.1);
                check("div", x, y / x, to_md(y) / to_md(x));
            }
        }
    }
}
