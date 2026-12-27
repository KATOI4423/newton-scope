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
use once_cell::sync::Lazy;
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

#[derive(Debug, Default, Clone, Copy, PartialEq, PartialOrd, Serialize, Deserialize)]
pub(crate) struct F106 {
    inner: TwoFloat,
}

impl F106 {
    pub fn to_md128(self) -> MD<128> {
        MD::<128>::from_f64(self.inner.hi()) + MD::<128>::from_f64(self.inner.lo())
    }
    pub fn to_f64(self) -> f64 {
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
    pub fn floor(&self) -> Self {
        self.inner.floor().into()
    }
    pub fn new_add(lhs: f64, rhs: f64) -> Self {
        TwoFloat::new_add(lhs, rhs).into()
    }
    pub fn new_sub(lhs: f64, rhs: f64) -> Self {
        TwoFloat::new_sub(lhs, rhs).into()
    }
    pub fn new_div(lhs: f64, rhs: f64) -> Self {
        TwoFloat::new_div(lhs, rhs).into()
    }

    /// 上位・下位の f64 に丸めて変換する
    fn from_md128(md: MD<128>) -> Self {
        // 上位 f64 はそのまま変換し、 下位 f64 は元の値から引き算して求める
        let hi = md.to_f64();
        let lo = (md - MD::<128>::from_f64(hi)).to_f64();
        TwoFloat::new_add(hi, lo).into()
    }

    /// 2^k を掛ける (結果が f64 の範囲外なら inf または 0)
    fn mul_pow2(self, k: i32) -> Self {
        // 2^k 自体が f64 で表せない場合があるので、2回に分けて掛ける
        let half = k / 2;
        let (s1, s2) = (2.0f64.powi(half), 2.0f64.powi(k - half));
        let hi = self.inner.hi() * s1 * s2;
        if !hi.is_finite() {
            return Self::from_f64(hi);
        }
        TwoFloat::new_add(hi, self.inner.lo() * s1 * s2).into()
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

        Ok(Self::from_md128(md))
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

/// 初等関数の計算核
///
/// twofloat v0.8.4 の初等関数は相対誤差が 1e-12 ~ 1e-20 程度しかなく、F106 の精度(約32桁)に届かない。
/// そのため、テーブル参照で引数を小さくしてから、Taylor 展開で計算する。
/// 展開の高次項は寄与が小さいので、f64 で計算しても精度に影響しない。
mod kernel {
    use super::*;

    /// exp のテーブルの分割数: 2^(j/64)
    const EXP_DIV: usize = 64;
    /// sin のテーブルの、1周あたりの分割数: sin(2πj/256)
    const SIN_DIV: usize = 256;
    /// n = x / (2π/256) が f64 の整数として正確に表せる範囲
    const SIN_COS_LIMIT: f64 = 1.0e13;

    static EXP_TABLE: Lazy<[TwoFloat; EXP_DIV]> = Lazy::new(|| {
        std::array::from_fn(|j| {
            let x = MD::<128>::ln_2() * MD::<128>::from(j) / MD::<128>::from(EXP_DIV);
            F106::from_md128(x.exp()).inner
        })
    });

    static SIN_TABLE: Lazy<[TwoFloat; SIN_DIV]> = Lazy::new(|| {
        const QUARTER: usize = SIN_DIV / 4;
        // 0, ±1 になる点で誤差が残らないように、第1象限の値を折り返して使う
        let quarter: [TwoFloat; QUARTER + 1] = std::array::from_fn(|j| match j {
            0 => TwoFloat::from(0.0),
            QUARTER => TwoFloat::from(1.0),
            _ => {
                let x = MD::<128>::tau() * MD::<128>::from(j) / MD::<128>::from(SIN_DIV);
                F106::from_md128(x.sin()).inner
            },
        });
        std::array::from_fn(|j| {
            let k = j % (SIN_DIV / 2);
            let v = if k <= QUARTER { quarter[k] } else { quarter[SIN_DIV / 2 - k] };
            if j < SIN_DIV / 2 { v } else { -v }
        })
    });

    /// 1/n! (n = 0..=7)
    static INV_FACT: Lazy<[TwoFloat; 8]> = Lazy::new(|| {
        let mut fact = 1.0;
        std::array::from_fn(|n| {
            fact *= n.max(1) as f64;
            TwoFloat::new_div(1.0, fact)
        })
    });

    /// 1/n! (n = 7..=13) の f64 近似値
    const INV_FACT_TAIL: [f64; 7] = [
        1.0 / 5040.0, 1.0 / 40320.0, 1.0 / 362880.0, 1.0 / 3628800.0,
        1.0 / 39916800.0, 1.0 / 479001600.0, 1.0 / 6227020800.0,
    ];

    /// x = (n/64) * ln2 + r となる n と、 exp(r) - 1 を求める. |r| <= ln2 / 128
    fn exp_reduced(x: TwoFloat) -> (i32, TwoFloat) {
        const DIV: f64 = EXP_DIV as f64;
        let n = (x.hi() * (DIV * std::f64::consts::LOG2_E)).round();
        let r = x - twofloat::consts::LN_2 * (n / DIV);

        let tail = INV_FACT_TAIL.iter().rev().fold(0.0, |acc, c| acc * r.hi() + c);
        let mut sum = INV_FACT[6] + r.hi() * tail;
        for c in INV_FACT[1..6].iter().rev() {
            sum = sum * r + c;
        }
        (n as i32, sum * r)
    }

    /// 2^(n/64) を、 2^(j/64) と 2の指数 k に分ける
    fn exp_table(n: i32) -> (TwoFloat, i32) {
        const DIV: i32 = EXP_DIV as i32;
        (EXP_TABLE[n.rem_euclid(DIV) as usize], n.div_euclid(DIV))
    }

    pub(super) fn exp(x: F106) -> F106 {
        let hi = x.inner.hi();
        // 範囲外と NaN は f64 の exp と同じ結果になる
        if !(-746.0..=710.0).contains(&hi) {
            return F106::from_f64(hi.exp());
        }
        let (n, em1) = exp_reduced(x.inner);
        let (t, k) = exp_table(n);
        F106::from(t + t * em1).mul_pow2(k)
    }

    /// ln(1 + x) を、x ~ 0 での桁落ちなしで計算する
    pub(super) fn ln_1p(x: F106) -> F106 {
        let hi = x.inner.hi();
        // NaN の場合もここで返す
        if hi == 0.0 || hi.is_nan() || hi.abs() > 0.5 {
            return if hi == 0.0 { x } else { ln(F106::one() + x) };
        }
        // f64 の近似値を、ニュートン法で1回補正する
        let y = F106::from_f64(hi.ln_1p());
        let em1 = exp_m1(y);
        y - (em1 - x) / (F106::one() + em1)
    }

    /// exp(x) - 1 を、x ~ 0 での桁落ちなしで計算する
    pub(super) fn exp_m1(x: F106) -> F106 {
        let hi = x.inner.hi();
        if !(-100.0..=709.0).contains(&hi) {
            // -100 以下では exp(x) が F106 の精度以下になる
            return if hi < 0.0 { -F106::one() } else { exp(x) };
        }
        let (n, em1) = exp_reduced(x.inner);
        if n == 0 {
            return em1.into();
        }
        let (t, k) = exp_table(n);
        let t = F106::from(t).mul_pow2(k).inner;
        F106::from((t - 1.0) + t * em1)
    }

    pub(super) fn ln(x: F106) -> F106 {
        // f64 の近似値 y から、 ln(x) = y + ln(x * exp(-y)) で補正する
        let y = x.inner.hi().ln();
        let e = exp(F106::from_f64(-y));
        if !y.is_finite() || !e.is_finite() {
            return F106::from_f64(y);
        }
        let d = x.inner * e.inner - 1.0;
        F106::from(d - 0.5 * d.hi() * d.hi() + y)
    }

    pub(super) fn sin_cos(x: F106) -> (F106, F106) {
        let x = x.inner;
        if x.hi().is_nan() || x.hi().abs() > SIN_COS_LIMIT {
            let (sin, cos) = x.sin_cos();
            return (sin.into(), cos.into());
        }

        // x = 2πn/256 + t, |t| <= π/256
        const DIV: f64 = SIN_DIV as f64;
        let n = (x.hi() * (DIV / std::f64::consts::TAU)).round();
        let t = x - twofloat::consts::TAU * (n / DIV);
        let j = (n as i64).rem_euclid(SIN_DIV as i64) as usize;
        let (sin_a, cos_a) = (SIN_TABLE[j], SIN_TABLE[(j + SIN_DIV / 4) % SIN_DIV]);

        let c = &INV_FACT_TAIL; // c[i] = 1/(i+7)!
        let t2 = t * t;
        let h = t2.hi();
        // sin(t) = t - t^3/3! + t^5/5! - ...
        let sum = h * (c[2] - h * (c[4] - h * c[6])) - INV_FACT[7];
        let sum = (sum * t2 + INV_FACT[5]) * t2 - INV_FACT[3];
        let sin_t = t + t * t2 * sum;
        // cos(t) - 1 = -t^2/2! + t^4/4! - ...
        let sum = h * (c[1] - h * (c[3] - h * c[5])) - INV_FACT[6];
        let cos_m1 = ((sum * t2 + INV_FACT[4]) * t2 - 0.5) * t2;

        (
            F106::from(sin_a + (sin_a * cos_m1 + cos_a * sin_t)),
            F106::from(cos_a + (cos_a * cos_m1 - sin_a * sin_t)),
        )
    }

    pub(super) fn sinh_cosh(x: F106) -> (F106, F106) {
        // e = exp(|x|) - 1, q = 1 - exp(-|x|) として
        // sinh(|x|) = (e + q) / 2, cosh(x) = 1 + (e - q) / 2
        let e = exp_m1(x.abs());
        if !e.is_finite() {
            return (if x.is_sign_negative() { -e } else { e }, e);
        }
        let q = e / (e + F106::one());
        let sinh = (e + q).inner * 0.5;
        let cosh = (e - q).inner * 0.5 + 1.0;
        (F106::from(if x.is_sign_negative() { -sinh } else { sinh }), cosh.into())
    }

    pub(super) fn atan2(y: F106, x: F106) -> F106 {
        // f64 の近似値 θ から、 sin(atan2(y, x) - θ) = (y cosθ - x sinθ) / r で補正する
        let theta = y.inner.hi().atan2(x.inner.hi());
        let r = y.inner.hi().hypot(x.inner.hi());
        if theta == 0.0 && y.is_zero() || r == 0.0 || !r.is_finite() {
            return F106::from_f64(theta);
        }
        let (sin, cos) = sin_cos(F106::from_f64(theta));
        let delta = (y * cos - x * sin).inner.hi() / r;
        TwoFloat::new_add(theta, delta).into()
    }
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
    const EPSILON: f64 = f64::EPSILON * f64::EPSILON;

    // Basic
    fn from_f64(v: f64) -> Self {
        Self { inner: TwoFloat::from_f64(v) }
    }
    fn to_f64(&self) -> f64 {
        F106::to_f64(*self)
    }
    fn is_sign_negative(&self) -> bool {
        F106::is_sign_negative(self)
    }

    fn fract(self) -> Self {
        Self::from(self.inner.fract())
    }

    fn trunc(self) -> Self {
        Self::from(self.inner.trunc())
    }

    // Trigonometric functions
    fn sin(self) -> Self {
        kernel::sin_cos(self).0
    }
    fn cos(self) -> Self {
        kernel::sin_cos(self).1
    }
    fn tan(self) -> Self {
        let (sin, cos) = kernel::sin_cos(self);
        sin / cos
    }
    fn asin(self) -> Self {
        self.atan2(((Self::one() - self) * (Self::one() + self)).sqrt())
    }
    fn acos(self) -> Self {
        ((Self::one() - self) * (Self::one() + self)).sqrt().atan2(self)
    }
    fn atan(self) -> Self {
        kernel::atan2(self, Self::one())
    }
    fn atan2(self, other: Self) -> Self {
        kernel::atan2(self, other)
    }
    fn sin_cos(self) -> (Self, Self) {
        kernel::sin_cos(self)
    }

    // Hyperbolic functions
    fn sinh(self) -> Self {
        kernel::sinh_cosh(self).0
    }
    fn cosh(self) -> Self {
        kernel::sinh_cosh(self).1
    }
    fn sinh_cosh(self) -> (Self, Self) {
        kernel::sinh_cosh(self)
    }
    /// tanh(|x|) = (1 - exp(-2|x|)) / (1 + exp(-2|x|))
    fn tanh(self) -> Self {
        // |x| > 40 では、1 との差が F106 の精度以下になる
        let result = if self.abs() > Self::from_f64(40.0) {
            Self::one()
        } else {
            let e = kernel::exp_m1(Self::from_f64(-2.0) * self.abs());
            -e / (e + Self::from_f64(2.0))
        };
        if self.is_sign_negative() { -result } else { result }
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
        // ln(x + √(x^2 - 1))
        (self + ((self - Self::one()) * (self + Self::one())).sqrt()).ln()
    }
    fn atanh(self) -> Self {
        // 0.5 * ln((1 + x)/(1 - x))
        Self::from_f64(0.5) * ((Self::one() + self) / (Self::one() - self)).ln()
    }

    // Exponential and Logarithmic
    fn exp(self) -> Self {
        kernel::exp(self)
    }
    fn exp_m1(self) -> Self {
        kernel::exp_m1(self)
    }
    fn ln(self) -> Self {
        kernel::ln(self)
    }
    fn ln_1p(self) -> Self {
        kernel::ln_1p(self)
    }
    fn log10(self) -> Self {
        self.ln() * Self::log10_e()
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

    #[test]
    fn exponential_functions() {
        for scale in [1e-12, 1e-3, 0.05, 1.0, 11.0] {
            for x in samples(scale) {
                let m = to_md(x);
                check("exp", x, x.exp(), m.clone().exp());
                check("exp_m1", x, x.exp_m1(), m.clone().exp_m1());
                if x.to_f64() > -1.0 {
                    check("ln_1p", x, x.ln_1p(), m.clone().ln_1p());
                }
                check("sinh", x, x.sinh(), m.clone().exp_m1() * (M::one() + (-m.clone()).exp()) / M::from(2));
                check("cosh", x, x.cosh(), m.clone().cosh());
                check("tanh", x, x.tanh(), {
                    let e = (m.clone() * M::from(2)).exp_m1();
                    e.clone() / (e + M::from(2))
                });
            }
        }
    }

    #[test]
    fn logarithm() {
        for scale in [1e-250, 1e-12, 1e-3, 1.0, 1e12, 1e250] {
            for x in samples(scale).map(|x| x.abs()) {
                check("ln", x, x.ln(), to_md(x).ln());
            }
        }
    }

    #[test]
    fn trigonometric_functions() {
        for scale in [1e-12, 1e-3, 0.05, 1.0, 1e3] {
            for x in samples(scale) {
                let m = to_md(x);
                let (sin, cos) = x.sin_cos();
                // x 自体の丸め誤差が |x| に比例するので、絶対誤差で比較する
                let tolerance = EPSILON * x.to_f64().abs().max(1.0);
                assert!((to_md(sin) - m.clone().sin()).abs().to_f64() < tolerance, "sin({:e})", x.to_f64());
                assert!((to_md(cos) - m.cos()).abs().to_f64() < tolerance, "cos({:e})", x.to_f64());
            }
        }
        for j in -4i32..=4 {
            let (sin, cos) = (F106::frac_pi_2() * F106::from_f64(j as f64)).sin_cos();
            let expected = [(0.0, 1.0), (1.0, 0.0), (0.0, -1.0), (-1.0, 0.0)][j.rem_euclid(4) as usize];
            assert!((sin.to_f64() - expected.0).abs() < 1e-31 && (cos.to_f64() - expected.1).abs() < 1e-31);
        }
    }

    #[test]
    fn inverse_trigonometric_functions() {
        for scale in [1e-9, 1e-2, 1.0, 1e9] {
            for x in samples(scale) {
                check("atan", x, x.atan(), to_md(x).atan());
                for y in [-3.1, 0.7, 1e5] {
                    let y = F106::from_f64(y);
                    check("atan2", x, y.atan2(x), to_md(y).atan2(to_md(x)));
                }
            }
        }
        for x in samples(0.049) {
            check("asin", x, x.asin(), to_md(x).asin());
            check("acos", x, x.acos(), to_md(x).acos());
        }
    }

    #[test]
    fn atan2_on_axes() {
        for (y, x) in [(0.0, 1.0), (0.0, -1.0), (-0.0, -1.0), (1.0, 0.0), (-1.0, 0.0), (0.0, 0.0),
                       (f64::INFINITY, 1.0), (1.0, f64::NEG_INFINITY)] {
            let actual = F106::from_f64(y).atan2(F106::from_f64(x));
            assert_eq!(actual.to_f64(), y.atan2(x), "atan2({y}, {x})");
        }
        assert_eq!(F106::from_f64(0.0).atan2(F106::from_f64(-1.0)), F106::pi());
        assert!(F106::from_f64(f64::NAN).atan2(F106::one()).to_f64().is_nan());
    }

    #[test]
    fn special_values_match_f64() {
        let same = |name: &str, x: f64, a: F106, b: f64| {
            assert!(a.inner.hi() == b || a.inner.hi().is_nan() && b.is_nan(), "{name}({x}): {} != {b}", a.inner.hi());
        };
        for x in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN, 0.0, 1e4, -1e4] {
            let v = F106::from_f64(x);
            same("exp", x, v.exp(), x.exp());
            same("exp_m1", x, v.exp_m1(), x.exp_m1());
            same("ln", x, v.ln(), x.ln());
            same("sinh", x, v.sinh(), x.sinh());
            same("cosh", x, v.cosh(), x.cosh());
            same("tanh", x, v.tanh(), x.tanh());
            same("1/x", x, F106::one() / v, 1.0 / x);
        }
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

    /// 打ち消し合いやオーバーフローが起きやすい引数でも、複素関数が正しいこと
    #[test]
    fn complex_functions_at_difficult_arguments() {
        let c = |re: f64, im: f64| Complex::new(F106::from_f64(re), F106::from_f64(im));
        let close = |a: Complex<F106>, b: Complex<F106>, name: &str| {
            let error = (ComplexMath::abs(a - b).re / ComplexMath::abs(b).re).to_f64();
            assert!(error < 1e-28, "{name}: {a:?} != {b:?}");
        };
        for z in [c(3.0, 1e6), c(3.0, -1e6), c(-1e6, 2.0), c(1e6, 2.0), c(0.3, 0.4),
                  c(-1e6, 0.0), c(1e6, 0.0), c(0.0, -1e6), c(0.0, 1e6)] {
            close(ComplexMath::sinh(ComplexMath::asinh(z)), z, "asinh");
            close(ComplexMath::sin(ComplexMath::asin(z)), z, "asin");
            close(ComplexMath::cos(ComplexMath::acos(z)), z, "acos");
        }
        close(ComplexMath::tanh(c(1e3, 1.0)), c(1.0, 0.0), "tanh");
        close(ComplexMath::tanh(c(-1e3, 1.0)), c(-1.0, 0.0), "tanh");
        close(ComplexMath::tan(c(1.0, 1e3)), c(0.0, 1.0), "tan");
        let z = c(0.7, -0.4);
        close(ComplexMath::tan(z), ComplexMath::sin(z) / ComplexMath::cos(z), "tan");
        close(ComplexMath::tanh(z), ComplexMath::sinh(z) / ComplexMath::cosh(z), "tanh");

        assert_eq!(ComplexMath::powc(Complex::zero(), c(2.5, 0.0)), Complex::zero());
        assert_eq!(ComplexMath::powc(z, Complex::zero()), Complex::one());
    }
}
