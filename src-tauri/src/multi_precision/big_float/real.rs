//! real.rs
//!
//! BigFloat を数式の計算に使うための、トレイトの実装

use formulac::core::Real;
use num_traits::{
    One,
    Zero,
};

use super::{
    consts,
    kernel,
    BigFloat,
    Class,
};
use crate::multi_precision::RealMath;

impl<const N: usize> Real for BigFloat<N> {
    fn from_i32(v: i32) -> Self { Self::from_f64(v.into()) }
    fn to_i32(&self) -> i32 {
        // f64 からの変換は、範囲外なら端の値、NaN なら 0 になる. 無限大も 0 にする必要がある
        if self.class == Class::Infinite { 0 } else { self.trunc().to_f64() as i32 }
    }
    fn is_i32_compatible(&self) -> bool {
        *self == Self::from_i32(self.to_i32())
    }

    fn e() -> Self { consts::E.get() }
    fn frac_1_pi() -> Self { Self::one() / Self::pi() }
    fn frac_1_sqrt_2() -> Self { Self::sqrt_2().mul_pow2(-1) }
    fn frac_2_pi() -> Self { Self::frac_1_pi().mul_pow2(1) }
    fn frac_2_sqrt_pi() -> Self { Self::pow2(1) / Self::pi().sqrt() }
    fn frac_pi_2() -> Self { Self::pi().mul_pow2(-1) }
    fn frac_pi_3() -> Self { Self::pi() / Self::from_f64(3.0) }
    fn frac_pi_4() -> Self { Self::pi().mul_pow2(-2) }
    fn frac_pi_6() -> Self { Self::pi() / Self::from_f64(6.0) }
    fn frac_pi_8() -> Self { Self::pi().mul_pow2(-3) }
    fn ln_2() -> Self { consts::LN_2.get() }
    fn ln_10() -> Self { consts::LN_10.get() }
    fn log2_10() -> Self { Self::ln_10() / Self::ln_2() }
    fn log2_e() -> Self { Self::one() / Self::ln_2() }
    fn log10_2() -> Self { Self::ln_2() / Self::ln_10() }
    fn log10_e() -> Self { Self::one() / Self::ln_10() }
    fn pi() -> Self { consts::PI.get() }
    fn sqrt_2() -> Self { consts::SQRT_2.get() }
    fn tau() -> Self { Self::pi().mul_pow2(1) }
}

impl<const N: usize> RealMath for BigFloat<N> {
    const EPSILON: f64 = {
        let (mut epsilon, mut bits) = (1.0, 1);
        while bits < Self::BITS {
            epsilon /= 2.0;
            bits += 1;
        }
        epsilon
    };

    const EXCEEDS_F64_RANGE: bool = true;

    fn from_f64(v: f64) -> Self { Self::from_f64(v) }
    fn to_f64(&self) -> f64 { Self::to_f64(*self) }
    fn fract(self) -> Self { self - self.trunc() }
    fn trunc(self) -> Self { Self::trunc(self) }
    fn is_sign_negative(&self) -> bool { self.is_negative }

    fn sin(self) -> Self { kernel::sin_cos(self).0 }
    fn cos(self) -> Self { kernel::sin_cos(self).1 }
    fn tan(self) -> Self {
        let (sin, cos) = kernel::sin_cos(self);
        sin / cos
    }
    fn asin(self) -> Self {
        kernel::atan2(self, ((Self::one() - self) * (Self::one() + self)).sqrt())
    }
    fn acos(self) -> Self {
        kernel::atan2(((Self::one() - self) * (Self::one() + self)).sqrt(), self)
    }
    fn atan(self) -> Self { kernel::atan2(self, Self::one()) }
    fn atan2(self, other: Self) -> Self { kernel::atan2(self, other) }
    fn sin_cos(self) -> (Self, Self) { kernel::sin_cos(self) }

    fn sinh(self) -> Self { self.sinh_cosh().0 }
    fn cosh(self) -> Self { self.sinh_cosh().1 }
    fn sinh_cosh(self) -> (Self, Self) {
        if self.is_zero() {
            return (self, Self::one());
        }
        let x = self.abs();
        let em1 = kernel::exp_m1(x);
        if em1.class == Class::Infinite {
            return (Self { is_negative: self.is_negative, ..em1 }, em1);
        }
        // exp(-x) = 1 - em1 / (em1 + 1)
        let ratio = em1 / (em1 + Self::one());
        let sinh = (em1 + ratio).mul_pow2(-1);
        let cosh = Self::one() + (em1 - ratio).mul_pow2(-1);
        (if self.is_negative { -sinh } else { sinh }, cosh)
    }
    fn tanh(self) -> Self {
        if self.is_zero() {
            return self;
        }
        let em1 = kernel::exp_m1(self.abs().mul_pow2(1));
        let tanh = if em1.class == Class::Infinite { Self::one() } else { em1 / (em1 + Self::pow2(1)) };
        if self.is_negative { -tanh } else { tanh }
    }
    fn asinh(self) -> Self {
        if self.class != Class::Finite {
            return self;
        }
        // asinh(x) = ln(1 + x + x^2 / (1 + √(1 + x^2)))
        let x = self.abs();
        let x2 = x * x;
        let asinh = kernel::ln_1p(x + x2 / (Self::one() + (Self::one() + x2).sqrt()));
        if self.is_negative { -asinh } else { asinh }
    }
    fn acosh(self) -> Self {
        // acosh(1 + d) = ln(1 + d + √(d (d + 2)))
        let d = self - Self::one();
        kernel::ln_1p(d + (d * (d + Self::pow2(1))).sqrt())
    }
    fn atanh(self) -> Self {
        // atanh(x) = ln(1 + 2x / (1 - x)) / 2
        let x = self.abs();
        let atanh = kernel::ln_1p(x.mul_pow2(1) / (Self::one() - x)).mul_pow2(-1);
        if self.is_negative { -atanh } else { atanh }
    }

    fn exp(self) -> Self { kernel::exp(self) }
    fn exp_m1(self) -> Self { kernel::exp_m1(self) }
    fn ln(self) -> Self { kernel::ln(self) }
    fn ln_1p(self) -> Self { kernel::ln_1p(self) }
    fn log10(self) -> Self { kernel::ln(self) / Self::ln_10() }

    fn sqrt(self) -> Self { Self::sqrt(self) }
    fn abs(self) -> Self { Self { is_negative: false, ..self } }
    fn hypot(self, other: Self) -> Self {
        if self.class == Class::Infinite || other.class == Class::Infinite {
            return Self::INFINITY;
        }
        // 指数の範囲が広いので、2乗しても桁あふれしない
        (self * self + other * other).sqrt()
    }

    fn pow(self, rhs: Self) -> Self {
        if rhs.is_i32_compatible() {
            return self.powi(rhs.to_i32());
        }
        if self.is_zero() {
            return if rhs.is_negative { Self::INFINITY } else { Self::ZERO };
        }
        (rhs * self.ln()).exp()
    }
    fn powi(self, n: i32) -> Self {
        let mut result = Self::one();
        let mut base = self;
        let mut exp = n.unsigned_abs();
        while exp > 0 {
            if exp & 1 == 1 {
                result *= base;
            }
            base *= base;
            exp >>= 1;
        }
        if n < 0 { Self::one() / result } else { result }
    }
}
