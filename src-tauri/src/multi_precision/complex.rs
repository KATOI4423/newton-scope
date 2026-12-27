//! complex.rs
//!
//! formulac で使用する複素数型

use formulac::core::ComplexNum;
use num_complex::Complex;
use num_traits::{
    One,
    Zero,
};
use std::ops::{
    Add,
    Div,
    Mul,
    Neg,
    Sub,
};

use crate::multi_precision::{
    ComplexMath,
    RealMath,
};

/// 実数型 T の複素数
///
/// `Complex<T>` には `ComplexNum` を直接実装できない（orphan rule）ため、newtype にする。
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct WrappedComplex<T>(pub(crate) Complex<T>);

impl<T: RealMath> From<Complex<T>> for WrappedComplex<T> {
    fn from(value: Complex<T>) -> Self {
        Self(value)
    }
}

impl<T: RealMath> From<T> for WrappedComplex<T> {
    fn from(value: T) -> Self {
        Self(Complex::from(value))
    }
}

impl<T: RealMath> Neg for WrappedComplex<T> {
    type Output = Self;
    fn neg(self) -> Self::Output {
        Self(-self.0)
    }
}

impl<T: RealMath> Add for WrappedComplex<T> {
    type Output = Self;
    fn add(self, rhs: Self) -> Self::Output {
        Self(self.0 + rhs.0)
    }
}

impl<T: RealMath> Sub for WrappedComplex<T> {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self::Output {
        Self(self.0 - rhs.0)
    }
}

impl<T: RealMath> Mul for WrappedComplex<T> {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self::Output {
        Self(self.0 * rhs.0)
    }
}

impl<T: RealMath> Div for WrappedComplex<T> {
    type Output = Self;
    fn div(self, rhs: Self) -> Self::Output {
        Self(self.0 / rhs.0)
    }
}

impl<T: RealMath> Zero for WrappedComplex<T> {
    fn is_zero(&self) -> bool {
        self.0.is_zero()
    }
    fn zero() -> Self {
        Self(Complex::zero())
    }
}

impl<T: RealMath> One for WrappedComplex<T> {
    fn one() -> Self {
        Self(Complex::one())
    }
}

impl<T: RealMath> ComplexNum for WrappedComplex<T> {
    type Real = T;

    // Basic
    fn re(&self) -> Self::Real { self.0.re.clone() }
    fn im(&self) -> Self::Real { self.0.im.clone() }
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
