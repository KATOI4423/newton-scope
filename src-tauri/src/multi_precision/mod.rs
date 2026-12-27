//! mod.rs
//!
//! 多倍長浮動小数点をformulacで使用可能にするためのラッパー関数群

use formulac::core::{
    ComplexNum,
    Real,
};
use num_complex::Complex;
use num_traits::{
    Num,
    One,
    Zero,
};

pub(crate) mod big_float;
mod complex;
pub(crate) mod dashu;
pub(crate) mod twofloat;

pub(crate) type MD<const N: usize> = dashu::MD<N>;
pub(crate) type F106 = twofloat::F106;
pub(crate) type F256 = big_float::BigFloat<4>;
pub(crate) type F512 = big_float::BigFloat<8>;
pub(crate) use complex::WrappedComplex;
pub(crate) use twofloat::ComplexF106;

/// 実数の初等関数
///
/// formulac v0.10.0 で `formulac::core::Real` から削除された演算を定義する。
#[allow(dead_code, reason = "実数の初等関数一式を定義しており、数式側で未使用の関数もある")]
pub(crate) trait RealMath: Real + Num + std::ops::Neg<Output = Self>
    + Clone
    + std::fmt::Debug
{
    /// The difference between 1 and the next larger value.
    const EPSILON: f64;

    /// Whether the type can represent values beyond the range of [`f64`].
    const EXCEEDS_F64_RANGE: bool = false;

    // Basic
    /// Creates a value from an [`f64`].
    fn from_f64(v: f64) -> Self;

    /// Returns the nearest [`f64`].
    fn to_f64(&self) -> f64;

    /// Returns the fractional part of the value.
    fn fract(self) -> Self;

    /// Returns the value with its fractional part removed.
    fn trunc(self) -> Self;

    /// Returns whether the sign is negative. `-0.0` is negative if the type has it.
    fn is_sign_negative(&self) -> bool;

    // Trigonometric functions
    /// Returns the sine of the value.
    fn sin(self) -> Self;

    /// Returns the cosine of the value.
    fn cos(self) -> Self;

    /// Returns the tangent of the value.
    fn tan(self) -> Self;

    /// Returns the inverse sine of the value.
    fn asin(self) -> Self;

    /// Returns the inverse cosine of the value.
    fn acos(self) -> Self;

    /// Returns the inverse tangent of the value.
    fn atan(self) -> Self;

    /// Returns the four-quadrant inverse tangent of `self / other`.
    fn atan2(self, other: Self) -> Self;

    /// Returns the sine and cosine of the value as `(sin, cos)`.
    fn sin_cos(self) -> (Self, Self);

    // Hyperbolic functions
    /// Returns the hyperbolic sine of the value.
    fn sinh(self) -> Self;

    /// Returns the hyperbolic cosine of the value.
    fn cosh(self) -> Self;

    /// Returns the hyperbolic sine and cosine of the value as `(sinh, cosh)`.
    fn sinh_cosh(self) -> (Self, Self) {
        (self.clone().sinh(), self.cosh())
    }

    /// Returns the hyperbolic tangent of the value.
    fn tanh(self) -> Self;

    /// Returns the inverse hyperbolic sine of the value.
    fn asinh(self) -> Self;

    /// Returns the inverse hyperbolic cosine of the value.
    fn acosh(self) -> Self;

    /// Returns the inverse hyperbolic tangent of the value.
    fn atanh(self) -> Self;

    // Exponential and Logarithmic
    /// Returns the exponential function of the value.
    fn exp(self) -> Self;

    /// Returns `exp(self) - 1`, accurate also near zero.
    fn exp_m1(self) -> Self;

    /// Returns the natural logarithm of the value.
    fn ln(self) -> Self;

    /// Returns `ln(1 + self)`, accurate also near zero.
    fn ln_1p(self) -> Self;

    /// Returns the base-10 logarithm of the value.
    fn log10(self) -> Self;

    // Others
    /// Returns the square root of the value.
    fn sqrt(self) -> Self;

    /// Returns the absolute value of the value.
    fn abs(self) -> Self;

    /// Returns the Euclidean norm of the pair `(self, other)`.
    fn hypot(self, other: Self) -> Self;

    // Power
    /// Raises the value to a real-valued power.
    fn pow(self, rhs: Self) -> Self;

    /// Raises the value to an integer power.
    fn powi(self, n: i32) -> Self;
}

impl RealMath for f64 {
    const EPSILON: f64 = f64::EPSILON;

    fn from_f64(v: f64) -> Self { v }
    fn to_f64(&self) -> f64 { *self }
    fn fract(self) -> Self { self.fract() }
    fn trunc(self) -> Self { self.trunc() }
    fn is_sign_negative(&self) -> bool { f64::is_sign_negative(*self) }

    fn sin(self) -> Self { self.sin() }
    fn cos(self) -> Self { self.cos() }
    fn tan(self) -> Self { self.tan() }
    fn asin(self) -> Self { self.asin() }
    fn acos(self) -> Self { self.acos() }
    fn atan(self) -> Self { self.atan() }
    fn atan2(self, other: Self) -> Self { self.atan2(other) }
    fn sin_cos(self) -> (Self, Self) { self.sin_cos() }

    fn sinh(self) -> Self { self.sinh() }
    fn cosh(self) -> Self { self.cosh() }
    fn tanh(self) -> Self { self.tanh() }
    fn asinh(self) -> Self { self.asinh() }
    fn acosh(self) -> Self { self.acosh() }
    fn atanh(self) -> Self { self.atanh() }

    fn exp(self) -> Self { self.exp() }
    fn exp_m1(self) -> Self { self.exp_m1() }
    fn ln(self) -> Self { self.ln() }
    fn ln_1p(self) -> Self { self.ln_1p() }
    fn log10(self) -> Self { self.log10() }

    fn sqrt(self) -> Self { self.sqrt() }
    fn abs(self) -> Self { self.abs() }
    fn hypot(self, other: Self) -> Self { self.hypot(other) }

    fn pow(self, rhs: Self) -> Self { self.powf(rhs) }
    fn powi(self, n: i32) -> Self { self.powi(n) }
}

/// フラクタルの計算に使う複素数型
///
/// 計算に必要な境界をまとめたもので、条件を満たす型には自動で実装される
pub(crate) trait CalcComplex:
    ComplexNum<Real: RealMath + Send + Sync> + std::ops::Div<Output = Self> + Send + Sync + 'static
{
    fn from_c64(z: Complex<f64>) -> Self {
        Self::from_parts(Self::Real::from_f64(z.re), Self::Real::from_f64(z.im))
    }

    fn to_c64(&self) -> Complex<f64> {
        Complex::new(self.re().to_f64(), self.im().to_f64())
    }
}

impl<C> CalcComplex for C
where
    C: ComplexNum<Real: RealMath + Send + Sync> + std::ops::Div<Output = C> + Send + Sync + 'static,
{}

/// 複素数の初等関数
///
/// formulac v0.10.0 で廃止された `formulac::core::ComplexMath` を移植したもの。
/// `Complex<T>` には外部クレートの `ComplexNum` を実装できない（orphan rule）ため、
/// 各型の newtype に対する `ComplexNum` の実装から、このトレイトの関数を呼び出す。
pub(crate) trait ComplexMath {
    // Trigonometric functions
    /// Returns the complex sine.
    fn sin(self) -> Self;
    /// Returns the complex cosine.
    fn cos(self) -> Self;
    /// Returns the sine and cosine of the value as `(sin, cos)`.
    fn sin_cos(self) -> (Self, Self) where Self: Sized + Clone {
        (self.clone().sin(), self.cos())
    }
    /// Returns the complex tangent.
    fn tan(self) -> Self;
    /// Returns the complex inverse sine.
    fn asin(self) -> Self;
    /// Returns the complex inverse cosine.
    fn acos(self) -> Self;
    /// Returns the complex inverse tangent.
    fn atan(self) -> Self;

    // Hyperbolic functions
    /// Returns the complex hyperbolic sine.
    fn sinh(self) -> Self;

    /// Returns the hyperbolic cosine of the value.
    fn cosh(self) -> Self;

    /// Returns the hyperbolic tangent of the value.
    fn tanh(self) -> Self;

    /// Returns the inverse hyperbolic sine of the value.
    fn asinh(self) -> Self;

    /// Returns the inverse hyperbolic cosine of the value.
    fn acosh(self) -> Self;

    /// Returns the inverse hyperbolic tangent of the value.
    fn atanh(self) -> Self;

    // Exponential and Logarithmic
    /// Returns the exponential function of the value.
    fn exp(self) -> Self;

    /// Returns the natural logarithm of the value.
    fn ln(self) -> Self;

    /// Returns the base-10 logarithm of the value.
    fn log10(self) -> Self;

    // Others
    /// Returns the square root of the value.
    fn sqrt(self) -> Self;
    /// Returns the magnitude as a real complex value.
    fn abs(self) -> Self;
    /// Returns the complex conjugate.
    fn conj(self) -> Self;

    // Power
    /// Raises the complex value to a complex power.
    fn powc(self, rhs: Self) -> Self;
    /// Raises the complex value to an integer power.
    fn powi(self, n: i32) -> Self;
}

/// Raises `base` to a positive integer power by squaring, without redundant clones.
fn powu<T: RealMath>(mut base: Complex<T>, mut exp: u32) -> Complex<T> {
    debug_assert!(exp > 0);
    // Skip the low zero bits so that `result` never starts from 1.
    while exp & 1 == 0 {
        base = base.clone() * base;
        exp >>= 1;
    }
    if exp == 1 {
        return base;
    }
    let mut result = base.clone();
    exp >>= 1;
    loop {
        base = base.clone() * base;
        if exp & 1 == 1 {
            if exp == 1 {
                return result * base; // Last multiplication: no clone needed.
            }
            result = result * base.clone();
        }
        exp >>= 1;
    }
}


impl<T: RealMath> ComplexMath for Complex<T> {
    fn sin(self) -> Self
    {
        // sin(a + bi) = sin(a) cosh(b) + i cos(a) sinh(b)
        let (a, b) = (self.re, self.im);
        let (sin_a, cos_a) = a.sin_cos();
        let (sinh_b, cosh_b) = b.sinh_cosh();
        Self {
            re: sin_a * cosh_b,
            im: cos_a * sinh_b,
        }
    }

    fn cos(self) -> Self
    {
        // cos(a + bi) = cos(a) cosh(b) - i sin(a) sinh(b)
        let (a, b) = (self.re, self.im);
        let (sin_a, cos_a) = a.sin_cos();
        let (sinh_b, cosh_b) = b.sinh_cosh();
        Self {
            re: cos_a * cosh_b,
            im: -(sin_a * sinh_b),
        }
    }

    fn tan(self) -> Self {
        // tan(z) = -i tanh(iz)
        let w = Complex::new(-self.im, self.re).tanh();
        Complex::new(w.im, -w.re)
    }

    fn asin(self) -> Self {
        // Im(z) > 0 と負の実軸上では、 iz と sqrt(1 - z^2) が打ち消し合うので、 asin(z) = -asin(-z) を使う
        if self.im > T::zero() || (self.im.is_zero() && self.re < T::zero()) {
            return -((-self).asin());
        }

        // asin(z) = -i ln(iz + sqrt(1 - z^2))
        let z = self;
        let z2 = z.clone() * z.clone(); // z^2
        let iz = Complex::new(-z.im, z.re);
        let one = Complex::new(T::one(), T::zero());
        let w = (iz + (one - z2).sqrt()).ln();

        Complex::new(w.im, -w.re)
    }

    fn acos(self) -> Self {
        // acos(z) = π/2 - asin(z)
        let asin = self.asin();
        Complex::new(T::frac_pi_2() - asin.re, -asin.im)
    }

    fn atan(self) -> Self {
        // atan(z) = (i/2) ln((1 - iz)/(1 + iz))
        let i = Complex::new(T::zero(), T::one());
        let one = Complex::new(T::one(), T::zero());

        let iz = i * self;

        let num = one.clone() - iz.clone();
        let den = one + iz;

        let half_i = Complex::new(T::zero(), T::one() * T::from_f64(0.5));

        half_i * (num / den).ln()
    }

    fn sinh(self) -> Self {
        // sinh(z) = (exp(z) - exp(-z)) / 2 = sinh(x) cos(y) + i cosh(x) sin(y)
        let (x, y) = (self.re, self.im);
        let (sin_y, cos_y) = y.sin_cos();
        let (sinh_x, cosh_x) = x.sinh_cosh();
        Self {
            re: sinh_x * cos_y,
            im: cosh_x * sin_y,
        }
    }

    fn cosh(self) -> Self {
        // cosh(z) = (exp(z) + exp(-z)) / 2 = cosh(x) cos(y) + i sinh(x) sin(y)
        let (x, y) = (self.re, self.im);
        let (sin_y, cos_y) = y.sin_cos();
        let (sinh_x, cosh_x) = x.sinh_cosh();
        Self {
            re: cosh_x * cos_y,
            im: sinh_x * sin_y,
        }
    }

    fn tanh(self) -> Self {
        // d = 1 - exp(-2|x|), t = exp(-2|x|) として、オーバーフローと桁落ちを避ける
        // tanh(x + iy) = { sign(x) d (1 + t) + 4i t sin(y) cos(y) } / { d^2 + 4t cos^2(y) }
        let (x, y) = (self.re, self.im);
        let is_negative = x < T::zero();
        let d = -(T::from_f64(-2.0) * x.abs()).exp_m1();
        let t = T::one() - d.clone();
        let t4 = T::from_f64(4.0) * t.clone();
        let (sin_y, cos_y) = y.sin_cos();

        let denom = d.clone() * d.clone() + t4.clone() * cos_y.clone() * cos_y.clone();
        let re = d * (T::one() + t) / denom.clone();
        Complex::new(
            if is_negative { -re } else { re },
            t4 * sin_y * cos_y / denom,
        )
    }

    fn asinh(self) -> Self {
        // Re(z) < 0 と負の虚軸上では、 z と sqrt(z^2 + 1) が打ち消し合うので、 asinh(z) = -asinh(-z) を使う
        if self.re < T::zero() || (self.re.is_zero() && self.im < T::zero()) {
            return -((-self).asinh());
        }

        // asinh(z) = ln(z + sqrt(z^2 + 1))
        let one = Complex::new(T::one(), T::zero());
        (self.clone() + (self.clone() * self + one).sqrt()).ln()
    }

    fn acosh(self) -> Self {
        // acosh(z) = ln(z + sqrt(z-1) * sqrt(z+1))
        let one = Complex::new(T::one(), T::zero());
        (self.clone() + (self.clone() - one.clone()).sqrt() * (self + one).sqrt()).ln()
    }

    fn atanh(self) -> Self {
        // atanh(z) = (1/2) ln((1+z)/(1-z))
        let one = Complex::new(T::one(), T::zero());

        ((one.clone() + self.clone()) / (one - self)).ln() * T::from_f64(0.5)
    }

    fn sin_cos(self) -> (Self, Self) {
        // Compute all shared real and hyperbolic terms only once.
        // sin(a + bi) = sin(a) cosh(b) + i cos(a) sinh(b)
        // cos(a + bi) = cos(a) cosh(b) - i sin(a) sinh(b)
        let (a, b) = (self.re, self.im);
        let (sin_a, cos_a) = a.sin_cos();
        let (sinh_b, cosh_b) = b.sinh_cosh();

        let sin = Self {
            re: sin_a.clone() * cosh_b.clone(),
            im: cos_a.clone() * sinh_b.clone(),
        };
        let cos = Self {
            re: cos_a * cosh_b,
            im: -sin_a * sinh_b,
        };

        (sin, cos)
    }

    fn exp(self) -> Self
    {
        // exp(a + bi) = exp(a) * (cos(b) + i sin(b))
        let re = self.re;
        let im = self.im;

        let exp = re.exp();
        let (sin, cos) = im.sin_cos();

        Self {
            re: exp.clone() * cos,
            im: exp * sin,
        }
    }

    fn ln(self) -> Self
    {
        // ln(z) = ln|z| + i arg(z)
        let r = self.re.clone().hypot(self.im.clone());
        let theta = self.im.atan2(self.re);

        Self {
            re: r.ln(),
            im: theta,
        }
    }

    fn log10(self) -> Self
    {
        // log10(z) = ln(z) * log10(e)
        self.ln() * T::log10_e()
    }

    fn sqrt(self) -> Self {
        if self.im.is_zero() {
            if self.re > T::zero() {
                return Complex::new(self.re.sqrt(), T::zero());
            } else if self.re < T::zero() {
                return Complex::new(T::zero(), self.re.abs().sqrt());
            } else {
                return Complex::zero();
            }
        }

        //  ________   _____________               _____________
        // √ a + bi = √ (r + a) / 2   + i sign(b) √ (r - a) / 2
        let r = self.re.clone().hypot(self.im.clone());
        let half = T::from_f64(0.5);

        let (re, im) = if self.re > T::zero() {
            let u = ((r + self.re) * half.clone()).sqrt();
            (u.clone(), self.im * half / u)
        } else {
            let v = ((r - self.re) * half.clone()).sqrt();
            let v = if self.im >= T::zero() { v } else { -v };
            (self.im * half / v.clone(), v)
        };

        Complex::new(re, im)
    }

    fn abs(self) -> Self { Complex::new(self.re.hypot(self.im), T::zero()) }

    fn conj(self) -> Self { Complex::new(self.re, -self.im) }

    fn powc(self, rhs: Self) -> Self
    {
        if rhs.is_zero() {
            return Complex::one();
        }
        if self.is_zero() && rhs.re > T::zero() {
            // ln(0) が発散するので、極限値を返す
            return Complex::zero();
        }

        // z ^ w = exp(ln(z) * w)
        (rhs * self.ln()).exp()
    }

    fn powi(self, n: i32) -> Self {
        match n {
            0 => Complex::new(T::one(), T::zero()),
            1 => self,
            -1 => self.inv(),
            _ if n > 0 => powu(self, n as u32),
            _ => powu(self.inv(), n.unsigned_abs()), // Also correct for i32::MIN.
        }
    }
}
