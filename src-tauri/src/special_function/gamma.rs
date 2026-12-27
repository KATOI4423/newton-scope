//! gamma.rs
//!
//! 複素数引数のGamma関数
//! 参考： shikino, https://slpr.sakura.ne.jp/qp/

use bitflags::bitflags;
use formulac::core::Real;
use num_complex::Complex;
use num_traits::{
    One,
    ToPrimitive,
    Zero,
};
use once_cell::sync::Lazy;
use crate::multi_precision::{
    ComplexF106,
    ComplexMath,
    F106,
    RealMath,
};

pub(crate) trait Gamma {
    fn gamma(&self) -> Self;
    fn gamma_by_taylor_expansion(&self) -> Self;
    fn gamma_by_stirling_series(&self) -> Self;
}


impl Gamma for Complex<f64> {
    fn gamma(&self) -> Self {
        let z = if self.re.is_sign_negative() { Self::ONE - self } else { *self };
        const THRESHOLD_FOR_TAYLOR_EXPANSION_OF_INV_GAMMA: f64 = 1.45;
        // 実部が大きい場合は、漸化式の反復回数が膨大になる(2^53 以上では終了しない)ので、Stirling 級数を使う
        const MAX_RE_FOR_RECURRENCE: f64 = 9.0;
        let result = if self.im.abs() < THRESHOLD_FOR_TAYLOR_EXPANSION_OF_INV_GAMMA && z.re < MAX_RE_FOR_RECURRENCE {
            // w = z - floor(Re(z)) としてシフトするので、虚部の大きさだけを見る
            z.gamma_by_taylor_expansion()
        } else {
            z.gamma_by_stirling_series()
        };

        if self.re.is_sign_negative() {
            const PI: f64 = std::f64::consts::PI;
            PI / (result * (PI * z).sin())
        } else {
            result
        }
    }

    fn gamma_by_taylor_expansion(&self) -> Self {
        const COEF: [f64; 30] = [
             1.0E0,                     0.57721566490153286E0,         -0.65587807152025388E0,
            -0.42002635034095236E-1,    0.16653861138229149E0,         -0.42197734555544337E-1,
            -0.96219715278769736E-2,    0.72189432466630995E-2,        -0.11651675918590651E-2,
            -0.21524167411495097E-3,    0.12805028238811619E-3,        -0.20134854780788239E-4,
            -0.12504934821426707E-5,    0.11330272319816959E-5,        -0.20563384169776071E-6,
             0.61160951044814158E-8,    0.50020076444692229E-8,        -0.11812745704870201E-8,
             0.10434267116911005E-9,    0.77822634399050713E-11,       -0.36968056186422057E-11,
             0.51003702874544760E-12,  -0.20583260535665068E-13,       -0.53481225394230180E-14,
             0.12267786282382608E-14,  -0.11812593016974588E-15,        0.11866922547516003E-17,
             0.14123806553180318E-17,  -0.22987456844353702E-18,        0.17144063219273374E-19,
        ];

        let n = self.re.floor(); // この関数が呼ばれる段階で、Re(z)は正となっている
        let w = self - n;
        // Γ(z) = (z-1)(z-2)...(z-n) Γ(w), 1/Γ(w) = w * r(w)
        // z-n = w なので、n >= 1 の場合は約分して、zが整数(w = 0)のときの 0/0 を避ける
        let mut s = Self::ONE;
        let mut k = 1.0;
        while k < n {
            s *= self - k;
            k += 1.0;
        }

        // 経験則により展開に必要な項数を求める
        let iter_max = if let Some(m) = (11.3 * w.norm() + 13.0).to_usize() {
            std::cmp::min(COEF.len(), m)
        } else {
            COEF.len()
        };
        let mut r = Self::zero();
        for coef in COEF[..iter_max].iter().rev() {
            r = r * w + coef;
        }

        if n >= 1.0 { s / r } else { s / (r * w) }
    }

    fn gamma_by_stirling_series(&self) -> Self {
        let mut s = Self::ONE;
        let mut q = *self;
        if self.abs().re < 9.0 {
            for i in 0..8 {
                s *= self + Self::from(i as f64);
            }
            s = s.inv();
            q += 8.0;
        }

        const BERNOULLI: [f64; 8] = [
             0.83333333333333333E-1,   -0.27777777777777778E-2,         0.79365079365079365E-3,
            -0.59523809523809524E-3,    0.84175084175084175E-3,        -0.19175269175269175E-2,
             0.64102564102564103E-2,   -0.29550653594771242E-1
        ];

        let q1 = q.inv();
        let q2 = q1 * q1;

        let mut r = Self::zero();
        for bernoulli in BERNOULLI[..BERNOULLI.len()].iter().rev() {
            r = r * q2 + bernoulli;
        }

        const LN2PI2: f64 = 0.91893853320467274;
        s * ((q - 0.5) * q.ln() - q + LN2PI2 + r * q1).exp()
    }
}

#[cfg(test)]
mod gamma_tests {
    use super::*;
    use num_complex::Complex;

    const EPS: f64 = 1e-12;

    fn assert_close(actual: Complex<f64>, expected: Complex<f64>) {
        let err = (actual - expected).norm();
        assert!(
            err < EPS,
            "actual={:?}, expected={:?}, err={}",
            actual,
            expected,
            err
        );
    }

    fn assert_close_real(actual: f64, expected: f64) {
        let err = (actual - expected).abs();
        assert!(
            err < EPS,
            "actual={}, expected={}, err={}",
            actual,
            expected,
            err
        );
    }

    // ------------------------------------------------------------
    // 実数値テスト
    // ------------------------------------------------------------

    #[test]
    fn gamma_real_positive_integer() {
        // Γ(5) = 4! = 24
        let z = Complex::new(5.0, 0.0);
        assert_close_real(z.gamma().re, 24.0);
    }

    #[test]
    fn gamma_real_half() {
        // Γ(1/2) = sqrt(pi)
        let z = Complex::new(0.5, 0.0);

        assert_close_real(
            z.gamma().re,
            std::f64::consts::PI.sqrt(),
        );
    }

    #[test]
    fn gamma_real_negative_half() {
        // Γ(-1/2) = -2 sqrt(pi)
        let z = Complex::new(-0.5, 0.0);

        assert_close_real(
            z.gamma().re,
            -2.0 * std::f64::consts::PI.sqrt(),
        );
    }

    #[test]
    fn gamma_real_one() {
        // Γ(1) = 1
        let z = Complex::new(1.0, 0.0);
        assert_close_real(z.gamma().re, 1.0);
    }

    #[test]
    fn gamma_real_two() {
        // Γ(2) = 1
        let z = Complex::new(2.0, 0.0);
        assert_close_real(z.gamma().re, 1.0);
    }

    // ------------------------------------------------------------
    // 複素数テスト
    // ------------------------------------------------------------

    #[test]
    fn gamma_complex_i() {
        // mpmath:
        // gamma(1j)
        // = -0.15494982830181068512
        //   -0.49801566811835604271j

        let z = Complex::new(0.0, 1.0);

        let expected = Complex::new(
            -0.15494982830181068,
            -0.49801566811835604,
        );

        assert_close(z.gamma(), expected);
    }

    #[test]
    fn gamma_complex_one_plus_i() {
        // Γ(1+i) = i Γ(i)

        let z = Complex::new(1.0, 1.0);

        let expected = Complex::new(
            0.49801566811835604,
            -0.15494982830181068,
        );

        assert_close(z.gamma(), expected);
    }

    #[test]
    fn gamma_complex_half_plus_i() {
        // mpmath:
        // gamma(0.5 + 1j)
        // = 0.300694617260656
        //   -0.424967879433124j

        let z = Complex::new(0.5, 1.0);

        let expected = Complex::new(
            0.300694617260656,
            -0.424967879433124,
        );

        assert_close(z.gamma(), expected);
    }

    // ------------------------------------------------------------
    // 関数方程式テスト
    // Γ(z+1)=zΓ(z)
    // ------------------------------------------------------------

    #[test]
    fn gamma_functional_equation() {
        let z = Complex::new(0.3, 0.7);

        let lhs = (z + Complex::ONE).gamma();
        let rhs = z * z.gamma();

        assert_close(lhs, rhs);
    }

    // ------------------------------------------------------------
    // reflection formula
    // Γ(z)Γ(1-z)=π/sin(πz)
    // ------------------------------------------------------------

    #[test]
    fn gamma_reflection_formula() {
        let z = Complex::new(0.3, 0.4);

        let lhs = z.gamma() * (Complex::<f64>::ONE - z).gamma();

        let rhs =
            Complex::new(std::f64::consts::PI, 0.0)
            / (Complex::new(std::f64::consts::PI, 0.0) * z).sin();

        assert_close(lhs, rhs);
    }

    // ------------------------------------------------------------
    // 極近傍
    // ------------------------------------------------------------

    #[test]
    fn gamma_near_pole() {
        let z = Complex::new(1e-6, 0.0);

        let lhs = (z + Complex::<f64>::ONE).gamma();
        let rhs = z * z.gamma();

        assert_close(lhs, rhs);
    }
}

fn gamma_integer(x: &F106) -> F106 {
    let one = F106::one();
    let mut s = one;
    let mut x = *x;
    while x > F106::one() {
        x -= one;
        s *= x;
    }
    s
}

/// inverse-gamma Taylor expansion coefficients
///
/// value = hi + lo (相対誤差 1e-32 以下)
fn inv_gamma_coef() -> &'static [F106; 50] {
    const INV_GAMMA_COEF: [(f64, f64); 50] = [
        (                     1.0,                      0.0),
        (      0.5772156649015329,   -4.942915152430645e-18),
        (     -0.6558780715202539,    2.137185197068536e-17),
        (    -0.04200263503409524,   1.4920306285650505e-18),
        (     0.16653861138229148,   1.0189144546842026e-17),
        (    -0.04219773455554433,  -3.3579992682480134e-18),
        (   -0.009621971527876973,   -5.300031368830263e-19),
        (      0.0072189432466631,  -3.6006537063394283e-19),
        (  -0.0011651675918590652,    5.659947853880981e-20),
        ( -0.00021524167411495098,   2.3758686180729364e-21),
        (   0.0001280502823881162,   -9.359124499198967e-21),
        (  -2.013485478078824e-05,   3.0488773972037385e-23),
        ( -1.2504934821426706e-06,    -2.66214092271898e-23),
        (   1.133027231981696e-06,   -4.622235212104869e-23),
        (  -2.056338416977607e-07,  -3.0061601618645134e-24),
        (   6.116095104481416e-09,   -2.693458298171306e-25),
        (   5.002007644469223e-09,   -1.538123614056751e-26),
        (   -1.18127457048702e-09,  -1.0052356155716208e-25),
        (  1.0434267116911005e-10,  -2.9298419956825035e-27),
        (   7.782263439905071e-12,    4.397255556595848e-28),
        (  -3.696805618642206e-12,   2.7050034921703885e-28),
        (   5.100370287454476e-13,    2.253001461085878e-29),
        ( -2.0583260535665066e-14,  -1.4747481491954336e-30),
        (  -5.348122539423018e-15,  -1.6208384686356568e-31),
        (  1.2267786282382608e-15,   -5.072915146023867e-32),
        ( -1.1812593016974588e-16,    6.422257838149681e-33),
        (  1.1866922547516004e-18,  -4.2037265494226014e-35),
        (  1.4123806553180319e-18,   -7.576946701116294e-35),
        (   -2.29874568443537e-19,   1.3335481917069145e-36),
        (  1.7144063219273374e-20,    5.230715150426935e-38),
        (   1.337351730493693e-22,   2.6434059649079228e-39),
        ( -2.0542335517666728e-22,   3.6856892424568953e-39),
        (      2.736030048608e-23,  -2.8599315416397774e-39),
        ( -1.7323564459105165e-24,  -1.7540883508197598e-40),
        ( -2.3606190244992872e-26,   -1.260225016995785e-42),
        (  1.8649829417172943e-26,    8.774775617290965e-43),
        ( -2.2180956242071973e-27,    6.809640315042753e-44),
        (  1.2977819749479937e-28,   -3.325692466804093e-45),
        (  1.1806974749665284e-30,   -4.184949275966516e-48),
        (  -1.124584349277088e-30,    -2.01842815487355e-47),
        (   1.277085175140866e-31,   1.0535632367878753e-47),
        (  -7.391451169615141e-33,   1.8114253268366145e-49),
        (  1.1347502575542158e-35,  -4.9791058715013306e-52),
        (   4.639134641058722e-35,   2.6040634859975098e-52),
        ( -5.3473368184391986e-36,  -2.3112956912714733e-52),
        (  3.2079959236133524e-37,    2.002602532430018e-53),
        ( -4.4458297365507567e-39,   -2.221752100199567e-55),
        ( -1.3111745188819888e-39,     6.77884564695514e-56),
        (   1.647033352543814e-40,   -3.070068892723406e-57),
        ( -1.0562331785035812e-41,   -3.556473577901147e-58),
    ];
    static RETVAL: Lazy<[F106; 50]> = Lazy::new(
        || INV_GAMMA_COEF.map(|(hi, lo)| F106::new_add(hi, lo))
    );

    &RETVAL
}


/// Bernoulli-related Stirling coefficients
///
/// B₂/(2·1),
/// B₄/(4·3),
/// ...
fn stirling_bernoulli() -> &'static [F106; 20] {
    const STIRLING_BERNOULLI: [(f64, f64); 20] = [
        (     0.08333333333333333,    4.625929269271485e-18),
        (   -0.002777777777777778,   1.0601087908747154e-19),
        (   0.0007936507936507937,    6.883823317368282e-22),
        (  -0.0005952380952380953,     5.36938218754726e-20),
        (   0.0008417508417508417,   3.6870174889237694e-20),
        (  -0.0019175269175269176,   1.0675702776872475e-19),
        (     0.00641025641025641,   2.2240044563805217e-19),
        (   -0.029550653594771242,    4.861760957508855e-19),
        (     0.17964437236883057,   -6.401600482710946e-19),
        (     -1.3924322169059011,   1.5837056989230303e-17),
        (      13.402864044168393,   -6.154114101993966e-16),
        (     -156.84828462600203,    9.391823141715389e-15),
        (      2193.1033333333335,  -1.3339255626002948e-13),
        (      -36108.77125372499,    5.897583353514365e-13),
        (        691472.268851313,      2.5585296305158e-11),
        (     -15238221.539407415,    -8.76774522490625e-10),
        (      382900751.39141417,  -2.4082684757733585e-08),
        (     -10882266035.784391,    3.141830930219749e-07),
        (      347320283765.00226,   -6.048528997747748e-06),
        (     -12369602142269.275,    0.0009363732896507286),
    ];

    static RETVAL: Lazy<[F106; 20]> = Lazy::new(
        || STIRLING_BERNOULLI.map(|(hi, lo)| F106::new_add(hi, lo))
    );

    &RETVAL
}

impl Gamma for Complex<F106> {
    fn gamma(&self) -> Self {
        if self.im.is_zero() && self.re.fract().is_zero() {
            if self.re <= F106::zero() {
                return Complex::new(F106::infinity(), F106::zero());
            }

            // 計算結果が巨大数となりオーバーフローするので、整数で計算する範囲を制限する
            if self.re <= F106::from_f64(50.0) {
                return Complex::from(gamma_integer(&self.re));
            }
        }

        let z = if self.re.is_sign_negative() { Self::from(F106::one()) - self } else { *self };
        let threshold_for_taylor_expansion_of_inv_gamma = F106::from_f64(1.35);
        // 実部が大きい場合は、漸化式の反復回数が膨大になる(2^106 以上では終了しない)ので、Stirling 級数を使う
        let max_re_for_recurrence = F106::from_f64(18.0);
        let result = if self.im.abs() < threshold_for_taylor_expansion_of_inv_gamma && z.re < max_re_for_recurrence {
            // w = z - floor(Re(z)) としてシフトするので、虚部の大きさだけを見る
            z.gamma_by_taylor_expansion()
        } else {
            z.gamma_by_stirling_series()
        };

        if self.re.is_sign_negative() {
            let pi = Complex::from(F106::pi());
            pi / (result * (pi * z).sin())
        } else {
            result
        }
    }

    fn gamma_by_taylor_expansion(&self) -> Self {
        let coef = inv_gamma_coef();

        let n = self.re.floor(); // この関数が呼ばれる段階で、Re(z)は正となっている
        let w = self - n;
        // Complex<f64> の実装と同様に、z-n = w を約分する
        let mut s = Self::one();
        let mut k = F106::one();
        while k < n {
            s *= self - k;
            k += F106::one();
        }

        // 経験則により展開に必要な項数を求める
        let abs_w = w.abs().re;
        let m = if abs_w < F106::from_f64(0.42) {
            (F106::from_f64(35.0) * abs_w + F106::from_f64(20.0) + F106::one()).floor()
        } else {
            (F106::from_f64(15.5) * abs_w + F106::from_f64(28.2) + F106::one()).floor()
        };
        let iter_max = if m > F106::from_f64(50.0) {
            50
        } else {
            m.to_i32() as usize
        };

        let mut r = Self::zero();
        for c in coef[..iter_max].iter().rev() {
            r = r * w + c;
        }

        if n >= F106::one() { s / r } else { s / (r * w) }
    }

    fn gamma_by_stirling_series(&self) -> Self {
        let mut s = Self::one();
        let mut q = *self;
        if self.abs().re < F106::from_f64(18.0) {
            for i in 0..17 {
                s *= self + Self::from(F106::from_f64(i as f64));
            }
            s = s.inv();
            q += F106::from_f64(17.0);
        }

        let bernoulli = stirling_bernoulli();

        let q1 = q.inv();
        let q2 = q1 * q1;

        let mut r = Self::zero();
        for b in bernoulli[..bernoulli.len()].iter().rev() {
            r = r * q2 + b;
        }

        let ln2pi2 = F106::new_add(0.9189385332046728, -3.8782941580672414e-17);
        s * ((q - F106::from_f64(0.5)) * q.ln() - q + ln2pi2 + r * q1).exp()
    }
}

impl Gamma for ComplexF106 {
    fn gamma(&self) -> Self {
        Self(self.0.gamma())
    }
    fn gamma_by_taylor_expansion(&self) -> Self {
        Self(self.0.gamma_by_taylor_expansion())
    }
    fn gamma_by_stirling_series(&self) -> Self {
        Self(self.0.gamma_by_stirling_series())
    }
}

#[cfg(test)]
mod gamma_dd_tests {
    use super::*;
    use num_complex::Complex;

    fn f(x: f64) -> F106 {
        F106::from_f64(x)
    }

    fn c(re: f64, im: f64) -> Complex<F106> {
        Complex::new(f(re), f(im))
    }

    fn assert_close_real(actual: F106, expected: F106, eps: f64) {
        let err = (actual - expected).abs();

        assert!(
            err < f(eps),
            "actual={:?}, expected={:?}, err={:?}",
            actual,
            expected,
            err,
        );
    }

    fn assert_close_complex(
        actual: Complex<F106>,
        expected: Complex<F106>,
        eps: f64,
    ) {
        let err = (actual - expected).abs();

        assert!(
            err.re < f(eps),
            "actual={:?}, expected={:?}, err={:?}",
            actual,
            expected,
            err,
        );
    }

    // ------------------------------------------------------------
    // basic real values
    // ------------------------------------------------------------

    #[test]
    fn gamma_1() {
        let z = c(1.0, 0.0);

        assert_close_real(
            z.gamma().re,
            f(1.0),
            1e-30,
        );
    }

    #[test]
    fn gamma_2() {
        let z = c(2.0, 0.0);

        assert_close_real(
            z.gamma().re,
            f(1.0),
            1e-30,
        );
    }

    #[test]
    fn gamma_5() {
        let z = c(5.0, 0.0);

        // Γ(5)=24
        assert_close_real(
            z.gamma().re,
            f(24.0),
            1e-28,
        );
    }

    #[test]
    fn gamma_half() {
        let z = c(0.5, 0.0);

        let expected = F106::pi().sqrt();

        assert_close_real(
            z.gamma().re,
            expected,
            1e-16,
        );
    }

    #[test]
    fn gamma_minus_half() {
        let z = c(-0.5, 0.0);

        let expected =
            -f(2.0) * F106::pi().sqrt();

        assert_close_real(
            z.gamma().re,
            expected,
            1e-15,
        );
    }

    // ------------------------------------------------------------
    // poles
    // ------------------------------------------------------------

    #[test]
    fn gamma_zero_is_inf() {
        let z = c(0.0, 0.0);

        let result = z.gamma();

        assert!(result.re.is_infinite());
    }

    #[test]
    fn gamma_negative_integer_is_inf() {
        let z = c(-3.0, 0.0);

        let result = z.gamma();

        assert!(result.re.is_infinite());
    }

    // ------------------------------------------------------------
    // complex known values
    // ------------------------------------------------------------

    #[test]
    fn gamma_i() {
        let z = c(0.0, 1.0);

        // mpmath 50 digits
        let expected = Complex::new(
            F106::new_add(
                -1.549498283018106854e-1,
                -1.197987421339115826e-17,
            ),
            F106::new_add(
                -4.980156681183560427e-1,
                -2.366356090576772302e-17,
            ),
        );

        assert_close_complex(
            z.gamma(),
            expected,
            1e-16,
        );
    }

    #[test]
    fn gamma_1_plus_i() {
        let z = c(1.0, 1.0);

        let expected = Complex::new(
            F106::new_add(
                 4.980156681183560427e-1,
                 2.366356090576772302e-17,
            ),
            F106::new_add(
                -1.549498283018106854e-1,
                -1.197987421339115826e-17,
            ),
        );

        assert_close_complex(
            z.gamma(),
            expected,
            1e-16,
        );
    }

    // ------------------------------------------------------------
    // recurrence relation
    // Γ(z+1)=zΓ(z)
    // ------------------------------------------------------------

    #[test]
    fn gamma_functional_equation() {
        let z = c(0.3, 0.7);

        let lhs = (z + Complex::from(f(1.0))).gamma();
        let rhs = z * z.gamma();

        assert_close_complex(
            lhs,
            rhs,
            1e-27,
        );
    }

    // ------------------------------------------------------------
    // reflection formula
    // Γ(z)Γ(1-z)=π/sin(πz)
    // ------------------------------------------------------------

    #[test]
    fn gamma_reflection_formula() {
        let z = c(0.3, 0.4);

        let lhs =
            z.gamma()
            * (Complex::from(f(1.0)) - z).gamma();

        let pi = Complex::from(F106::pi());

        let rhs =
            pi / (pi * z).sin();

        assert_close_complex(
            lhs,
            rhs,
            1e-16,
        );
    }

    // ------------------------------------------------------------
    // near pole
    // ------------------------------------------------------------

    #[test]
    fn gamma_near_zero() {
        let z = c(1e-20, 0.0);

        let lhs = (z + Complex::from(f(1.0))).gamma();
        let rhs = z * z.gamma();

        assert_close_complex(
            lhs,
            rhs,
            1e-24,
        );
    }

    // ------------------------------------------------------------
    // Taylor/Stirling boundary
    // ------------------------------------------------------------

    #[test]
    fn gamma_taylor_region() {
        let z = c(0.2, 0.5);

        let result = z.gamma();

        assert!(result.re.is_finite());
        assert!(result.im.is_finite());
    }

    #[test]
    fn gamma_stirling_region() {
        let z = c(10.0, 20.0);

        let result = z.gamma();

        assert!(result.re.is_finite());
        assert!(result.im.is_finite());
    }

    // ------------------------------------------------------------
    // large argument
    // ------------------------------------------------------------

    #[test]
    fn gamma_large_argument() {
        let z = c(50.0, 0.0);

        let result = z.gamma();

        assert!(result.re.is_finite());
    }
}

bitflags! {
    /// Digamma関数計算時の処理分岐フラグ
    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    struct DiggammaFlag: u8 {
        const RECURRENCE = 0b01;
        const REFLECTION = 0b10;
    }
}

pub(crate) trait Digamma {
    fn digamma(&self) -> Self;
}

/// cot(z)
///
/// 虚部が大きい場合は sin と cos がオーバーフローするので、極限値 ∓i を返す
fn cot<T: RealMath>(z: Complex<T>) -> Complex<T> {
    // exp(-2 * 40) ~ 1e-35 なので、F106 でも極限値との差は無視できる
    const IM_LIMIT: f64 = 40.0;
    if z.im > T::from_f64(IM_LIMIT) {
        return Complex::new(T::zero(), -T::one());
    } else if z.im < T::from_f64(-IM_LIMIT) {
        return Complex::new(T::zero(), T::one());
    }

    let (sin, cos) = ComplexMath::sin_cos(z);
    cos / sin
}

impl Digamma for Complex<f64> {
    fn digamma(&self) -> Self {
        const ASYMPTOTIC_THRESHOLD: f64 = 10.0;
        let (mut w, flag) = if self.re >= ASYMPTOTIC_THRESHOLD {
            (*self, DiggammaFlag::empty())
        } else if self.re >= 0.5 {
            // Re(z) = 1 の左側で相反公式を使うと、 ψ(1-z) と cot(πz) の極が打ち消し合って桁落ちするので、漸化式を使う
            (self + ASYMPTOTIC_THRESHOLD, DiggammaFlag::RECURRENCE)
        } else if self.re >= -(ASYMPTOTIC_THRESHOLD - 1.0) {
            (1.0 - self + ASYMPTOTIC_THRESHOLD, DiggammaFlag::RECURRENCE | DiggammaFlag::REFLECTION)
        } else {
            (1.0 - self, DiggammaFlag::REFLECTION)
        };

        // 漸近展開
        let mut s = w.ln() - 0.5 / w;
        let mut wpow = Complex::ONE;
        let w2 = w * w;
        const NMAX: usize = 100;
        const EPSILON: f64 = 1.0e-13;
        const BERNOULLI: [f64; 101] = [ 1.0, -0.5,
            0.16666666666666667,    0.0,   -0.033333333333333333,   0.0,    0.023809523809523810,   0.0,
           -0.033333333333333333,   0.0,    0.075757575757575758,   0.0,   -0.25311355311355311,    0.0,
            1.1666666666666667,     0.0,   -7.0921568627450980,     0.0,    54.971177944862155,     0.0,
           -529.12424242424242,     0.0,    6192.1231884057971,     0.0,   -86580.253113553114,     0.0,
            1.4255171666666667e6,   0.0,   -2.7298231067816092e7,   0.0,    6.0158087390064237e8,   0.0,
           -1.5116315767092157e10,  0.0,    4.2961464306116667e11,  0.0,   -1.3711655205088333e13,  0.0,
            4.8833231897359317e14,  0.0,   -1.9296579341940068e16,  0.0,    8.4169304757368262e17,  0.0,
           -4.0338071854059455e19,  0.0,    2.1150748638081992e21,  0.0,   -1.2086626522296526e23,  0.0,
            7.5008667460769644e24,  0.0,   -5.0387781014810689e26,  0.0,    3.6528776484818123e28,  0.0,
           -2.8498769302450882e30,  0.0,    2.3865427499683628e32,  0.0,   -2.1399949257225334e34,  0.0,
            2.0500975723478098e36,  0.0,   -2.0938005911346378e38,  0.0,    2.2752696488463516e40,  0.0,
           -2.6257710286239576e42,  0.0,    3.2125082102718033e44,  0.0,   -4.1598278166794711e46,  0.0,
            5.6920695482035280e48,  0.0,   -8.2183629419784576e50,  0.0,    1.2502904327166993e53,  0.0,
           -2.0015583233248370e55,  0.0,    3.3674982915364374e57,  0.0,   -5.9470970503135448e59,  0.0,
            1.1011910323627978e62,  0.0,   -2.1355259545253501e64,  0.0,    4.3328896986641192e66,  0.0,
           -9.1885528241669328e68,  0.0,    2.0346896776329074e71,  0.0,   -4.7003833958035731e73,  0.0,
            1.1318043445484249e76,  0.0,   -2.8382249570693707e78,
        ];
        for n in (2..=NMAX).step_by(2) {
            wpow *= w2;
            let ds = BERNOULLI[n] / (n as f64 * wpow);
            s -= ds;
            if ds.abs().re / s.abs().re < EPSILON {
                break;
            }
        }

        if flag.contains(DiggammaFlag::RECURRENCE) {
            // 漸化式での展開
            for _ in 0..ASYMPTOTIC_THRESHOLD as i32 {
                s += (1.0 - w).inv();
                w -= Complex::ONE;
            }
        }
        if flag.contains(DiggammaFlag::REFLECTION) {
            // 相反公式
            s -= std::f64::consts::PI * cot(std::f64::consts::PI * self);
        }

        s
    }
}

#[cfg(test)]
mod digamma_tests {
    use super::*;
    use num_complex::Complex;

    const EPS: f64 = 1e-12;

    fn approx_eq(a: Complex<f64>, b: Complex<f64>) {
        assert!(
            (a.re - b.re).abs() < EPS,
            "re mismatch: actual={}, expected={}, err={}",
            a.re,
            b.re,
            (a.re - b.re).abs(),
        );

        assert!(
            (a.im - b.im).abs() < EPS,
            "im mismatch: actual={}, expected={}, err={}",
            a.im,
            b.im,
            (a.im - b.im).abs(),
        );
    }

    #[test]
    fn test_digamma_1() {
        // ψ(1) = -γ
        let z = Complex::new(1.0, 0.0);

        let expected = Complex::new(
            -0.5772156649015328606,
            0.0,
        );

        approx_eq(z.digamma(), expected);
    }

    #[test]
    fn test_digamma_half() {
        // ψ(1/2) = -γ - 2ln2
        let z = Complex::new(0.5, 0.0);

        let expected = Complex::new(
            -0.5772156649015328606 - 2.0 * std::f64::consts::LN_2,
            0.0,
        );

        approx_eq(z.digamma(), expected);
    }

    #[test]
    fn test_digamma_5() {
        // ψ(5) = H4 - γ
        // H4 = 1 + 1/2 + 1/3 + 1/4
        let z = Complex::new(5.0, 0.0);

        let h4 =
            1.0 +
            1.0 / 2.0 +
            1.0 / 3.0 +
            1.0 / 4.0;

        let expected = Complex::new(
            h4 - 0.5772156649015328606,
            0.0,
        );

        approx_eq(z.digamma(), expected);
    }

    #[test]
    fn test_digamma_recurrence() {
        // ψ(z+1) = ψ(z) + 1/z
        let z = Complex::new(2.3, -1.7);

        let lhs = (z + Complex::new(1.0, 0.0)).digamma();
        let rhs = z.digamma() + Complex::new(1.0, 0.0) / z;

        approx_eq(lhs, rhs);
    }

    #[test]
    fn test_digamma_reflection() {
        // ψ(1-z) - ψ(z) = π cot(πz)
        let z = Complex::new(0.3, 0.7);

        let lhs = (Complex::new(1.0, 0.0) - z).digamma()
            - z.digamma();

        let rhs = Complex::new(std::f64::consts::PI, 0.0)
            / (Complex::new(std::f64::consts::PI, 0.0) * z).tan();

        approx_eq(lhs, rhs);
    }

    #[test]
    fn test_digamma_large_real() {
        // ψ(x) ≈ ln(x) - 1/(2x)
        let x = 1000.0;

        let z = Complex::new(x, 0.0);

        let expected = Complex::new(
            x.ln() - 1.0 / (2.0 * x) - 1.0 / (12.0 * x * x),
            0.0,
        );

        approx_eq(z.digamma(), expected);
    }

    #[test]
    fn test_digamma_complex() {
        // reference:
        // ψ(1+i)
        let z = Complex::new(1.0, 1.0);

        let expected = Complex::new(
            0.09465032062247698,
            1.0766740474685812,
        );

        approx_eq(z.digamma(), expected);
    }

    #[test]
    fn test_digamma_pole_behavior() {
        // negative integer poles
        let z = Complex::new(-3.0 + 1e-10, 0.0);

        let result = z.digamma();

        assert!(result.re.is_finite());
    }

    #[test]
    fn test_digamma_conjugate_symmetry() {
        // ψ(conj(z)) = conj(ψ(z))
        let z = Complex::new(1.3, 2.1);

        let lhs = z.conj().digamma();
        let rhs = z.digamma().conj();

        approx_eq(lhs, rhs);
    }
}

const DIGAMMA_BERNOULLI: [(f64, f64); 101] = [
    (                     1.0,                      0.0), (                    -0.5,                      0.0),
    (     0.16666666666666666,     9.25185853854297e-18), (0.0, 0.0),
    (    -0.03333333333333333,   -4.625929269271486e-19), (0.0, 0.0),
    (    0.023809523809523808,     1.32169407693471e-18), (0.0, 0.0),
    (    -0.03333333333333333,   -4.625929269271486e-19), (0.0, 0.0),
    (     0.07575757575757576,    -2.10269512239613e-18), (0.0, 0.0),
    (     -0.2531135531135531,  -1.1061562736192037e-17), (0.0, 0.0),
    (      1.1666666666666667,   -7.401486830834377e-17), (0.0, 0.0),
    (      -7.092156862745098,   -3.274069468698501e-16), (0.0, 0.0),
    (      54.971177944862156,  -1.9588897477095493e-16), (0.0, 0.0),
    (      -529.1242424242424,    6.890111377067638e-16), (0.0, 0.0),
    (       6192.123188405797,    9.226757844073186e-14), (0.0, 0.0),
    (      -86580.25311355312,   3.5926706461242705e-12), (0.0, 0.0),
    (      1425517.1666666667,   -7.761021455128987e-11), (0.0, 0.0),
    (     -27298231.067816094,    1.610010519795034e-09), (0.0, 0.0),
    (       601580873.9006424,  -2.6635227381825164e-08), (0.0, 0.0),
    (     -15116315767.092157,    5.011465035232843e-07), (0.0, 0.0),
    (       429614643061.1667,  -2.0345052083333332e-05), (0.0, 0.0),
    (     -13711655205088.332,   -0.0007409090879485616), (0.0, 0.0),
    (       488332318973593.2,    -0.020833333333333332), (0.0, 0.0),
    ( -1.9296579341940068e+16,     -0.14863266814486326), (0.0, 0.0),
    (   8.416930475736826e+17,       55.000553709856035), (0.0, 0.0),
    ( -4.0338071854059454e+19,       -949.0768115942029), (0.0, 0.0),
    (  2.1150748638081993e+21,      -101647.85460992908), (0.0, 0.0),
    ( -1.2086626522296526e+23,       2678676.6880629174), (0.0, 0.0),
    (   7.500866746076964e+24,       200814120.07575756), (0.0, 0.0),
    (  -5.038778101481069e+26,       -6426303095.052201), (0.0, 0.0),
    (  3.6528776484818122e+28,       1059544567930.9712), (0.0, 0.0),
    (  -2.849876930245088e+30,       13495687303844.932), (0.0, 0.0),
    (  2.3865427499683627e+32,       1966830746857344.2), (0.0, 0.0),
    ( -2.1399949257225335e+34,   1.1936757789605181e+18), (0.0, 0.0),
    (  2.0500975723478097e+36,   1.7982331506232715e+19), (0.0, 0.0),
    (  -2.093800591134638e+38,    8.921695562739829e+21), (0.0, 0.0),
    (  2.2752696488463515e+40,    6.967910420880353e+23), (0.0, 0.0),
    ( -2.6257710286239577e+42,   1.1599947627916584e+26), (0.0, 0.0),
    (   3.212508210271803e+44,    7.753612571252424e+27), (0.0, 0.0),
    (  -4.159827816679471e+46,   1.0642832018302506e+30), (0.0, 0.0),
    (   5.692069548203528e+48,  -3.1496744483983085e+32), (0.0, 0.0),
    (  -8.218362941978458e+50,    1.972697016250366e+34), (0.0, 0.0),
    (  1.2502904327166994e+53,   -9.874858173094332e+36), (0.0, 0.0),
    (  -2.001558323324837e+55,  -2.2313276083262987e+38), (0.0, 0.0),
    (  3.3674982915364376e+57,  -1.3228407897308492e+41), (0.0, 0.0),
    (  -5.947097050313545e+59,    2.486314552961313e+43), (0.0, 0.0),
    (  1.1011910323627977e+62,    7.980022330933811e+45), (0.0, 0.0),
    ( -2.1355259545253502e+64,    8.901783616732954e+47), (0.0, 0.0),
    (  4.3328896986641194e+66,  -1.4270949710871423e+50), (0.0, 0.0),
    (  -9.188552824166933e+68,    3.584452835338243e+52), (0.0, 0.0),
    (  2.0346896776329074e+71,    7.858215780744203e+54), (0.0, 0.0),
    (  -4.700383395803573e+73,   -9.209002815190575e+56), (0.0, 0.0),
    (   1.131804344548425e+76,  -1.4005063105592615e+59), (0.0, 0.0),
    ( -2.8382249570693707e+78,    3.947992686545943e+61),
];

impl Digamma for Complex<F106> {
    fn digamma(&self) -> Self {
        // |w| >= 20 なら、漸近展開は20項程度で 1e-32 以下に収束する
        const ASYMPTOTIC_THRESHOLD: f64 = 20.0;
        let asymptotic_threshold = F106::new_add(ASYMPTOTIC_THRESHOLD, 0.0);
        let (mut w, flag) = if self.re >= asymptotic_threshold {
            (*self, DiggammaFlag::empty())
        } else if self.re >= F106::from_f64(0.5) {
            // Re(z) = 1 の左側で相反公式を使うと、 ψ(1-z) と cot(πz) の極が打ち消し合って桁落ちするので、漸化式を使う
            (self + Self::from(asymptotic_threshold), DiggammaFlag::RECURRENCE)
        } else if self.re >= -F106::new_sub(ASYMPTOTIC_THRESHOLD, 1.0) {
            (Self::from(F106::new_add(ASYMPTOTIC_THRESHOLD, 1.0)) - self, DiggammaFlag::RECURRENCE | DiggammaFlag::REFLECTION)
        } else {
            (Self::one() - self, DiggammaFlag::REFLECTION)
        };

        // 漸近展開
        let mut s = w.ln() - Self::from(F106::new_div(1.0, 2.0)) / w;
        let mut wpow = Self::one();
        let w2 = w * w;
        const NMAX: usize = 100;
        let epsilon = F106::from_f64(1.0e-30);

        for n in (2..=NMAX).step_by(2) {
            wpow *= w2;
            let (hi, lo) = DIGAMMA_BERNOULLI[n];
            let ds = Self::from(F106::new_add(hi, lo)) / (wpow * F106::from_f64(n as f64));
            s -= ds;
            if ds.abs().re / s.abs().re < epsilon {
                break;
            }
        }

        if flag.contains(DiggammaFlag::RECURRENCE) {
            // 漸化式での展開
            for _ in 0..asymptotic_threshold.to_i32() {
                s += (Self::one() - w).inv();
                w -= Self::one();
            }
        }
        if flag.contains(DiggammaFlag::REFLECTION) {
            // 相反公式
            let pi = Self::from(F106::pi());
            s -= pi * cot(pi * self);
        }

        s
    }
}

impl Digamma for ComplexF106 {
    fn digamma(&self) -> Self {
        Self(self.0.digamma())
    }
}

#[cfg(test)]
mod digamma_f106_tests {
    use std::str::FromStr;
    use crate::multi_precision::twofloat::F106;
    use crate::multi_precision::MD;

    use super::*;
    use num_complex::Complex;

    const EPSILON: f64 = 1e-13;

    fn assert_close(
        actual: F106,
        expected: F106,
        eps: f64,
    ) {
        let eps = F106::from_f64(eps);
        let err = (actual - expected).abs();

        assert!(
            err <= eps,
            "actual={:?}, expected={:?}, err={:?}, eps={:?}",
            actual,
            expected,
            err,
            eps,
        );
    }

    fn assert_complex_close(
        actual: Complex<F106>,
        expected: Complex<F106>,
        eps: f64,
    ) {
        let eps = F106::from_f64(eps);

        let re_err = (actual.re - expected.re).abs();
        let im_err = (actual.im - expected.im).abs();

        assert!(
            re_err <= eps,
            "re mismatch: actual={:?}, expected={:?}, err={:?}, eps={:?}",
            actual.re,
            expected.re,
            re_err,
            eps,
        );

        assert!(
            im_err <= eps,
            "im mismatch: actual={:?}, expected={:?}, err={:?}, eps={:?}",
            actual.im,
            expected.im,
            im_err,
            eps,
        );
    }

    fn f106_to_md_complex(
        z: Complex<F106>,
    ) -> (MD<128>, MD<128>) {
        (z.re.to_md128(), z.im.to_md128())
    }

    // ------------------------------------------------------------
    // F106 vs MD<128> diagnostic for digamma intermediate values
    // ------------------------------------------------------------

    #[derive(Debug)]
    struct DigammaTracePoint {
        name: String,
        re: MD<128>,
        im: MD<128>,
    }

    fn record_f106(
        trace: &mut Vec<DigammaTracePoint>,
        name: impl Into<String>,
        z: &Complex<F106>,
    ) {
        trace.push(DigammaTracePoint {
            name: name.into(),
            re: z.re.to_md128(),
            im: z.im.to_md128(),
        });
    }

    fn record_md128(
        trace: &mut Vec<DigammaTracePoint>,
        name: impl Into<String>,
        z: &Complex<MD<128>>,
    ) {
        trace.push(DigammaTracePoint {
            name: name.into(),
            re: z.re.clone(),
            im: z.im.clone(),
        });
    }

    fn md_scalar(v: MD<128>) -> Complex<MD<128>> {
        Complex::from(v)
    }

    fn to_md_complex(z: Complex<F106>) -> Complex<MD<128>> {
        let (re, im) = f106_to_md_complex(z);
        Complex::new(re, im)
    }

    fn trace_digamma_f106(
        z: &Complex<F106>,
        prefix: &str,
        trace: &mut Vec<DigammaTracePoint>,
    ) -> Complex<F106> {
        record_f106(trace, format!("{prefix}.input"), z);

        const ASYMPTOTIC_THRESHOLD: f64 = 20.0;
        let asymptotic_threshold = F106::new_add(ASYMPTOTIC_THRESHOLD, 0.0);
        let (mut w, flag) = if z.re >= asymptotic_threshold {
            (*z, DiggammaFlag::empty())
        } else if z.re >= F106::from_f64(0.5) {
            (z + Complex::from(asymptotic_threshold), DiggammaFlag::RECURRENCE)
        } else if z.re >= -F106::new_sub(ASYMPTOTIC_THRESHOLD, 1.0) {
            (
                Complex::from(F106::new_add(ASYMPTOTIC_THRESHOLD, 1.0)) - z,
                DiggammaFlag::RECURRENCE | DiggammaFlag::REFLECTION,
            )
        } else {
            (Complex::<F106>::one() - z, DiggammaFlag::REFLECTION)
        };
        record_f106(trace, format!("{prefix}.w_initial"), &w);

        let log_w = w.ln();
        let half_over_w = Complex::from(F106::new_div(1.0, 2.0)) / w;
        let mut s = log_w - half_over_w;
        record_f106(trace, format!("{prefix}.log_w"), &log_w);
        record_f106(trace, format!("{prefix}.half_over_w"), &half_over_w);
        record_f106(trace, format!("{prefix}.asymptotic_sum_initial"), &s);

        let mut wpow = Complex::one();
        let w2 = w * w;
        record_f106(trace, format!("{prefix}.w_squared"), &w2);

        const NMAX: usize = 100;
        let epsilon = F106::from_f64(1.0e-30);
        let bernoulli = DIGAMMA_BERNOULLI.map(|(hi, lo)| {
            Complex::from(F106::new_add(hi, lo))
        });

        for n in (2..=NMAX).step_by(2) {
            wpow *= w2;
            let denominator = Complex::from(F106::from_f64(n as f64)) * wpow;
            let ds = bernoulli[n] / denominator;
            s -= ds;

            let stage = format!("{prefix}.asym_n{n:03}");
            record_f106(trace, format!("{stage}.bernoulli"), &bernoulli[n]);
            record_f106(trace, format!("{stage}.wpow"), &wpow);
            record_f106(trace, format!("{stage}.denominator"), &denominator);
            record_f106(trace, format!("{stage}.term"), &ds);
            record_f106(trace, format!("{stage}.sum"), &s);

            let ratio = ds.abs().re / s.abs().re;
            record_f106(trace, format!("{stage}.relative_term"), &Complex::from(ratio));
            if ratio < epsilon {
                record_f106(trace, format!("{prefix}.asymptotic_stop_n"), &Complex::from(F106::from_f64(n as f64)));
                break;
            }
        }

        if flag.contains(DiggammaFlag::RECURRENCE) {
            for i in 0..asymptotic_threshold.to_i32() {
                let stage = format!("{prefix}.recurrence_{i:02}");
                record_f106(trace, format!("{stage}.w_before"), &w);
                let term = (Complex::<F106>::one() - w).inv();
                record_f106(trace, format!("{stage}.term"), &term);
                s += term;
                record_f106(trace, format!("{stage}.sum"), &s);
                w -= Complex::one();
            }
        }

        if flag.contains(DiggammaFlag::REFLECTION) {
            let pi = Complex::from(F106::pi());
            let piz = pi * z;
            let cos_piz = piz.cos();
            let sin_piz = piz.sin();
            let reflection_term = pi * (cos_piz / sin_piz);

            record_f106(trace, format!("{prefix}.reflection.piz"), &piz);
            record_f106(trace, format!("{prefix}.reflection.cos"), &cos_piz);
            record_f106(trace, format!("{prefix}.reflection.sin"), &sin_piz);
            record_f106(trace, format!("{prefix}.reflection.term"), &reflection_term);
            s -= reflection_term;
            record_f106(trace, format!("{prefix}.after_reflection"), &s);
        }

        record_f106(trace, format!("{prefix}.result"), &s);
        s
    }

    fn trace_digamma_md128(
        z: &Complex<MD<128>>,
        prefix: &str,
        trace: &mut Vec<DigammaTracePoint>,
    ) -> Complex<MD<128>> {
        record_md128(trace, format!("{prefix}.input"), z);

        let threshold = MD::<128>::from(20);
        let (mut w, flag) = if z.re >= threshold {
            (z.clone(), DiggammaFlag::empty())
        } else if z.re >= MD::<128>::from_f64(0.5) {
            (z.clone() + md_scalar(threshold.clone()), DiggammaFlag::RECURRENCE)
        } else if z.re >= -MD::<128>::from(47) {
            (
                md_scalar(MD::<128>::from(49)) - z.clone(),
                DiggammaFlag::RECURRENCE | DiggammaFlag::REFLECTION,
            )
        } else {
            (Complex::<MD<128>>::one() - z.clone(), DiggammaFlag::REFLECTION)
        };
        record_md128(trace, format!("{prefix}.w_initial"), &w);

        let half = MD::<128>::one() / MD::<128>::from(2);
        let log_w = w.clone().ln();
        let half_over_w = md_scalar(half) / w.clone();
        let mut s = log_w.clone() - half_over_w.clone();
        record_md128(trace, format!("{prefix}.log_w"), &log_w);
        record_md128(trace, format!("{prefix}.half_over_w"), &half_over_w);
        record_md128(trace, format!("{prefix}.asymptotic_sum_initial"), &s);

        let mut wpow = Complex::<MD<128>>::one();
        let w2 = w.clone() * w.clone();
        record_md128(trace, format!("{prefix}.w_squared"), &w2);

        const NMAX: usize = 100;
        let epsilon = MD::<128>::from_f64(1.0e-30);
        // Convert the actual F106-rounded coefficients to MD<128>.
        // This keeps coefficient rounding identical and isolates the arithmetic.
        let bernoulli = DIGAMMA_BERNOULLI.map(|(hi, lo)| {
            md_scalar(F106::new_add(hi, lo).to_md128())
        });

        for n in (2..=NMAX).step_by(2) {
            wpow *= w2.clone();
            let denominator = md_scalar(MD::<128>::from_f64(n as f64)) * wpow.clone();
            let ds = bernoulli[n].clone() / denominator.clone();
            s -= ds.clone();

            let stage = format!("{prefix}.asym_n{n:03}");
            record_md128(trace, format!("{stage}.bernoulli"), &bernoulli[n]);
            record_md128(trace, format!("{stage}.wpow"), &wpow);
            record_md128(trace, format!("{stage}.denominator"), &denominator);
            record_md128(trace, format!("{stage}.term"), &ds);
            record_md128(trace, format!("{stage}.sum"), &s);

            let ratio = ds.clone().abs().re / s.clone().abs().re;
            record_md128(trace, format!("{stage}.relative_term"), &md_scalar(ratio.clone()));
            if ratio < epsilon {
                record_md128(trace, format!("{prefix}.asymptotic_stop_n"), &md_scalar(MD::<128>::from_f64(n as f64)));
                break;
            }
        }

        if flag.contains(DiggammaFlag::RECURRENCE) {
            for i in 0..threshold.to_i32() {
                let stage = format!("{prefix}.recurrence_{i:02}");
                record_md128(trace, format!("{stage}.w_before"), &w);
                let term = (Complex::<MD<128>>::one() - w.clone()).inv();
                record_md128(trace, format!("{stage}.term"), &term);
                s += term.clone();
                record_md128(trace, format!("{stage}.sum"), &s);
                w -= Complex::<MD<128>>::one();
            }
        }

        if flag.contains(DiggammaFlag::REFLECTION) {
            // Match the F106 path's pi constant first; this isolates arithmetic
            // and elementary-function differences from the pi-constant error.
            let pi = md_scalar(F106::pi().to_md128());
            let piz = pi.clone() * z.clone();
            let cos_piz = piz.clone().cos();
            let sin_piz = piz.clone().sin();
            let reflection_term = pi.clone() * cos_piz.clone() / sin_piz.clone();

            record_md128(trace, format!("{prefix}.reflection.piz"), &piz);
            record_md128(trace, format!("{prefix}.reflection.cos"), &cos_piz);
            record_md128(trace, format!("{prefix}.reflection.sin"), &sin_piz);
            record_md128(trace, format!("{prefix}.reflection.term"), &reflection_term);
            s -= reflection_term;
            record_md128(trace, format!("{prefix}.after_reflection"), &s);
        }

        record_md128(trace, format!("{prefix}.result"), &s);
        s
    }

    fn compare_digamma_traces(
        title: &str,
        f106_trace: &[DigammaTracePoint],
        md_trace: &[DigammaTracePoint],
    ) {
        println!("\n========== {title} ==========");
        let mut first_large: Option<String> = None;
        let diagnostic_threshold = MD::<128>::from_f64(1.0e-20);

        for f in f106_trace {
            if let Some(m) = md_trace.iter().find(|m| m.name == f.name) {
                let re_delta = f.re.clone() - m.re.clone();
                let im_delta = f.im.clone() - m.im.clone();
                if first_large.is_none()
                    && (re_delta.clone().abs() > diagnostic_threshold
                        || im_delta.clone().abs() > diagnostic_threshold)
                {
                    first_large = Some(f.name.clone());
                }

                println!(
                    "{:<48} Δre={:.8e} Δim={:.8e} | F106=({:.20e}, {:.20e}) MD=({:.20e}, {:.20e})",
                    f.name,
                    re_delta,
                    im_delta,
                    f.re,
                    f.im,
                    m.re,
                    m.im,
                );
            } else {
                println!("{:<48} missing in MD trace", f.name);
            }
        }

        if let Some(name) = first_large {
            println!("FIRST |delta| > 1e-20: {name}");
        } else {
            println!("No matched stage has |delta| > 1e-20.");
        }

        for m in md_trace {
            if !f106_trace.iter().any(|f| f.name == m.name) {
                println!("{:<48} missing in F106 trace", m.name);
            }
        }
    }

    #[test]
    fn debug_digamma_reflection_md128() {
        // This is the exact input used by test_digamma_reflection().
        let z = Complex::new(
            F106::from_f64(0.25),
            F106::from_f64(0.5),
        );
        let one_minus_z = Complex::<F106>::one() - z;

        let mut f_z_trace = Vec::new();
        let psi_z_f106 = trace_digamma_f106(&z, "psi_z", &mut f_z_trace);
        assert_eq!(psi_z_f106, z.digamma(), "F106 trace must mirror digamma()");

        let mut md_z_trace = Vec::new();
        let md_z = to_md_complex(z);
        let psi_z_md = trace_digamma_md128(&md_z, "psi_z", &mut md_z_trace);
        compare_digamma_traces("psi(z): F106 vs MD<128>", &f_z_trace, &md_z_trace);

        let mut f_one_minus_z_trace = Vec::new();
        let psi_one_minus_z_f106 = trace_digamma_f106(
            &one_minus_z,
            "psi_1_minus_z",
            &mut f_one_minus_z_trace,
        );
        assert_eq!(
            psi_one_minus_z_f106,
            one_minus_z.digamma(),
            "F106 trace must mirror digamma()",
        );

        let mut md_one_minus_z_trace = Vec::new();
        let md_one_minus_z = to_md_complex(one_minus_z);
        let psi_one_minus_z_md = trace_digamma_md128(
            &md_one_minus_z,
            "psi_1_minus_z",
            &mut md_one_minus_z_trace,
        );
        compare_digamma_traces(
            "psi(1-z): F106 vs MD<128>",
            &f_one_minus_z_trace,
            &md_one_minus_z_trace,
        );

        // Compare the reflection identity's final assembly too.
        let lhs_f106 = psi_one_minus_z_f106 - psi_z_f106;
        let pi_f106 = Complex::from(F106::pi());
        let piz_f106 = pi_f106 * z;
        let rhs_tan_f106 = pi_f106 / piz_f106.tan();
        let rhs_sincos_f106 = pi_f106 * piz_f106.cos() / piz_f106.sin();

        let lhs_md = psi_one_minus_z_md.clone() - psi_z_md.clone();
        let pi_md = md_scalar(F106::pi().to_md128());
        let piz_md = pi_md.clone() * md_z.clone();
        let rhs_tan_md = pi_md.clone() / piz_md.clone().tan();
        let rhs_sincos_md = pi_md.clone() * piz_md.clone().cos() / piz_md.clone().sin();

        fn report_real_primitive(
            name: &str,
            f106: F106,
            md: MD<128>,
        ) {
            let f106_as_md = f106.to_md128();

            println!(
                "{name:16} F106={:.35e} \
                 MD={:.35e} delta={:.8e}",
                 f106_as_md.clone(), md.clone(),f106_as_md - md,
            );
        }

        let x_f106 = piz_f106.re;
        let y_f106 = piz_f106.im;

        let x_md = x_f106.to_md128();
        let y_md = y_f106.to_md128();

        report_real_primitive(
            "sin(x)",
            x_f106.sin(),
            x_md.clone().sin(),
        );
        report_real_primitive(
            "cos(x)",
            x_f106.cos(),
            x_md.clone().cos(),
        );
        report_real_primitive(
            "exp(y)",
            y_f106.exp(),
            y_md.clone().exp(),
        );
        report_real_primitive(
            "exp(-y)",
            (-y_f106).exp(),
            (-y_md.clone()).exp(),
        );
        report_real_primitive(
            "sinh(y)",
            y_f106.sinh(),
            y_md.clone().sinh(),
        );
        report_real_primitive(
            "cosh(y)",
            y_f106.cosh(),
            y_md.clone().cosh(),
        );

        let exp_pos = y_f106.exp();
        let exp_neg = (-y_f106).exp();
        let exp_neg_reciprocal = F106::one() / exp_pos;

        report_real_primitive(
            "exp(-y) direct",
            exp_neg,
            (-y_md.clone()).exp(),
        );

        report_real_primitive(
            "exp(-y) reciprocal",
            exp_neg_reciprocal,
            MD::<128>::one() / y_md.clone().exp(),
        );

        println!(
            "TwoFloat exp(-y) direct - reciprocal = {:.8e}",
            (exp_neg - exp_neg_reciprocal).to_md128(),
        );

        let exp_pos = y_f106.exp();
        let exp_neg_reciprocal = F106::one() / exp_pos;
        println!(
            "reciprocal residual = {:.8e}",
            (exp_neg_reciprocal * exp_pos - F106::one()).to_md128(),
        );

        let reciprocal_f106 = F106::one() / exp_pos;
        let exp_pos_md = exp_pos.to_md128();
        let reciprocal_md = MD::<128>::one() / exp_pos_md;
        println!(
            "reciprocal delta (same denominator) = {:.8e}",
            reciprocal_f106.to_md128() - reciprocal_md,
        );

        let exp_pos = y_f106.exp();

        let denominator_md = exp_pos.to_md128();
        let reference = MD::<128>::one() / denominator_md;

        let q0 = F106::one() / exp_pos;
        let remainder = F106::one() - exp_pos * q0;
        let q1 = remainder / exp_pos;
        let corrected = q0 + q1;

        report_real_primitive("reciprocal original", q0, reference.clone());
        report_real_primitive("reciprocal corrected", corrected, reference);

        println!("remainder = {:.8e}", remainder.to_md128());
        println!("correction = {:.8e}", q1.to_md128());

        let f106_summary = vec![
            ("reflection.lhs", lhs_f106),
            ("reflection.rhs_tan", rhs_tan_f106),
            ("reflection.rhs_sincos", rhs_sincos_f106),
            ("reflection.lhs_minus_rhs_tan", lhs_f106 - rhs_tan_f106),
            ("reflection.rhs_sincos_minus_tan", rhs_sincos_f106 - rhs_tan_f106),
        ];
        let md_summary = vec![
            ("reflection.lhs", lhs_md.clone()),
            ("reflection.rhs_tan", rhs_tan_md.clone()),
            ("reflection.rhs_sincos", rhs_sincos_md.clone()),
            ("reflection.lhs_minus_rhs_tan", lhs_md.clone() - rhs_tan_md.clone()),
            ("reflection.rhs_sincos_minus_tan", rhs_sincos_md.clone() - rhs_tan_md.clone()),
        ];
        let f_summary_trace = f106_summary
            .iter()
            .map(|(name, value)| DigammaTracePoint {
                name: (*name).to_string(),
                re: value.re.to_md128(),
                im: value.im.to_md128(),
            })
            .collect::<Vec<_>>();
        let md_summary_trace = md_summary
            .iter()
            .map(|(name, value)| DigammaTracePoint {
                name: (*name).to_string(),
                re: value.re.clone(),
                im: value.im.clone(),
            })
            .collect::<Vec<_>>();
        compare_digamma_traces(
            "reflection identity final assembly",
            &f_summary_trace,
            &md_summary_trace,
        );

        let f106_residual = lhs_f106 - rhs_tan_f106;
        let md_residual = lhs_md - rhs_tan_md;
        println!(
            "\\nReflection residual (target: 0): F106=({:.20e}, {:.20e}), MD<128>=({:.20e}, {:.20e})",
            f106_residual.re.to_md128(),
            f106_residual.im.to_md128(),
            md_residual.re,
            md_residual.im,
        );
    }

    #[test]
    fn test_digamma_one() {
        // ψ(1) = -γ
        let actual = Complex::one().digamma();
        let expected = Complex::from(F106::from_str("-0.577215664901532860606512090082402431042159335939923598805767234").unwrap());
        assert_complex_close(actual, expected, EPSILON);
    }

    #[test]
    fn test_digamma_half() {
        // ψ(1/2) = -γ - 2ln2
        let actual = Complex::from(F106::from_f64(0.5)).digamma();
        let expected = Complex::from(F106::from_str("-1.963510026021423479440976332998755567193159604660434107047127253").unwrap());
        assert_complex_close(actual, expected, EPSILON);
    }

    #[test]
    fn test_digamma_minus_half() {
        // ψ(-1/2) = ψ(1/2) + 2
        let actual = Complex::from(-F106::from_f64(0.5)).digamma();
        let expected = Complex::from(F106::from_str("0.0364899739785765205590236670012444328068403953395658929528727461").unwrap());
        assert_complex_close(actual, expected, EPSILON);
    }

    #[test]
    fn test_digamma_large_real() {
        let actual = Complex::from(F106::from_f64(1000.0)).digamma();
        let expected = Complex::from(F106::from_str("6.9072551956488120520500061142514977454795198337688800669678595150").unwrap());
        assert_complex_close(actual, expected, EPSILON);
    }

    #[test]
    fn test_digamma_i() {
        let actual = Complex::i().digamma();
        let expected = Complex::new(
            F106::from_str("0.094650320622476977271878482721910722476262971763541623232989724").unwrap(),
            F106::from_str("2.0766740474685811741340507947500004904456562664038166655750624").unwrap()
        );
        assert_complex_close(actual, expected, EPSILON);
    }

    #[test]
    fn test_digamma_one_plus_i() {
        let actual = Complex::new(F106::one(), F106::one()).digamma();
        let expected = Complex::new(
            F106::from_str("0.094650320622476977271878482721910722476262971763541623232989724").unwrap(),
            F106::from_str("1.0766740474685811741340507947500004904456562664038166655750624").unwrap()
        );
        assert_complex_close(actual, expected, EPSILON);
    }

    #[test]
    fn test_digamma_recurrence() {
        // ψ(z+1) = ψ(z) + 1/z
        let z = Complex::new(
            F106::from_f64(0.3),
            F106::from_f64(0.7),
        );

        let lhs = (z + Complex::one()).digamma();
        let rhs = z.digamma() + z.inv();

        let diff = lhs - rhs;

        assert_complex_close(
            diff,
            Complex::zero(),
            EPSILON,
        );
    }

    #[test]
    fn test_digamma_reflection() {
        // ψ(1-z) - ψ(z) = π cot(πz)
        let z = Complex::new(
            F106::from_f64(0.25),
            F106::from_f64(0.5),
        );

        let lhs = (Complex::<F106>::one() - z).digamma() - z.digamma();

        let pi = Complex::from(F106::pi());
        let rhs = pi / (pi * z).tan();

        let diff = lhs - rhs;

        assert_complex_close(diff, Complex::zero(), EPSILON);
    }
}

#[cfg(test)]
mod precision_tests {
    use std::str::FromStr;

    use super::*;

    const EPSILON: f64 = 1e-29;

    fn c(re: f64, im: f64) -> Complex<F106> {
        Complex::new(F106::from_f64(re), F106::from_f64(im))
    }

    fn s(re: &str, im: &str) -> Complex<F106> {
        Complex::new(F106::from_str(re).unwrap(), F106::from_str(im).unwrap())
    }

    fn assert_close(actual: Complex<F106>, expected: Complex<F106>, name: &str) {
        let error = ((actual - expected).abs().re / expected.abs().re).to_f64();
        assert!(error < EPSILON, "{name}: {actual:?} != {expected:?}, relative error = {error:e}");
    }

    /// Taylor 展開・Stirling 級数・相反公式の、すべての領域と境界の両側を含む点
    const POINTS: [(f64, f64); 12] = [
        (0.3, 0.2), (0.5, 1.3), (0.5, 1.4), (2.7, -0.9), (5.5, 3.0), (16.5, 0.1),
        (17.2, 0.1), (18.3, 0.0), (25.0, -7.0), (-0.4, 0.3), (-3.3, 1.5), (-20.6, 0.7),
    ];

    #[test]
    fn gamma_known_values() {
        assert_close(c(0.5, 0.0).gamma(), s("1.7724538509055160272981674833411451827975494561224", "0"), "gamma(1/2)");
        assert_close(c(5.0, 0.0).gamma(), c(24.0, 0.0), "gamma(5)");
        assert_close(c(20.0, 0.0).gamma_by_taylor_expansion(), c(121645100408832000.0, 0.0), "gamma(20), taylor");
        assert_close(c(20.0, 0.0).gamma_by_stirling_series(), c(121645100408832000.0, 0.0), "gamma(20), stirling");
    }

    #[test]
    fn digamma_known_values() {
        assert_close(c(1.0, 0.0).digamma(), s("-0.577215664901532860606512090082402431042159335939923598805767", "0"), "digamma(1)");
        assert_close(c(0.5, 0.0).digamma(), s("-1.963510026021423479440976332998755567193159604660434107047127", "0"), "digamma(1/2)");
        assert_close(c(1000.0, 0.0).digamma(), s("6.9072551956488120520500061142514977454795198337688800669678595150", "0"), "digamma(1000)");
    }

    /// ψ(1 - ε) = ψ(1) - ε π^2/6 + O(ε^2)
    #[test]
    fn digamma_just_below_one() {
        let psi_1 = -std::f64::consts::EULER_GAMMA;
        for eps in [1e-9, 1e-12] {
            let value = Complex::new(1.0 - eps, 0.0).digamma().re;
            assert!((value - psi_1).abs() < 1e-8, "f64: digamma(1 - {eps:e}) = {value}");
        }
        for eps in [1e-9, 1e-16, 1e-20] {
            let value = Complex::from(F106::one() - F106::from_f64(eps)).digamma().re.to_f64();
            assert!((value - psi_1).abs() < 1e-8, "F106: digamma(1 - {eps:e}) = {value}");
        }
    }

    #[test]
    fn gamma_and_digamma_satisfy_recurrence() {
        for (re, im) in POINTS {
            let z = c(re, im);
            assert_close((z + Complex::one()).gamma(), z * z.gamma(), &format!("gamma at {re}, {im}"));
            assert_close((z + Complex::one()).digamma(), z.digamma() + z.inv(), &format!("digamma at {re}, {im}"));
        }
    }

    /// ニュートン法で到達しうる巨大な値でも、計算が終了すること
    #[test]
    fn gamma_terminates_for_huge_arguments() {
        for x in [1e3, 1e16, 1e100, 1e300, f64::INFINITY, f64::NAN] {
            for x in [x, -x] {
                for im in [0.0, 0.5, 1e3] {
                    let _ = Complex::new(x, im).gamma();
                    let _ = Complex::new(x, im).digamma();
                    let _ = c(x, im).gamma();
                    let _ = c(x, im).digamma();
                }
            }
        }
    }

    #[test]
    fn digamma_is_finite_for_large_imaginary_part() {
        for im in [300.0, -300.0, 1e5] {
            assert!(Complex::new(-2.5, im).digamma().is_finite(), "{im}");
            let value = c(-2.5, im).digamma();
            assert!(value.re.is_finite() && value.im.is_finite(), "{im}");
        }
    }
}
