//! gamma.rs
//!
//! f64 / F106 の、複素数引数の Gamma 関数と Digamma 関数
//!
//! 実軸の近くでは 1 / Γ(z) の Taylor 展開、それ以外では漸近展開を使う.
//! どちらも、漸化式で展開を使える範囲に移してから計算する
//! 参考： shikino, https://slpr.sakura.ne.jp/qp/

#![allow(clippy::excessive_precision, reason = "係数や期待値を、文献や mpmath の出力の桁数のまま書くため")]

use num_complex::Complex;
use num_traits::{
    One,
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
}

pub(crate) trait Digamma {
    fn digamma(&self) -> Self;
}

/// 1 / Γ(1 + w) の Taylor 展開の係数
///
/// value = hi + lo (相対誤差 1e-32 以下)
#[allow(clippy::approx_constant, reason = "上位・下位の組で1つの値を表すため")]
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

/// Bernoulli-related Stirling coefficients
///
/// B₂/(2·1),
/// B₄/(4·3),
/// ...
const STIRLING_BERNOULLI: [(f64, f64); ASYMPTOTIC_COEFS] = [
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
];

/// ln(2π) / 2
const HALF_LN_TAU: (f64, f64) = (0.9189385332046728, -3.8782941580672414e-17);

/// 漸近展開の係数の数
const ASYMPTOTIC_COEFS: usize = 18;

/// 級数の係数表
struct Coefs<T> {
    /// 1 / Γ(1 + w) = Σ c_k w^k (k = 0, 1, ...) の c_k
    inv_gamma: [T; 50],
    /// その導関数の係数 (k + 1) c_(k+1)
    inv_gamma_derivative: [T; 50],
    /// B_2k / (2k (2k - 1)) (k = 1, 2, ...). B_2k はベルヌーイ数
    stirling: [T; ASYMPTOTIC_COEFS],
    /// B_2k / 2k (k = 1, 2, ...)
    digamma: [T; ASYMPTOTIC_COEFS],
}

impl<T> Coefs<T> {
    fn new(from_f106: impl Fn(F106) -> T) -> Self {
        let inv_gamma = INV_GAMMA_COEF.map(|(hi, lo)| F106::new_add(hi, lo));
        let stirling = STIRLING_BERNOULLI.map(|(hi, lo)| F106::new_add(hi, lo));
        Self {
            inv_gamma_derivative: std::array::from_fn(|k| {
                from_f106(inv_gamma.get(k + 1).map_or(F106::zero(), |c| *c * F106::from_f64((k + 1) as f64)))
            }),
            digamma: std::array::from_fn(|k| from_f106(stirling[k] * F106::from_f64((2 * k + 1) as f64))),
            inv_gamma: inv_gamma.map(&from_f106),
            stirling: stirling.map(&from_f106),
        }
    }
}

/// Gamma 関数と Digamma 関数を計算するために、精度ごとに決める値
trait GammaReal: RealMath + Copy + 'static {
    /// 漸近展開を使える |z| の下限
    const MIN_NORM: f64;

    /// 漸近展開の項数. |z| >= MIN_NORM で、誤差が精度の限界より小さくなるように選ぶ
    const ASYMPTOTIC_TERMS: usize;

    /// Taylor 展開の (|w|^2 の上限, 項数). 項数は偶数であること
    const TAYLOR_TERMS: &'static [(f64, usize)];

    /// Taylor 展開を使う |Im(z)| の上限
    const TAYLOR_MAX_IM: f64;

    fn coefs() -> &'static Coefs<Self>;

    /// self * a + b
    fn mul_add(self, a: Self, b: Self) -> Self;
}

impl GammaReal for f64 {
    const MIN_NORM: f64 = 7.2;
    const ASYMPTOTIC_TERMS: usize = 10;
    const TAYLOR_TERMS: &'static [(f64, usize)] = &[(0.18, 18), (1.18, 26), (3.2, 34), (6.5, 42)];
    const TAYLOR_MAX_IM: f64 = 2.5;

    fn coefs() -> &'static Coefs<Self> {
        static COEFS: Lazy<Coefs<f64>> = Lazy::new(|| Coefs::new(F106::to_f64));
        &COEFS
    }

    fn mul_add(self, a: Self, b: Self) -> Self { f64::mul_add(self, a, b) }
}

impl GammaReal for F106 {
    const MIN_NORM: f64 = 15.7;
    const ASYMPTOTIC_TERMS: usize = 18;
    const TAYLOR_TERMS: &'static [(f64, usize)] = &[(0.38, 34), (0.7, 38), (1.19, 42), (1.76, 46), (2.08, 50)];
    const TAYLOR_MAX_IM: f64 = 1.35;

    fn coefs() -> &'static Coefs<Self> {
        static COEFS: Lazy<Coefs<F106>> = Lazy::new(|| Coefs::new(|c| c));
        &COEFS
    }

    fn mul_add(self, a: Self, b: Self) -> Self { self * a + b }
}

/// 漸化式の代わりに相反公式を使う、実部の上限. 実部がこれより小さいと、漸化式の回数が多くなる
const REFLECTION_MAX_RE: f64 = -20.0;

/// Taylor 展開を使う |Re(z)| の上限
const TAYLOR_MAX_RE: f64 = 20.0;

/// 係数が実数の多項式 Σ c_k z^k を計算する. 係数の数は偶数であること
///
/// Horner 法では1項ごとに複素数の乗算が必要になる. 係数が実数なら、
/// b_k = c_k + 2 Re(z) b_(k+1) - |z|^2 b_(k+2) という実数だけの漸化式で計算できる (Goertzel 法).
/// さらに、偶数次と奇数次を z^2 の多項式に分けて、並列に計算する
fn real_polynomial<T: GammaReal>(coefs: &[T], z: Complex<T>) -> Complex<T> {
    let (coefs, _) = coefs.as_chunks::<2>();
    let y = z * z;
    let double_re = y.re + y.re;
    let minus_norm = -(y.re * y.re + y.im * y.im);

    let mut b1 = [T::zero(); 2];
    let mut b2 = [T::zero(); 2];
    for c in coefs[1..].iter().rev() {
        let b0 = std::array::from_fn(|i| double_re.mul_add(b1[i], minus_norm.mul_add(b2[i], c[i])));
        b2 = b1;
        b1 = b0;
    }
    let [even, odd] = std::array::from_fn(|i| Complex::new(
        y.re.mul_add(b1[i], minus_norm.mul_add(b2[i], coefs[0][i])),
        y.im * b1[i],
    ));
    even + z * odd
}

/// Taylor 展開に必要な項数
fn taylor_terms<T: GammaReal>(w: Complex<T>) -> usize {
    let norm_sqr = w.re.to_f64().powi(2) + w.im.to_f64().powi(2);
    T::TAYLOR_TERMS.iter()
        .find(|(limit, _)| norm_sqr <= *limit)
        .or(T::TAYLOR_TERMS.last())
        .map_or(0, |(_, terms)| *terms)
}

/// z + x
fn add_real<T: GammaReal>(z: Complex<T>, x: f64) -> Complex<T> {
    Complex::new(z.re + T::from_f64(x), z.im)
}

/// 実部に最も近い整数 n と、 w = z - n を求める
///
/// 極の近くでは、z のまま計算すると丸め誤差が拡大されるので、誤差なしで求められる w を使う
fn split_nearest_integer<T: GammaReal>(z: Complex<T>) -> (f64, Complex<T>) {
    let n = z.re.to_f64().round();
    (n, add_real(z, -n))
}

/// z, z + 1, ..., z + count - 1 を、和が等しい2つずつの組にする
///
/// (z + k)(z + count - 1 - k) = c^2 - h^2 (c は中央の値、 h は中央からの距離) となる.
/// count が奇数の場合は、最後の1つを別に返す
struct Pairs<T> {
    center: Complex<T>,
    center_sqr: Complex<T>,
    count: u32,
    last: Option<Complex<T>>,
}

impl<T: GammaReal> Pairs<T> {
    fn new(z: Complex<T>, count: u32) -> Self {
        let last = (count % 2 == 1).then(|| add_real(z, (count - 1) as f64));
        let count = count / 2;
        let center = add_real(z, count as f64 - 0.5);
        Self { center, center_sqr: center * center, count, last }
    }

    /// 組ごとの積
    fn products(&self) -> impl Iterator<Item = Complex<T>> {
        (0..self.count).map(|k| {
            let h = k as f64 + 0.5;
            add_real(self.center_sqr, -h * h)
        })
    }
}

/// z (z + 1) ... (z + count - 1)
fn rising_product<T: GammaReal>(z: Complex<T>, count: u32) -> Complex<T> {
    let pairs = Pairs::new(z, count);
    let first = pairs.last.unwrap_or(Complex::one());
    pairs.products().fold(first, |product, pair| product * pair)
}

/// 1/z + 1/(z + 1) + ... + 1/(z + count - 1) を、(分子, 分母) で求める
///
/// 除算は遅いので、通分して最後の1回だけにする
fn reciprocal_sum<T: GammaReal>(z: Complex<T>, count: u32) -> (Complex<T>, Complex<T>) {
    let pairs = Pairs::new(z, count);
    let (numerator, denominator) = pairs.products()
        .fold((Complex::<T>::zero(), Complex::<T>::one()), |(n, d), pair| (n * pair + d, d * pair));
    // 1/(c - h) + 1/(c + h) = 2c / (c^2 - h^2)
    let numerator = numerator * (pairs.center + pairs.center);
    match pairs.last {
        Some(last) => (numerator * last + denominator, denominator * last),
        None => (numerator, denominator),
    }
}

/// 漸化式を使わずに、漸近展開を使えるかどうか
///
/// 誤差は負の実軸に近いほど大きくなるので、左半平面では虚部だけで判定する
fn is_asymptotic<T: GammaReal>(re: f64, im: f64) -> bool {
    im.abs() >= T::MIN_NORM || (re >= 0.0 && re * re + im * im >= T::MIN_NORM * T::MIN_NORM)
}

/// 漸近展開を使えるようにするために、z に 1 を足す回数
fn shift_count<T: GammaReal>(re: f64, im: f64) -> u32 {
    let min_re = (T::MIN_NORM * T::MIN_NORM - im * im).max(0.0).sqrt();
    // NaN の場合は 0 になる
    (min_re - re).ceil().max(0.0) as u32
}

/// ln Γ(z) = (z - 1/2) ln z - z + ln(2π) / 2 + Σ B_2k / (2k (2k - 1) z^(2k - 1))
fn ln_gamma<T: GammaReal>(z: Complex<T>) -> Complex<T> {
    let z_inv = Complex::<T>::one() / z;
    let series = real_polynomial(&T::coefs().stirling[..T::ASYMPTOTIC_TERMS], z_inv * z_inv) * z_inv;
    let half_ln_tau = T::from_f64(HALF_LN_TAU.0) + T::from_f64(HALF_LN_TAU.1);
    add_real(z, -0.5) * ComplexMath::ln(z) - z + series + half_ln_tau
}

fn gamma<T: GammaReal>(z: Complex<T>) -> Complex<T> {
    let (re, im) = (z.re.to_f64(), z.im.to_f64());

    if im.abs() <= T::TAYLOR_MAX_IM && re.abs() <= TAYLOR_MAX_RE {
        let (n, w) = split_nearest_integer(z);
        let inv_gamma = real_polynomial(&T::coefs().inv_gamma[..taylor_terms(w)], w);
        return if n >= 1.0 {
            // Γ(w + n) = (w + 1) ... (w + n - 1) Γ(w + 1)
            rising_product(add_real(w, 1.0), n as u32 - 1) / inv_gamma
        } else if w.is_zero() {
            Complex::new(T::one() / T::zero(), T::zero())
        } else {
            // Γ(w + n) = Γ(w + 1) / {w (w - 1) ... (w + n)}
            Complex::<T>::one() / (inv_gamma * w * rising_product(add_real(w, n), -n as u32))
        };
    }

    if is_asymptotic::<T>(re, im) {
        return ComplexMath::exp(ln_gamma(z));
    }

    if re < REFLECTION_MAX_RE {
        // Γ(z) = π / (sin(πz) Γ(1 - z)), sin(πz) = (-1)^n sin(πw)
        let (n, w) = split_nearest_integer(z);
        if w.is_zero() {
            return Complex::new(T::one() / T::zero(), T::zero());
        }
        let is_odd = (n * 0.5).fract() != 0.0;
        let sin = ComplexMath::sin(w * if is_odd { -T::pi() } else { T::pi() });
        // Γ(1 - z) がオーバーフローしても 0 になるように、逆数を直接求める
        return ComplexMath::exp(-ln_gamma(add_real(-z, 1.0))) * T::pi() / sin;
    }

    let count = shift_count::<T>(re, im);
    ComplexMath::exp(ln_gamma(add_real(z, count as f64))) / rising_product(z, count)
}

/// ψ(z) = ln z - 1 / 2z - Σ B_2k / (2k z^2k)
fn asymptotic_digamma<T: GammaReal>(z: Complex<T>) -> Complex<T> {
    let z_inv = Complex::<T>::one() / z;
    let z2_inv = z_inv * z_inv;
    let series = real_polynomial(&T::coefs().digamma[..T::ASYMPTOTIC_TERMS], z2_inv) * z2_inv;
    ComplexMath::ln(z) - z_inv * T::from_f64(0.5) - series
}

fn digamma<T: GammaReal>(z: Complex<T>) -> Complex<T> {
    let (re, im) = (z.re.to_f64(), z.im.to_f64());

    if im.abs() <= T::TAYLOR_MAX_IM && re.abs() <= TAYLOR_MAX_RE {
        // ψ(w + 1) = -r'(w) / r(w), r(w) = 1 / Γ(w + 1)
        let (n, w) = split_nearest_integer(z);
        let coefs = T::coefs();
        // 導関数は収束が遅いので、項数を増やす
        let terms = taylor_terms(w);
        let derivative_terms = (terms + 4).min(coefs.inv_gamma_derivative.len());
        let numerator = real_polynomial(&coefs.inv_gamma_derivative[..derivative_terms], w);
        let denominator = real_polynomial(&coefs.inv_gamma[..terms], w);
        return if n >= 1.0 {
            // ψ(w + n) = ψ(w + 1) + 1/(w + 1) + ... + 1/(w + n - 1)
            let (sum, product) = reciprocal_sum(add_real(w, 1.0), n as u32 - 1);
            (sum * denominator - numerator * product) / (denominator * product)
        } else {
            // ψ(w + n) = ψ(w + 1) - 1/w - 1/(w - 1) - ... - 1/(w + n)
            let (sum, product) = reciprocal_sum(add_real(w, n), -n as u32);
            let (sum, product) = (sum * w + product, product * w);
            -(sum * denominator + numerator * product) / (denominator * product)
        };
    }

    if is_asymptotic::<T>(re, im) {
        return asymptotic_digamma(z);
    }

    if re < REFLECTION_MAX_RE {
        // ψ(z) = ψ(1 - z) - π cot(πz)
        let (_, w) = split_nearest_integer(z);
        let (sin, cos) = ComplexMath::sin_cos(w * T::pi());
        return asymptotic_digamma(add_real(-z, 1.0)) - cos * T::pi() / sin;
    }

    let count = shift_count::<T>(re, im);
    let (sum, product) = reciprocal_sum(z, count);
    asymptotic_digamma(add_real(z, count as f64)) - sum / product
}

macro_rules! impl_gamma {
    ($($t:ty),*) => {
        $(
            impl Gamma for Complex<$t> {
                fn gamma(&self) -> Self { gamma(*self) }
            }

            impl Digamma for Complex<$t> {
                fn digamma(&self) -> Self { digamma(*self) }
            }
        )*
    };
}
impl_gamma!(f64, F106);

impl Gamma for ComplexF106 {
    fn gamma(&self) -> Self { Self(self.0.gamma()) }
}

impl Digamma for ComplexF106 {
    fn digamma(&self) -> Self { Self(self.0.digamma()) }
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

#[cfg(test)]
mod gamma_dd_tests {
    use super::*;
    use formulac::core::Real;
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

        assert!(result.re.to_f64().is_infinite());
    }

    #[test]
    fn gamma_negative_integer_is_inf() {
        let z = c(-3.0, 0.0);

        let result = z.gamma();

        assert!(result.re.to_f64().is_infinite());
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
            -std::f64::consts::EULER_GAMMA,
            0.0,
        );

        approx_eq(z.digamma(), expected);
    }

    #[test]
    fn test_digamma_half() {
        // ψ(1/2) = -γ - 2ln2
        let z = Complex::new(0.5, 0.0);

        let expected = Complex::new(
            -std::f64::consts::EULER_GAMMA - 2.0 * std::f64::consts::LN_2,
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
            h4 - std::f64::consts::EULER_GAMMA,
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

#[cfg(test)]
mod digamma_f106_tests {
    use std::str::FromStr;
    use crate::multi_precision::twofloat::F106;

    use super::*;
    use formulac::core::Real;
    use num_complex::Complex;

    const EPSILON: f64 = 1e-13;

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
    use crate::multi_precision::{
        F256,
        WrappedComplex,
    };
    use crate::precision::convert_real;
    use formulac::core::ComplexNum;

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
        assert_close(c(20.0, 0.0).gamma(), c(121645100408832000.0, 0.0), "gamma(20), taylor");
        assert_close(ComplexMath::exp(ln_gamma(c(20.0, 0.0))), c(121645100408832000.0, 0.0), "gamma(20), stirling");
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

    /// 計算方法の異なる F256 の値を基準にして、相対誤差を求める
    ///
    /// ψ は零点を持つので、 |ψ| < 1 では絶対誤差にする
    fn errors<T: GammaReal>(z: Complex<T>) -> (f64, f64) {
        let exact = |z: Complex<T>| WrappedComplex(Complex::new(convert_real::<T, F256>(&z.re), convert_real(&z.im)));
        let (gamma_exact, digamma_exact) = (exact(z).gamma(), exact(z).digamma());
        (
            ((exact(gamma(z)) - gamma_exact).abs() / gamma_exact.abs()).to_f64(),
            (exact(digamma(z)) - digamma_exact).abs().to_f64() / digamma_exact.abs().to_f64().max(1.0),
        )
    }

    /// 計算方法の切り替わる境界を含む格子点で、誤差を確かめる
    fn check_against_f256<T: GammaReal>() {
        let boundaries = [T::TAYLOR_MAX_IM, T::MIN_NORM].map(|im| [im - 1e-9, im + 1e-9]);
        let ims = [0.0, 1e-9, 0.4, -0.9, 3.7, -6.0, 12.5, 40.0, -300.0].into_iter().chain(boundaries.into_iter().flatten());
        for im in ims {
            for i in -130..=130 {
                let re = i as f64 * 0.237;
                let z = Complex::new(T::from_f64(re) / T::from_f64(1.1), T::from_f64(im));
                if z.is_zero() {
                    continue;
                }
                // ln Γ(z) の丸め誤差が、そのまま Γ(z) の相対誤差になる
                let ln_gamma = z.re.to_f64().hypot(im).max(1.0) * 6.0;
                let (gamma, digamma) = errors(z);
                assert!(gamma <= 4.0 * T::EPSILON * ln_gamma, "gamma({re}, {im}): {gamma:e}");
                assert!(digamma <= 16.0 * T::EPSILON, "digamma({re}, {im}): {digamma:e}");
            }
        }
    }

    #[test]
    fn f64_agrees_with_f256() { check_against_f256::<f64>(); }

    #[test]
    fn f106_agrees_with_f256() { check_against_f256::<F106>(); }

    /// 極に近い点でも、極からの距離の丸め誤差が拡大されないこと
    #[test]
    fn errors_do_not_grow_near_poles() {
        fn check<T: GammaReal>() {
            for pole in [0.0, -1.0, -3.0, -20.0, -21.0, -50.0] {
                for distance in [1e-3, -1e-6, 1e-12] {
                    let z = Complex::new(T::from_f64(pole) + T::from_f64(distance), T::from_f64(distance));
                    let (gamma, digamma) = errors(z);
                    assert!(gamma <= 1000.0 * T::EPSILON, "gamma({pole} + {distance}): {gamma:e}");
                    assert!(digamma <= 16.0 * T::EPSILON, "digamma({pole} + {distance}): {digamma:e}");
                }
            }
        }
        check::<f64>();
        check::<F106>();
    }

    #[test]
    fn gamma_is_infinite_at_poles() {
        for pole in [0.0, -1.0, -20.0, -21.0, -1000.0] {
            assert_eq!(Complex::new(pole, 0.0).gamma().re, f64::INFINITY, "f64: {pole}");
            assert!(!c(pole, 0.0).gamma().re.is_finite(), "F106: {pole}");
        }
    }

    /// Γ(z) が f64 の範囲より小さくなる場合は、 0 になること
    #[test]
    fn gamma_underflows_to_zero() {
        for (re, im) in [(-200.5, 0.3), (-1000.2, -2.0), (3.0, 600.0)] {
            assert!(Complex::new(re, im).gamma().is_zero(), "f64: {re}, {im}");
            assert!(c(re, im).gamma().is_zero(), "F106: {re}, {im}");
        }
    }
}
