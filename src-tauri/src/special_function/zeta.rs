//! zeta.rs
//!
//! 複素数引数の Riemann ゼータ関数 ζ(s) と、その導関数
//!
//! ζ(s) と ζ'(s) は計算の大半が共通なので、常に同時に計算し、直前の結果を再利用する.
//!  - Re(s) >= 0 では Euler-Maclaurin 展開、 Re(s) < 0 では関数等式を使う
//!  - f64 では、よく使う範囲を Taylor 展開の表で計算する. 表の係数は、必要になったときに F106 で計算する

use formulac::core::ComplexNum;
use num_complex::Complex;
use num_traits::{
    One,
    Zero,
};
use once_cell::sync::Lazy;
use std::cell::Cell;
use std::f64::consts::TAU;

use super::beta::{
    shift_count,
    sin_cos_pi,
    Asymptotic,
};
use super::gamma_big::{
    resize,
    BERNOULLI,
};
use crate::multi_precision::{
    big_float::{
        BigFloat,
        Wide,
    },
    CalcComplex,
    ComplexF106,
    ComplexMath,
    RealMath,
    WrappedComplex,
    F106,
};
use crate::precision::convert_real;

pub(crate) trait Zeta: Sized {
    /// (ζ(s), ζ'(s))
    fn zeta_pair(self) -> (Self, Self);

    fn zeta(self) -> Self { self.zeta_pair().0 }
    fn zeta_derivative(self) -> Self { self.zeta_pair().1 }
}

/// (ζ(s), ζ'(s))
type Pair<T> = (Complex<T>, Complex<T>);

/// Euler-Maclaurin 展開を使う |Im(s)| の上限
///
/// 計算量が |Im(s)| に比例するので、ニュートン法で遠くに飛んだ点の計算が終わらなくなるのを防ぐ
const MAX_IM: f64 = 1.0e5;

/// 級数 Σ n^-s の項数の上限. |Im(s)| <= MAX_IM なら、F512 でも 9 万項程度に収まる
const MAX_TERMS: usize = 1 << 17;

/// n の最小の素因数. n が素数なら 0
static SMALLEST_FACTORS: Lazy<Vec<u32>> = Lazy::new(|| {
    let mut factors = vec![0; MAX_TERMS + 1];
    for p in (2..).take_while(|p| p * p <= MAX_TERMS) {
        if factors[p] != 0 {
            continue;
        }
        for multiple in (p * p..=MAX_TERMS).step_by(p) {
            if factors[multiple] == 0 {
                factors[multiple] = p as u32;
            }
        }
    }
    factors
});

/// Euler-Maclaurin 展開の補正項の数の目安: min(base + growth * √|Im(s)|, max)
///
/// 級数の項数との合計の計算量が小さくなるように、精度ごとに決める
struct CorrectionTerms {
    base: f64,
    growth: f64,
    max: f64,
}

struct Constants<T> {
    /// 必要なビット数
    bits: f64,
    /// ln n (n = 0, 1, ...). 0 番目は使わない
    ln: Vec<T>,
    ln_tau: T,
    /// B_2k / (2k)! (k = 1, 2, ...). B_2k はベルヌーイ数
    corrections: Vec<T>,
}

impl<T: Asymptotic> Constants<T> {
    fn new() -> Self {
        /// 対数を保持しておく整数の数. |Im(s)| が大きくない限り、級数の項数はこれより少ない
        const LN_COUNT: usize = 1024;

        // (2k - 1)!
        let mut factorial = Wide::one();
        let corrections = BERNOULLI.iter().enumerate()
            .map(|(i, &bernoulli)| {
                if i > 0 {
                    factorial *= Wide::from_f64((2 * i * (2 * i + 1)) as f64);
                }
                convert_real(&(bernoulli / factorial))
            })
            .collect();
        Self {
            bits: 2.0 - T::EPSILON.log2(),
            ln: (0..LN_COUNT).map(|n| T::from_f64(n as f64).ln()).collect(),
            ln_tau: T::tau().ln(),
            corrections,
        }
    }
}

/// ゼータ関数を計算するために、精度ごとに決める値
trait ZetaReal: Asymptotic {
    const CORRECTION_TERMS: CorrectionTerms;

    fn constants() -> &'static Constants<Self>;
}

macro_rules! impl_zeta_real {
    ($($t:ty => ($base:literal, $growth:literal, $max:literal)),*) => {
        $(
            impl ZetaReal for $t {
                const CORRECTION_TERMS: CorrectionTerms = CorrectionTerms { base: $base, growth: $growth, max: $max };

                fn constants() -> &'static Constants<Self> {
                    static CONSTANTS: Lazy<Constants<$t>> = Lazy::new(Constants::new);
                    &CONSTANTS
                }
            }
        )*
    };
}
impl_zeta_real!(
    f64 => (11.0, 1.2, 30.0),
    F106 => (22.0, 1.5, 50.0),
    BigFloat<5> => (60.0, 2.0, 110.0),
    BigFloat<9> => (110.0, 0.0, 110.0)
);

fn scale<T: Asymptotic>(z: Complex<T>, factor: T) -> Complex<T> {
    Complex::new(z.re * factor, z.im * factor)
}

fn from_real<T: Asymptotic>(re: T) -> Complex<T> {
    Complex::new(re, T::zero())
}

/// |Re(z)| + |Im(z)|. 級数を打ち切る判定に使うので、|z| より速く計算できるもので済ませる
fn norm_l1<T: Asymptotic>(z: &Complex<T>) -> f64 {
    z.re.to_f64().abs() + z.im.to_f64().abs()
}

fn nan_pair<T: Asymptotic>() -> Pair<T> {
    let nan = T::from_f64(f64::NAN);
    (Complex::new(nan, nan), Complex::new(nan, nan))
}

/// 級数 Σ n^-s の計算方法
enum Series {
    /// n 番目の項までの和に、Euler-Maclaurin 展開の補正を加える
    Corrected(usize),
    /// 残りの項を無視できるので、n 番目の項の手前までの和をそのまま使う
    Direct(usize),
}

/// # 級数の項数を決める
///
/// ## Returns
/// 項数が多すぎて計算できない場合は None
fn choose_series<T: ZetaReal>(re: f64, im: f64) -> Option<Series> {
    /// これより実部が小さいと、級数の収束が遅く、必ず補正が必要になる
    const DIRECT_MIN_RE: f64 = 3.0;

    let bits = T::constants().bits;

    // k 個の補正項の次の項は 2 |s (s + 1) ... (s + 2k)| / (2πn)^2k 程度なので、
    // |s|, |s + 1|, ... の2乗平均平方根を使って、この値が 2^-bits になる n を求める
    let CorrectionTerms { base, growth, max } = T::CORRECTION_TERMS;
    let k = (base + growth * im.abs().sqrt()).min(max);
    let mean_norm = ((re.max(0.0) + k).powi(2) + im * im + k * k / 3.0).sqrt();
    let corrected = (mean_norm * (bits / (2.0 * k)).exp2() / TAU).ceil().max(2.0);

    // ζ'(s) は 2^-s 程度まで小さくなるので、(n / 2)^-s と比べて無視できる項を省く
    let direct = if re > DIRECT_MIN_RE { (2.0 * (bits / (re - 1.0)).exp2()).ceil() + 1.0 } else { f64::INFINITY };

    if direct <= corrected.min(MAX_TERMS as f64) {
        Some(Series::Direct(direct as usize))
    } else {
        (im.abs() <= MAX_IM).then_some(Series::Corrected(corrected as usize))
    }
}

/// # n^-s と ln n (n = 0, 1, ..., terms.len() - 1) を求める. 0 番目は使わない
fn fill_terms<T: ZetaReal>(s: Complex<T>, terms: &mut [(Complex<T>, T)]) {
    let ln_table = &T::constants().ln;
    terms[1] = (Complex::one(), T::zero());
    for (n, &factor) in SMALLEST_FACTORS[..terms.len()].iter().enumerate().skip(2) {
        let factor = factor as usize;
        terms[n] = if factor == 0 {
            let ln = ln_table.get(n).copied().unwrap_or_else(|| T::from_f64(n as f64).ln());
            (ComplexMath::exp(-scale(s, ln)), ln)
        } else {
            // 指数関数の計算は遅いので、素数だけで行い、合成数は積で求める
            let ((x, ln_x), (y, ln_y)) = (terms[factor], terms[n / factor]);
            (x * y, ln_table.get(n).copied().unwrap_or_else(|| ln_x + ln_y))
        };
    }
}

/// # Re(s) >= 0 と原点の近くで、ζ(s) と ζ'(s) を求める
///
/// ζ(s) = Σ_(m<n) m^-s + n^-s { 1/2 + n / (s - 1) + Σ_k B_2k / (2k)! s (s + 1) ... (s + 2k - 2) / n^(2k - 1) }
fn zeta_right_half<T: ZetaReal>(s: Complex<T>) -> Pair<T> {
    /// 項数がこれより少なければ、メモリを確保せずに計算する
    const STACK_TERMS: usize = 64;

    let Some(series) = choose_series::<T>(s.re.to_f64(), s.im.to_f64()) else {
        return nan_pair();
    };
    let (Series::Corrected(n) | Series::Direct(n)) = series;

    let mut stack = [(Complex::zero(), T::zero()); STACK_TERMS];
    let mut heap = Vec::new();
    let terms = if n < STACK_TERMS {
        &mut stack[..=n]
    } else {
        heap.resize(n + 1, (Complex::zero(), T::zero()));
        &mut heap[..]
    };
    fill_terms(s, terms);

    // 丸め誤差を減らすために、小さい項から順に加える
    let (sum, ln_sum) = terms[1..n].iter().rev()
        .fold((Complex::<T>::zero(), Complex::<T>::zero()), |(sum, ln_sum), &(power, ln)| {
            (sum + power, ln_sum + scale(power, ln))
        });
    if let Series::Direct(_) = series {
        return (sum, -ln_sum);
    }

    let (power, ln_n) = terms[n];
    let (correction, derivative) = correction(s, T::from_f64(n as f64));
    (
        sum + power * correction,
        power * (derivative - scale(correction, ln_n)) - ln_sum,
    )
}

/// # Euler-Maclaurin 展開の { } の中と、その導関数を求める
fn correction<T: ZetaReal>(s: Complex<T>, n: T) -> Pair<T> {
    let one = Complex::<T>::one();
    let n_inv = T::one() / n;
    let n2_inv = n_inv * n_inv;

    let pole = one / (s - one);
    let mut sum = scale(pole, n) + from_real(T::from_f64(0.5));
    let mut derivative = -scale(pole * pole, n);

    // s (s + 1) ... (s + 2k - 2) / n^(2k - 1) と、その導関数
    let mut product = scale(s, n_inv);
    let mut product_derivative = from_real(n_inv);
    for (i, &coefficient) in T::constants().corrections.iter().enumerate() {
        let term = scale(product, coefficient);
        let term_derivative = scale(product_derivative, coefficient);
        sum += term;
        derivative += term_derivative;
        // NaN の場合も終わる
        let is_significant = norm_l1(&term) > 0.25 * T::EPSILON * norm_l1(&sum)
            || norm_l1(&term_derivative) > 0.25 * T::EPSILON * norm_l1(&derivative);
        if !is_significant {
            break;
        }
        // (s + m)(s + m + 1) / n^2 と、その導関数 (2s + 2m + 1) / n^2
        let a = s + from_real(T::from_f64((2 * i + 1) as f64));
        let b = a + one;
        let factor = scale(a * b, n2_inv);
        product_derivative = product_derivative * factor + product * scale(a + b, n2_inv);
        product *= factor;
    }
    (sum, derivative)
}

/// # 実部が正の z について、 (ln Γ(z + m), Γ(z + m) / Γ(z), ψ(z)) を求める. m は漸近展開を使うための移動量
fn gamma_parts<T: ZetaReal>(z: Complex<T>) -> (Complex<T>, Complex<T>, Complex<T>) {
    let one = Complex::<T>::one();
    let half = T::from_f64(0.5);

    // z (z + 1) ... (z + m - 1) と、その導関数
    let (mut product, mut derivative) = (one, Complex::<T>::zero());
    let mut q = z;
    for _ in 0..shift_count(&z) {
        derivative = derivative * q + product;
        product *= q;
        q += one;
    }

    let coefficients = T::coefficients();
    let ln_q = ComplexMath::ln(q);
    let q_inv = one / q;
    let q2_inv = q_inv * q_inv;
    let mut power = one;
    let (mut ln_gamma, mut digamma) = (Complex::<T>::zero(), Complex::<T>::zero());
    for (&a, &b) in coefficients.ln_gamma.iter().zip(&coefficients.digamma) {
        power *= q2_inv;
        let term = scale(power, b);
        ln_gamma += scale(power, a);
        digamma += term;
        // ψ(q) は 1 以上の大きさなので、絶対誤差で判定してよい. NaN の場合も終わる
        let is_significant = norm_l1(&term) > 0.25 * T::EPSILON;
        if !is_significant {
            break;
        }
    }

    // ln Γ(q) = (q - 1/2) ln q - q + ln(2π) / 2 + Σ B_2k / (2k (2k - 1) q^(2k - 1))
    let half_ln_tau = T::constants().ln_tau * half;
    let ln_gamma = (q - from_real(half)) * ln_q - q + from_real(half_ln_tau) + q * ln_gamma;
    // ψ(q) = ln q - 1 / 2q - Σ B_2k / (2k q^2k)
    let digamma = ln_q - scale(q_inv, half) - digamma;
    (ln_gamma, product, digamma - derivative / product)
}

/// # Re(s) < 0 で、関数等式 ζ(s) = 2 (2π)^(s - 1) sin(πs/2) Γ(1 - s) ζ(1 - s) から、ζ(s) と ζ'(s) を求める
fn zeta_left_half<T: ZetaReal>(s: Complex<T>) -> Pair<T> {
    let half = T::from_f64(0.5);
    let ln_tau = T::constants().ln_tau;
    let w = Complex::<T>::one() - s;

    let (zeta, zeta_derivative) = zeta_right_half(w);
    let (ln_gamma, shift, digamma) = gamma_parts(w);
    let (sin, cos) = sin_cos_pi(scale(s, half));

    // |Im(s)| が大きいと、sin はオーバーフローし Γ は 0 になるので、指数をまとめてから計算する
    let factor = scale(ComplexMath::exp(ln_gamma - scale(w, ln_tau) + sin.exponent), T::from_f64(2.0)) / shift;
    // 自明な零点で発散する cot(πs/2) が現れないように、sin(πs/2) を掛けた形で微分する
    let bracket = (from_real(ln_tau) - digamma) * zeta - zeta_derivative;
    (
        factor * sin.factor * zeta,
        factor * (scale(cos.factor * zeta, T::pi() * half) + sin.factor * bracket),
    )
}

fn zeta<T: ZetaReal>(s: Complex<T>) -> Pair<T> {
    /// 原点の近くでは、関数等式の ζ(1 - s) の極が打ち消し合って桁落ちするので、関数等式を使わない
    const REFLECTION_MIN_NORM: f64 = 0.5;

    let (re, im) = (s.re.to_f64(), s.im.to_f64());
    if !(re.is_finite() && im.is_finite()) {
        return nan_pair();
    }
    if s.im.is_zero() && s.re.is_one() {
        let infinity = from_real(T::one() / T::zero());
        return (infinity, -infinity);
    }
    if re < 0.0 && re * re + im * im > REFLECTION_MIN_NORM * REFLECTION_MIN_NORM {
        zeta_left_half(s)
    } else {
        zeta_right_half(s)
    }
}

/// f64 で使う Taylor 展開の表
///
/// 複素平面を1辺 1 の正方形に分け、その中心で展開する. ζ(conj(s)) = conj(ζ(s)) なので、虚部が負の範囲は持たない
mod table {
    use formulac::core::Real;
    use num_complex::Complex;
    use num_traits::{
        One,
        Zero,
    };
    use std::sync::OnceLock;

    use super::{
        scale,
        zeta,
        Pair,
    };
    use crate::multi_precision::{
        RealMath,
        F106,
    };

    type C64 = Complex<f64>;

    /// 表を使う範囲. 正方形の中心の座標で表す
    pub(super) const MIN_RE: i32 = -24;
    pub(super) const MAX_RE: i32 = 12;
    pub(super) const MAX_IM: i32 = 64;

    const COLUMNS: usize = (MAX_RE - MIN_RE + 1) as usize;
    const ROWS: usize = MAX_IM as usize + 1;

    /// 展開の項数
    const TERMS: usize = 24;

    /// 正方形の中心で展開した ζ(s)
    pub(super) struct Expansion {
        coefficients: [C64; TERMS],
        /// 極が近い場合は、収束を速くするために、 ζ(s) の代わりに ζ(s) - 1 / (s - 1) を展開する
        excludes_pole: bool,
    }

    static EXPANSIONS: [OnceLock<Box<Expansion>>; COLUMNS * ROWS] = [const { OnceLock::new() }; COLUMNS * ROWS];

    impl Expansion {
        fn new(re: i32, im: i32) -> Self {
            /// 円周上で ζ(s) を計算する点の数. この数だけ先の係数が誤差になるので、項数より十分多くする
            const SAMPLES: usize = 48;
            /// 円の半径
            const RADIUS: f64 = 1.5;
            /// 極までの距離がこれ以下なら、極を除いて展開する
            const POLE_MAX_DISTANCE: f64 = 6.0;

            let center = Complex::new(F106::from_f64(re.into()), F106::from_f64(im.into()));
            let excludes_pole = f64::from(re - 1).hypot(im.into()) <= POLE_MAX_DISTANCE;
            let roots: [Complex<F106>; SAMPLES] = std::array::from_fn(|j| {
                let (sin, cos) = (F106::tau() * F106::from_f64(j as f64) / F106::from_f64(SAMPLES as f64)).sin_cos();
                Complex::new(cos, sin)
            });
            let values = roots.map(|root| {
                let s = center + scale(root, F106::from_f64(RADIUS));
                let value = zeta(s).0;
                if excludes_pole { value - (s - Complex::one()).inv() } else { value }
            });
            // 正則関数の Taylor 係数は、円周上の値のフーリエ係数に等しい (コーシーの積分公式)
            let coefficients = std::array::from_fn(|k| {
                let sum = values.iter().enumerate()
                    .fold(Complex::<F106>::zero(), |sum, (j, &value)| sum + value * roots[j * k % SAMPLES].conj());
                let divisor = SAMPLES as f64 * RADIUS.powi(k as i32);
                Complex::new(sum.re.to_f64() / divisor, sum.im.to_f64() / divisor)
            });
            Self { coefficients, excludes_pole }
        }

        /// # 中心から w だけ離れた点での、多項式の値と導関数を求める
        #[inline]
        fn evaluate(&self, w: C64) -> Pair<f64> {
            /// 中心に近い点で使う、(|w|^2 の上限, 項数)
            const FEWER_TERMS: [(f64, usize); 2] = [(0.04, 15), (0.2, 20)];

            // a * w + b
            let mul_add = |a: C64, b: C64| Complex::new(
                a.re.mul_add(w.re, (-a.im).mul_add(w.im, b.re)),
                a.re.mul_add(w.im, a.im.mul_add(w.re, b.im)),
            );
            let norm_sqr = w.norm_sqr();
            let terms = FEWER_TERMS.iter()
                .find(|(limit, _)| norm_sqr <= *limit)
                .map_or(TERMS, |(_, terms)| *terms);
            self.coefficients[..terms].iter().rev()
                .fold((C64::ZERO, C64::ZERO), |(value, derivative), &c| {
                    (mul_add(value, c), mul_add(derivative, value))
                })
        }
    }

    /// # 表の範囲内の点で、ζ(s) と ζ'(s) を求める. 範囲外なら None
    #[inline]
    pub(super) fn zeta_from_table(s: C64) -> Option<Pair<f64>> {
        let im = s.im.abs();
        let (center_re, center_im) = (s.re.round(), im.round());
        // NaN も範囲外になる
        let is_inside = (f64::from(MIN_RE)..=f64::from(MAX_RE)).contains(&center_re) && center_im <= f64::from(MAX_IM);
        if !is_inside {
            return None;
        }

        let (column, row) = (center_re as i32 - MIN_RE, center_im as i32);
        let expansion = EXPANSIONS[row as usize * COLUMNS + column as usize]
            .get_or_init(|| Box::new(Expansion::new(center_re as i32, row)));
        let (mut value, mut derivative) = expansion.evaluate(Complex::new(s.re - center_re, im - center_im));
        if expansion.excludes_pole {
            let pole = Complex::new(s.re - 1.0, im).inv();
            value += pole;
            derivative -= pole * pole;
        }
        Some(if s.im.is_sign_negative() { (value.conj(), derivative.conj()) } else { (value, derivative) })
    }
}

fn zeta_f64(s: Complex<f64>) -> Pair<f64> {
    let is_pole = s == Complex::ONE;
    if is_pole { None } else { table::zeta_from_table(s) }.unwrap_or_else(|| zeta(s))
}

/// 仮数を M 桁に増やして計算する. 指数関数の引数の丸め誤差が拡大されるので、Gamma 関数と同じく1桁多くする
fn zeta_guarded<const N: usize, const M: usize>(s: Complex<BigFloat<N>>) -> Pair<BigFloat<N>>
where
    BigFloat<M>: ZetaReal,
{
    let (value, derivative) = zeta::<BigFloat<M>>(resize(s));
    (resize(value), resize(derivative))
}

/// 0 の符号も含めて、同じ値かどうかを判定する. 0 の符号は、結果を分岐切断を持つ関数に渡すと影響する
#[inline]
fn is_identical<C: CalcComplex>(lhs: &C, rhs: &C) -> bool {
    lhs == rhs
        && lhs.re().is_sign_negative() == rhs.re().is_sign_negative()
        && lhs.im().is_sign_negative() == rhs.im().is_sign_negative()
}

/// 複素数型 => (ζ(s), ζ'(s)) を求める関数
macro_rules! impl_zeta {
    ($($t:ty => $calculate:expr),*) => {
        $(
            impl Zeta for $t {
                fn zeta_pair(self) -> (Self, Self) {
                    thread_local! {
                        /// 直前の引数と結果. ニュートン法では、同じ引数の ζ(s) と ζ'(s) が続けて必要になる
                        static LAST: Cell<Option<($t, ($t, $t))>> = const { Cell::new(None) };
                    }
                    if let Some((s, pair)) = LAST.get() && is_identical(&s, &self) {
                        return pair;
                    }
                    let (value, derivative) = $calculate(Complex::new(self.re(), self.im()));
                    let pair = (value.into(), derivative.into());
                    LAST.set(Some((self, pair)));
                    pair
                }
            }
        )*
    };
}

impl_zeta!(
    Complex<f64> => zeta_f64,
    ComplexF106 => zeta::<F106>,
    WrappedComplex<BigFloat<4>> => zeta_guarded::<4, 5>,
    WrappedComplex<BigFloat<8>> => zeta_guarded::<8, 9>
);

#[cfg(test)]
mod tests {
    use super::*;
    use crate::multi_precision::{
        F256,
        F512,
    };
    use crate::special_function::gamma::Gamma;
    use formulac::core::Real;
    use rayon::prelude::*;

    type C64 = Complex<f64>;
    type C256 = WrappedComplex<F256>;
    type C512 = WrappedComplex<F512>;

    /// 計算方法の異なる、すべての領域とその境界の両側を含む点
    const POINTS: [(f64, f64); 21] = [
        (0.5, 0.3), (0.2, -0.1), (-0.3, 0.1), (-0.3, 0.45), (-1e-9, 0.7), (1e-9, 0.7), (1.1, 0.0), (0.9, 0.05),
        (0.5, 20.0), (3.01, -7.0), (2.4, 64.4), (2.4, 64.6), (12.4, 3.0), (12.6, 3.0), (60.0, 5.0), (-2.7, 0.0),
        (-24.4, 11.0), (-24.6, 11.0), (-7.3, -90.0), (0.7, 400.0), (-150.2, 40.0),
    ];

    fn c<C: CalcComplex>(re: f64, im: f64) -> C {
        C::from_c64(C64::new(re, im))
    }

    fn parse<C: CalcComplex>(re: &str, im: &str) -> C {
        let real = |s: &str| convert_real::<F512, C::Real>(&s.parse().unwrap());
        C::from_parts(real(re), real(im))
    }

    fn convert<C: CalcComplex, D: CalcComplex>(z: C) -> D {
        D::from_parts(convert_real(&z.re()), convert_real(&z.im()))
    }

    fn error<C: CalcComplex>(actual: C, expected: C) -> f64 {
        ((actual - expected.clone()).abs() / expected.abs()).to_f64()
    }

    /// f64 と F106 では、引数の丸め誤差が、関数の条件数に比例して拡大される
    fn check_against_f512<C: CalcComplex + Zeta + Copy>(s: C, epsilon: f64) {
        let (value, derivative) = s.zeta_pair();
        let exact = convert::<C, C512>(s).zeta_pair();
        let errors = (error(convert(value), exact.0), error(convert(derivative), exact.1));
        // 値が小さい点では絶対誤差になるように、もう一方の大きさも分母に加える
        let (norm, norm_derivative) = (exact.0.to_c64().norm(), exact.1.to_c64().norm());
        let scale = 1.0 + s.to_c64().norm();
        assert!(
            errors.0 * norm <= epsilon * scale * (norm + norm_derivative)
                && errors.1 * norm_derivative <= epsilon * scale * (norm + norm_derivative).min(norm_derivative * 1e3),
            "{s:?}: {errors:?}",
        );
    }

    fn check_known_values<C: CalcComplex + Zeta + Copy>(epsilon: f64) {
        let real = |v: C::Real| C::from_parts(v, C::Real::zero());
        let ratio = |a: f64, b: f64| real(C::Real::from_f64(a) / C::Real::from_f64(b));
        let pi = real(C::Real::pi());
        let check = |actual: C, expected: C, name: &str| {
            let error = error(actual, expected);
            assert!(error < epsilon, "{name}: {error:e}");
        };
        check(c::<C>(2.0, 0.0).zeta(), pi * pi * ratio(1.0, 6.0), "ζ(2)");
        check(c::<C>(4.0, 0.0).zeta(), pi * pi * pi * pi * ratio(1.0, 90.0), "ζ(4)");
        check(c::<C>(0.0, 0.0).zeta(), ratio(-1.0, 2.0), "ζ(0)");
        check(c::<C>(-1.0, 0.0).zeta(), ratio(-1.0, 12.0), "ζ(-1)");
        check(c::<C>(-7.0, 0.0).zeta(), ratio(1.0, 240.0), "ζ(-7)");
        let half_ln_tau = real(C::Real::tau().ln()) * ratio(1.0, 2.0);
        check(c::<C>(0.0, 0.0).zeta_derivative(), -half_ln_tau, "ζ'(0)");
        // ζ'(-2) = -ζ(3) / 4π^2
        let expected = -c::<C>(3.0, 0.0).zeta() / (pi * pi * ratio(4.0, 1.0));
        check(c::<C>(-2.0, 0.0).zeta_derivative(), expected, "ζ'(-2)");
    }

    #[test]
    fn matches_known_values() {
        check_known_values::<C64>(1e-14);
        check_known_values::<ComplexF106>(1e-29);
        check_known_values::<C256>(1e-75);
        check_known_values::<C512>(1e-152);
    }

    /// 臨界線上の最初の零点と、自明な零点で 0 になること
    #[test]
    fn vanishes_at_zeros() {
        fn check<C: CalcComplex + Zeta + Copy>(epsilon: f64) {
            let zero: C = parse("0.5", "14.134725141734693790457251983562470270784257115699");
            let norm = zero.zeta().to_c64().norm();
            assert!(norm < epsilon, "{norm:e}");
            for n in 1..=15 {
                let norm = c::<C>(-2.0 * f64::from(n), 0.0).zeta().to_c64().norm();
                assert!(norm < epsilon, "-2 * {n}: {norm:e}");
            }
        }
        check::<C64>(1e-14);
        check::<ComplexF106>(1e-28);
        check::<C256>(1e-47);
        check::<C512>(1e-47);
    }

    /// 0 < Re(s) < 1 では関数等式を使わずに計算するので、計算結果が関数等式を満たすことは自明ではない
    #[test]
    fn satisfies_functional_equation() {
        for (re, im) in [(0.3, 0.8), (0.9, -5.0), (0.5, 33.0), (0.1, 120.0)] {
            let s: C512 = c(re, im);
            let one = C512::one();
            let real = |v: F512| C512::from_parts(v, F512::zero());
            let w = one - s;
            let (pi, two) = (real(F512::pi()), one + one);
            let factor = two * (-w * real(F512::tau().ln())).exp() * (pi * s / two).sin() * w.gamma();
            let error = error(s.zeta(), factor * w.zeta());
            assert!(error < 1e-149, "({re}, {im}): {error:e}");
        }
    }

    #[test]
    fn derivative_matches_finite_difference() {
        // 誤差は、刻み幅の2乗と、桁落ちによる 1e-154 / 刻み幅 の大きいほうになる
        let h: C512 = c(1e-50, 0.0);
        for (re, im) in POINTS {
            let s: C512 = c(re, im);
            let expected = ((s + h).zeta() - (s - h).zeta()) / (h + h);
            let error = error(s.zeta_derivative(), expected);
            // Re(s) が大きいと、ζ(s) の差は 1 と比べて小さく、桁落ちが増える
            assert!(error < 1e-80, "({re}, {im}): {error:e}");
        }
    }

    #[test]
    fn precisions_agree() {
        POINTS.par_iter().for_each(|&(re, im)| {
            check_against_f512(c::<C64>(re, im), 64.0 * <f64 as RealMath>::EPSILON);
            check_against_f512(c::<ComplexF106>(re, im), 64.0 * <F106 as RealMath>::EPSILON);
            check_against_f512(c::<C256>(re, im), 4.0 * <F256 as RealMath>::EPSILON);
        });
    }

    /// 表の範囲全体で、正方形の境界でも精度が落ちないこと
    #[test]
    fn table_is_accurate_everywhere() {
        let centers: Vec<(i32, i32)> = (table::MIN_RE..=table::MAX_RE)
            .flat_map(|re| (0..=table::MAX_IM).map(move |im| (re, im)))
            .filter(|(re, im)| *im <= 3 || (re + 2 * im) % 7 == 0)
            .collect();
        centers.par_iter().for_each(|&(re, im)| {
            for (x, y) in [(0.499, 0.499), (-0.499, 0.499), (0.499, -0.499), (0.17, 0.02), (-0.3, 0.25), (0.0, 0.01)] {
                let s = C64::new(f64::from(re) + x, f64::from(im) + y);
                let Some((value, derivative)) = table::zeta_from_table(s) else { panic!("{s} is outside") };
                let exact = zeta(Complex::new(F106::from_f64(s.re), F106::from_f64(s.im)));
                let to_c64 = |z: Complex<F106>| C64::new(z.re.to_f64(), z.im.to_f64());
                let exact = (to_c64(exact.0), to_c64(exact.1));
                let norm = exact.0.norm() + exact.1.norm();
                let (error, error_derivative) = ((value - exact.0).norm(), (derivative - exact.1).norm());
                assert!(error <= 1e-14 * norm, "ζ({s}): {error:e} / {norm:e}");
                // ζ(s) - 1 が小さい領域でも、ニュートン法の歩幅に必要な ζ'(s) の相対精度を保つこと
                assert!(error_derivative <= 1e-14 * norm.min(1e3 * exact.1.norm()), "ζ'({s}): {error_derivative:e} / {norm:e}");
            }
        });
    }

    #[test]
    fn is_symmetric_about_real_axis() {
        fn check<C: CalcComplex + Zeta + Copy>() {
            for (re, im) in POINTS {
                let (upper, lower) = (c::<C>(re, im).zeta_pair(), c::<C>(re, -im).zeta_pair());
                assert!(upper.0 == lower.0.conj() && upper.1 == lower.1.conj(), "({re}, {im})");
            }
        }
        check::<C64>();
        check::<ComplexF106>();
        check::<C256>();
    }

    /// ζ(1 + d) = 1/d + γ + O(d)
    #[test]
    fn stays_accurate_near_pole() {
        fn check<C: CalcComplex + Zeta + Copy>() {
            assert!(!c::<C>(1.0, 0.0).zeta().to_c64().is_finite());
            for d in [C64::new(2f64.powi(-30), 0.0), C64::new(0.0, -(2f64.powi(-40)))] {
                let (value, derivative) = c::<C>(1.0 + d.re, d.im).zeta_pair();
                let expected = d.inv() + std::f64::consts::EULER_GAMMA;
                assert!((value.to_c64() - expected).norm() <= 1e-9 + 1e-15 * expected.norm(), "ζ(1 + {d})");
                assert!((derivative.to_c64() * d * d + 1.0).norm() < 1e-14, "ζ'(1 + {d})");
            }
        }
        check::<C64>();
        check::<ComplexF106>();
        check::<C256>();
    }

    /// 上限の付近でも計算でき、上限を超えると、補正が必要な点だけが NaN になること
    #[test]
    fn large_imaginary_part_is_limited() {
        fn check<C: CalcComplex + Zeta + Copy>() {
            let is_finite = |re: f64, im: f64| c::<C>(re, im).zeta().to_c64().is_finite();
            assert!(is_finite(0.5, MAX_IM));
            assert!(is_finite(3.0, -MAX_IM));
            assert!(!is_finite(0.5, 2.0 * MAX_IM));
            // 直接和でも項数が多すぎる
            assert!(!is_finite(3.5, 1e12));
            assert!(is_finite(100.0, 1e12));
        }
        check::<C64>();
        check::<ComplexF106>();
        check::<C512>();
    }

    #[test]
    fn terminates_for_special_arguments() {
        let values = [0.0, 1.0, -4.0, 1e5, -1e5, 1e30, -1e30, 1e300, -1e300, f64::NAN, f64::INFINITY, f64::NEG_INFINITY];
        for re in values {
            for im in values {
                let _ = c::<C64>(re, im).zeta_pair();
                let _ = c::<ComplexF106>(re, im).zeta_pair();
                let _ = c::<C256>(re, im).zeta_pair();
            }
        }
        assert!(c::<C64>(f64::NAN, 0.0).zeta().re.is_nan());
    }

    /// 0 の符号だけが異なる引数に、直前の結果を使い回さないこと
    #[test]
    fn cache_distinguishes_signed_zero() {
        let signs = [0.0, -0.0].map(|im| C64::new(3.0, im).zeta().im.is_sign_negative());
        assert_ne!(signs[0], signs[1]);
    }
}
