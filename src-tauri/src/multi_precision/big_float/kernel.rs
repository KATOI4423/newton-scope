//! kernel.rs
//!
//! BigFloat の初等関数
//!
//! 表や f64 の近似値を使って引数を小さくしてから、級数で計算する

use num_traits::{
    One,
    Zero,
};
use once_cell::sync::Lazy;

use super::{
    consts,
    BigFloat,
    Class,
};

/// 表に使う型. 使用する最も高い精度 (N = 8) より1桁多く持ち、表の誤差が結果に影響しないようにする
type Wide = BigFloat<9>;
/// 初等関数を計算できる、最も高い精度. 上げる場合は、Wide・consts.rs の桁数・INV_FACT の項数も増やす
const MAX_LIMBS: usize = 8;

/// exp の表の分割数: 2^(j/64)
const EXP_DIV: usize = 64;
/// sin の表の、1周あたりの分割数: sin(2πj/256)
const SIN_DIV: usize = 256;

static EXP_TABLE: Lazy<[Wide; EXP_DIV]> = Lazy::new(|| {
    // 2 の平方根を繰り返して 2^(1/64) を求める
    let step = (0..EXP_DIV.ilog2()).fold(Wide::pow2(1), |x, _| x.sqrt());
    let mut value = Wide::one();
    std::array::from_fn(|_| {
        let current = value;
        value *= step;
        current
    })
});

static SIN_TABLE: Lazy<[Wide; SIN_DIV]> = Lazy::new(|| {
    const QUARTER: usize = SIN_DIV / 4;
    const EIGHTH: usize = SIN_DIV / 8;
    let half = |x: Wide| x.mul_pow2(-1);

    // 半角の公式で、π/4 から 2π/256 まで小さくする
    let sqrt_half = Wide::pow2(-1).sqrt();
    let (sin_1, cos_1) = (0..EIGHTH.ilog2()).fold((sqrt_half, sqrt_half), |(sin, cos), _| {
        let cos_half = half(Wide::one() + cos).sqrt();
        (half(sin) / cos_half, cos_half)
    });

    // 加法定理で π/4 までの値を並べ、残りは対称性から求める
    let mut angle = (Wide::zero(), Wide::one());
    let eighth: [(Wide, Wide); EIGHTH + 1] = std::array::from_fn(|_| {
        let current = angle;
        let (sin, cos) = angle;
        angle = (sin * cos_1 + cos * sin_1, cos * cos_1 - sin * sin_1);
        current
    });
    let quarter = |j: usize| if j <= EIGHTH { eighth[j].0 } else { eighth[QUARTER - j].1 };
    std::array::from_fn(|j| {
        let k = j % (SIN_DIV / 2);
        let v = if k <= QUARTER { quarter(k) } else { quarter(SIN_DIV / 2 - k) };
        if j < SIN_DIV / 2 { v } else { -v }
    })
});

/// 1/n!
static INV_FACT: Lazy<[Wide; 64]> = Lazy::new(|| {
    let mut value = Wide::one();
    std::array::from_fn(|n| {
        value /= Wide::from_f64(n.max(1) as f64);
        value
    })
});

/// # Σ x^n / n! を bits ビットの精度で打ち切れる n を求める
///
/// ## Params
///  - shift: |x| <= 2^(-shift)
const fn taylor_terms(bits: u32, shift: u32) -> usize {
    let mut n = 1;
    let mut term_bits = shift;
    while term_bits < bits {
        n += 1;
        term_bits += shift + (n as u32).ilog2();
    }
    n
}

/// x = n * (ln2/64) + r となる n と、 exp(r) - 1 を求める. |x| < 2^31
fn exp_reduced<const N: usize>(x: BigFloat<N>) -> (i64, BigFloat<N>) {
    const { assert!(N <= MAX_LIMBS) };

    let n = (x.to_f64() * (EXP_DIV as f64 * std::f64::consts::LOG2_E)).round();
    let (hi, lo) = consts::LN_2.split::<N>();
    let scaled_n = BigFloat::from_f64(n / EXP_DIV as f64);
    let r = x - scaled_n * hi - scaled_n * lo;

    // |r| <= ln2 / 128 < 2^(-7)
    let terms = const { taylor_terms(BigFloat::<N>::BITS, 7) };
    let sum = INV_FACT[1..terms].iter().rev()
        .fold(INV_FACT[terms].resize(), |sum: BigFloat<N>, c| sum * r + c.resize());
    (n as i64, sum * r)
}

/// 2^(n/64)
fn exp_table(n: i64) -> Wide {
    const DIV: i64 = EXP_DIV as i64;
    // n は 2^31 * 64 / ln2 以下なので、商は i32 に収まる
    EXP_TABLE[n.rem_euclid(DIV) as usize].mul_pow2(n.div_euclid(DIV) as i32)
}

/// exp の結果が必ず表現できる範囲を超えるかどうか
fn is_exp_out_of_range<const N: usize>(x: &BigFloat<N>) -> bool {
    x.class == Class::Infinite || (x.class == Class::Finite && x.exp > 30)
}

pub(super) fn exp<const N: usize>(x: BigFloat<N>) -> BigFloat<N> {
    if x.is_nan() {
        return x;
    }
    if is_exp_out_of_range(&x) {
        return if x.is_negative { BigFloat::ZERO } else { BigFloat::INFINITY };
    }
    let (n, em1) = exp_reduced(x);
    let t = exp_table(n).resize();
    t + t * em1
}

/// exp(x) - 1 を、x ~ 0 での桁落ちなしで計算する
pub(super) fn exp_m1<const N: usize>(x: BigFloat<N>) -> BigFloat<N> {
    if x.is_nan() || x.is_zero() {
        return x;
    }
    if is_exp_out_of_range(&x) {
        return if x.is_negative { -BigFloat::one() } else { BigFloat::INFINITY };
    }
    let (n, em1) = exp_reduced(x);
    if n == 0 {
        return em1;
    }
    let t = exp_table(n);
    // t ~ 1 では丸め誤差が拡大されるので、表の精度のまま 1 を引く
    (t - Wide::one()).resize() + t.resize() * em1
}

/// # x + s x^3/3 + x^5/5 + s x^7/7 + ... を求める
///
/// s = 1 なら atanh(x)、s = -1 なら atan(x) になる
///
/// ## Params
///  - x: f64 の近似値を補正するための小さい値. |x| < 2^(-50)
fn atan_series<const N: usize>(x: BigFloat<N>, s: f64) -> BigFloat<N> {
    let x2 = x * x * BigFloat::from_f64(s);
    let terms = (BigFloat::<N>::BITS / 100) as usize;
    let sum = (1..=terms).rev().fold(BigFloat::ZERO, |sum, k| {
        (sum + BigFloat::one() / BigFloat::from_f64((2 * k + 1) as f64)) * x2
    });
    x + x * sum
}

/// ln(1 + d) を、d ~ 0 での桁落ちなしで計算する. d は [-0.3, 0.5]
fn ln_near_one<const N: usize>(d: BigFloat<N>) -> BigFloat<N> {
    // f64 の近似値 y から、 ln(1 + d) = y + ln(1 + w), w = (1 + d) exp(-y) - 1 で補正する
    let y = BigFloat::from_f64(d.to_f64().ln_1p());
    let w = d + (BigFloat::one() + d) * exp_m1(-y);
    // ln(1 + w) = 2 atanh(w / (w + 2))
    y + atan_series(w / (w + BigFloat::pow2(1)), 1.0).mul_pow2(1)
}

pub(super) fn ln<const N: usize>(x: BigFloat<N>) -> BigFloat<N> {
    match x.class {
        Class::Nan => return x,
        Class::Zero => return -BigFloat::INFINITY,
        _ if x.is_negative => return BigFloat::NAN,
        Class::Infinite => return x,
        Class::Finite => (),
    }

    // x = m * 2^k, m = [1/√2, √2)
    let m = BigFloat { exp: 0, ..x };
    let is_small = m.to_f64() < std::f64::consts::FRAC_1_SQRT_2;
    let (m, k) = if is_small { (m.mul_pow2(1), x.exp - 1) } else { (m, x.exp) };
    let ln_m = ln_near_one(m - BigFloat::one());
    if k == 0 { ln_m } else { ln_m + consts::LN_2.get() * BigFloat::from_f64(f64::from(k)) }
}

/// ln(1 + x) を、x ~ 0 での桁落ちなしで計算する
pub(super) fn ln_1p<const N: usize>(x: BigFloat<N>) -> BigFloat<N> {
    if x.is_zero() {
        return x;
    }
    // NaN は、どちらの条件も満たさない
    if (-0.25..=0.25).contains(&x.to_f64()) { ln_near_one(x) } else { ln(BigFloat::one() + x) }
}

/// # x から 2π の整数倍を引いて、f64 で周期の番号を数えられる大きさにする
fn reduce_period<const N: usize>(mut x: BigFloat<N>) -> BigFloat<N> {
    /// n = x / (2π/256) が f64 の整数として正確に表せる範囲
    const MAX_EXP: i32 = 40;

    let (hi, lo) = consts::PI.split::<N>();
    while x.class == Class::Finite && x.exp > MAX_EXP {
        // 商の上位の桁だけを引くので、1回で約50ビットずつ小さくなる
        let quotient = BigFloat { exp: 0, ..x }.to_f64() / std::f64::consts::TAU;
        let n = BigFloat::<N>::from_f64(quotient).mul_pow2(x.exp).trunc().mul_pow2(1);
        x = x - n * hi - n * lo;
    }
    x
}

pub(super) fn sin_cos<const N: usize>(x: BigFloat<N>) -> (BigFloat<N>, BigFloat<N>) {
    const { assert!(N <= MAX_LIMBS) };

    /// これより大きい値は、周期を引く計算に時間がかかりすぎる. f64 の範囲 (2^1024) は十分に含む
    const MAX_EXP: i32 = 4096;

    match x.class {
        Class::Zero => return (x, BigFloat::one()),
        Class::Finite if x.exp <= MAX_EXP => (),
        _ => return (BigFloat::NAN, BigFloat::NAN),
    }

    // x = 2πn/256 + t, |t| <= π/256
    let x = reduce_period(x);
    let n = (x.to_f64() * (SIN_DIV as f64 / std::f64::consts::TAU)).round();
    let (hi, lo) = consts::PI.split::<N>();
    let scaled_n = BigFloat::from_f64(n / (SIN_DIV / 2) as f64);
    let t = x - scaled_n * hi - scaled_n * lo;
    let j = (n as i64).rem_euclid(SIN_DIV as i64) as usize;
    let sin_a: BigFloat<N> = SIN_TABLE[j].resize();
    let cos_a: BigFloat<N> = SIN_TABLE[(j + SIN_DIV / 4) % SIN_DIV].resize();

    // |t| < 2^(-6). sin には奇数次、cos には偶数次の項を使う
    let half_terms = const { taylor_terms(BigFloat::<N>::BITS, 6).div_ceil(2) };
    let t2 = -(t * t);
    let series = |first: usize| {
        (0..half_terms).rev()
            .fold(BigFloat::ZERO, |sum, k| sum * t2 + INV_FACT[first + 2 * k].resize())
    };
    // sin(t) = t - t^3/3! + ..., cos(t) - 1 = -t^2/2! + t^4/4! - ...
    let sin_t = t + t * t2 * series(3);
    let cos_t_m1 = t2 * series(2);

    (
        sin_a + (cos_a * sin_t + sin_a * cos_t_m1),
        cos_a + (cos_a * cos_t_m1 - sin_a * sin_t),
    )
}

pub(super) fn atan2<const N: usize>(y: BigFloat<N>, x: BigFloat<N>) -> BigFloat<N> {
    let with_sign_of_y = |v: BigFloat<N>| BigFloat { is_negative: y.is_negative, ..v };
    let pi = || consts::PI.get::<N>();

    match (y.class, x.class) {
        (Class::Nan, _) | (_, Class::Nan) => return BigFloat::NAN,
        (Class::Zero, _) | (Class::Finite, Class::Infinite) => {
            return with_sign_of_y(if x.is_negative { pi() } else { BigFloat::ZERO });
        },
        (_, Class::Zero) | (Class::Infinite, Class::Finite) => return with_sign_of_y(pi().mul_pow2(-1)),
        (Class::Infinite, Class::Infinite) => {
            let eighth = pi().mul_pow2(-2);
            return with_sign_of_y(if x.is_negative { pi() - eighth } else { eighth });
        },
        (Class::Finite, Class::Finite) => (),
    }

    let scale = -y.exp.max(x.exp);
    if !x.is_negative && y.exp - x.exp < -(BigFloat::<N>::BITS as i32) {
        return y / x; // atan(y / x) との差は、表せる桁より小さい
    }

    // f64 の近似値 θ の分だけ点 (x, y) を回転し、残った角度を求める
    let (y, x) = (y.mul_pow2(scale), x.mul_pow2(scale));
    let theta = BigFloat::from_f64(y.to_f64().atan2(x.to_f64()));
    let (sin, cos) = sin_cos(theta);
    theta + atan_series((y * cos - x * sin) / (x * cos + y * sin), -1.0)
}
