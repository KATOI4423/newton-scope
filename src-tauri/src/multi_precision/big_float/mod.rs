//! big_float
//!
//! 仮数を固定長の整数配列で持つ、高精度な浮動小数点数
//!
//! F106 と違って N を変えるだけで精度を増やせ、dashu と違ってヒープを使わず、NaN と無限大も扱える

use std::cmp::Ordering;
use std::ops::{
    Add, AddAssign,
    Sub, SubAssign,
    Mul, MulAssign,
    Div, DivAssign,
    Neg,
};

use num_traits::{
    One,
    Zero,
};

mod consts;
mod convert;
mod kernel;
mod real;
#[cfg(test)]
mod tests;

/// 仮数の1要素のビット数
const LIMB_BITS: u32 = u64::BITS;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Class {
    Zero,
    Finite,
    Infinite,
    Nan,
}

/// 仮数が 64 * N ビットの浮動小数点数
///
/// 値は ± mant / 2^(64N) * 2^exp. mant は最上位ビットが1になるように正規化するので、仮数部は [0.5, 1) になる
#[derive(Debug, Clone, Copy)]
pub(crate) struct BigFloat<const N: usize> {
    is_negative: bool,
    class: Class,
    /// class が Finite のときだけ意味を持つ. 絶対値は MAX_EXP 以下
    exp: i32,
    /// 下位の桁から順に並べる
    mant: [u64; N],
}

/// 係数表に使う型. 初等関数を計算できる最も高い精度より1桁多く持ち、表の誤差が結果に影響しないようにする
pub(crate) type Wide = BigFloat<{ kernel::MAX_LIMBS + 1 }>;

/// 指数がこの範囲を超えたら、無限大または 0 とする. i32 の範囲より小さくして、指数同士の加減算の桁あふれを防ぐ
const MAX_EXP: i32 = 1 << 29;

/// a + b + carry の下位と、桁上がりを返す
#[inline(always)]
fn add_carry(a: u64, b: u64, carry: bool) -> (u64, bool) {
    let (sum, c1) = a.overflowing_add(b);
    let (sum, c2) = sum.overflowing_add(u64::from(carry));
    (sum, c1 | c2)
}

/// a - b - borrow の下位と、桁借りを返す
#[inline(always)]
fn sub_borrow(a: u64, b: u64, borrow: bool) -> (u64, bool) {
    let (diff, b1) = a.overflowing_sub(b);
    let (diff, b2) = diff.overflowing_sub(u64::from(borrow));
    (diff, b1 | b2)
}

/// a * b + c + d の下位と上位を返す
#[inline(always)]
fn mul_add(a: u64, b: u64, c: u64, d: u64) -> (u64, u64) {
    let wide = u128::from(a) * u128::from(b) + u128::from(c) + u128::from(d);
    (wide as u64, (wide >> LIMB_BITS) as u64)
}

/// (hi, lo) を連結した値を右にシフトした、下位の桁を返す
#[inline(always)]
fn funnel_shr(hi: u64, lo: u64, bits: u32) -> u64 {
    (((u128::from(hi) << LIMB_BITS) | u128::from(lo)) >> bits) as u64
}

/// (hi, lo) を連結した値を左にシフトした、上位の桁を返す
#[inline(always)]
fn funnel_shl(hi: u64, lo: u64, bits: u32) -> u64 {
    ((((u128::from(hi) << LIMB_BITS) | u128::from(lo)) << bits) >> LIMB_BITS) as u64
}

/// lhs - rhs * factor を lhs に代入し、最上位の桁からの桁借りを返す
#[inline(always)]
fn sub_mul<const N: usize>(lhs: &mut [u64; N], rhs: &[u64; N], factor: u64) -> u64 {
    let mut borrow = 0;
    for (l, &r) in lhs.iter_mut().zip(rhs) {
        let (lo, hi) = mul_add(r, factor, borrow, 0);
        let (diff, is_borrowed) = l.overflowing_sub(lo);
        *l = diff;
        borrow = hi + u64::from(is_borrowed);
    }
    borrow
}

/// lhs + rhs を lhs に代入し、桁上がりを返す
#[inline(always)]
fn add_limbs<const N: usize>(lhs: &mut [u64; N], rhs: &[u64; N]) -> bool {
    let mut carry = false;
    for (l, &r) in lhs.iter_mut().zip(rhs) {
        (*l, carry) = add_carry(*l, r, carry);
    }
    carry
}

#[inline(always)]
fn cmp_limbs<const N: usize>(lhs: &[u64; N], rhs: &[u64; N]) -> Ordering {
    lhs.iter().rev().cmp(rhs.iter().rev())
}

impl<const N: usize> BigFloat<N> {
    pub const BITS: u32 = LIMB_BITS * N as u32;

    pub const ZERO: Self = Self::special(Class::Zero, false);
    pub const NAN: Self = Self::special(Class::Nan, false);
    pub const INFINITY: Self = Self::special(Class::Infinite, false);

    const fn special(class: Class, is_negative: bool) -> Self {
        Self { is_negative, class, exp: 0, mant: [0; N] }
    }

    /// 2^exp
    pub const fn pow2(exp: i32) -> Self {
        let mut mant = [0; N];
        mant[N - 1] = 1 << (LIMB_BITS - 1);
        Self { is_negative: false, class: Class::Finite, exp: exp + 1, mant }
    }

    /// 正規化された仮数から値を作る. 指数が範囲を超える場合は、無限大または 0 にする
    #[inline(always)]
    fn from_normalized(is_negative: bool, exp: i32, mant: [u64; N]) -> Self {
        if exp > MAX_EXP {
            return Self::special(Class::Infinite, is_negative);
        }
        if exp < -MAX_EXP {
            return Self::special(Class::Zero, is_negative);
        }
        Self { is_negative, class: Class::Finite, exp, mant }
    }

    /// 仮数の下に続く桁 guard を四捨五入して、値を作る
    #[inline(always)]
    fn from_rounded(is_negative: bool, mut exp: i32, mut mant: [u64; N], guard: u64) -> Self {
        if guard >> (LIMB_BITS - 1) == 1 {
            let mut carry = true;
            for limb in &mut mant {
                (*limb, carry) = limb.overflowing_add(u64::from(carry));
            }
            if carry {
                mant[N - 1] = 1 << (LIMB_BITS - 1);
                exp += 1;
            }
        }
        Self::from_normalized(is_negative, exp, mant)
    }

    /// # 任意の長さの仮数から値を作る
    ///
    /// ## Params
    ///  - limbs: 下位の桁から並べた、[0, 1) の小数部. 正規化されていなくてもよく、長い場合は四捨五入する
    fn from_mantissa(limbs: &[u64]) -> Self {
        let Some(top) = limbs.iter().rposition(|&limb| limb != 0) else { return Self::ZERO };
        let bits = limbs[top].leading_zeros();
        // i 番目の桁. 下位の桁が足りなければ 0 で補う
        let limb = |i: Option<usize>| i.map_or(0, |i| limbs[i]);
        let shifted = |depth: usize| funnel_shl(limb(top.checked_sub(depth)), limb(top.checked_sub(depth + 1)), bits);
        let mant = std::array::from_fn(|i| shifted(N - 1 - i));
        let zeros = (limbs.len() - 1 - top) as u32 * LIMB_BITS + bits;
        Self::from_rounded(false, -(zeros as i32), mant, shifted(N))
    }

    /// 精度を変える. 桁が減る場合は四捨五入する
    #[inline(always)]
    pub fn resize<const M: usize>(self) -> BigFloat<M> {
        let Self { is_negative, class, exp, .. } = self;
        let limb = |i: usize| if i + N >= M { self.mant[i + N - M] } else { 0 };
        let mant = std::array::from_fn(limb);
        if class != Class::Finite {
            return BigFloat::special(class, is_negative);
        }
        let guard = if N > M { self.mant[N - M - 1] } else { 0 };
        BigFloat::from_rounded(is_negative, exp, mant, guard)
    }

    /// 小数部を切り捨てる
    fn trunc(self) -> Self {
        if self.class != Class::Finite || self.exp >= Self::BITS as i32 {
            return self;
        }
        if self.exp <= 0 {
            return Self::special(Class::Zero, self.is_negative);
        }
        let fraction_bits = Self::BITS - self.exp as u32;
        let (limbs, bits) = ((fraction_bits / LIMB_BITS) as usize, fraction_bits % LIMB_BITS);
        let mut mant = self.mant;
        mant[..limbs].fill(0);
        mant[limbs] &= u64::MAX << bits;
        Self { mant, ..self }
    }

    pub fn is_nan(&self) -> bool {
        self.class == Class::Nan
    }

    /// 絶対値が 2^exp 未満となる最小の exp. 0, 無限大, NaN では None
    pub fn exponent(&self) -> Option<i32> {
        (self.class == Class::Finite).then_some(self.exp)
    }

    #[inline(always)]
    fn both_finite(&self, rhs: &Self) -> bool {
        self.class == Class::Finite && rhs.class == Class::Finite
    }

    /// 2^k を掛ける
    pub fn mul_pow2(self, k: i32) -> Self {
        if self.class != Class::Finite {
            return self;
        }
        Self::from_normalized(self.is_negative, self.exp.saturating_add(k), self.mant)
    }

    /// 仮数を右にシフトした結果と、そのすぐ下の1桁を返す
    #[inline(always)]
    fn shifted_right(mant: &[u64; N], shift: u32) -> ([u64; N], u64) {
        let (limbs, bits) = ((shift / LIMB_BITS) as usize, shift % LIMB_BITS);
        let limb = |i: usize| if i < N { mant[i] } else { 0 };
        let shifted = std::array::from_fn(|i| funnel_shr(limb(i + limbs + 1), limb(i + limbs), bits));
        let guard = if limbs == 0 { funnel_shr(limb(0), 0, bits) } else { funnel_shr(limb(limbs), limb(limbs - 1), bits) };
        (shifted, guard)
    }

    /// |self| + |rhs| に、符号 is_negative を付けた値
    #[inline(always)]
    fn add_magnitude(&self, rhs: &Self, is_negative: bool) -> Self {
        let (big, small) = if self.exp >= rhs.exp { (self, rhs) } else { (rhs, self) };
        let shift = big.exp.abs_diff(small.exp);
        if shift > Self::BITS {
            return Self { is_negative, ..*big };
        }

        let (mut mant, mut guard) = Self::shifted_right(&small.mant, shift);
        let mut exp = big.exp;
        if add_limbs(&mut mant, &big.mant) {
            guard = funnel_shr(mant[0], guard, 1);
            for i in 0..N - 1 {
                mant[i] = funnel_shr(mant[i + 1], mant[i], 1);
            }
            mant[N - 1] = mant[N - 1] >> 1 | 1 << (LIMB_BITS - 1);
            exp += 1;
        }
        Self::from_rounded(is_negative, exp, mant, guard)
    }

    /// |self| - |rhs| に、符号 is_negative を掛けた値
    #[inline(always)]
    fn sub_magnitude(&self, rhs: &Self, is_negative: bool) -> Self {
        let (big, small, is_negative) = match self.exp.cmp(&rhs.exp).then_with(|| cmp_limbs(&self.mant, &rhs.mant)) {
            Ordering::Greater => (self, rhs, is_negative),
            Ordering::Less => (rhs, self, !is_negative),
            Ordering::Equal => return Self::ZERO,
        };
        let shift = big.exp.abs_diff(small.exp);
        if shift > Self::BITS + 1 {
            return Self { is_negative, ..*big };
        }

        let (small_mant, small_guard) = Self::shifted_right(&small.mant, shift);
        let (guard, mut borrow) = sub_borrow(0, small_guard, false);
        let mut mant = big.mant;
        for (l, r) in mant.iter_mut().zip(small_mant) {
            (*l, borrow) = sub_borrow(*l, r, borrow);
        }

        // 打ち消し合った上位の桁を詰める. shift が2以上なら高々1ビットなので、guard より下の桁は要らない
        let zeros = mant.iter().rev().position(|&limb| limb != 0);
        let limbs = zeros.unwrap_or(N);
        let top = if limbs < N { mant[N - 1 - limbs] } else { guard };
        let bits = top.leading_zeros();
        if limbs > 0 || bits > 0 {
            let limb = |i: usize| match i.checked_sub(limbs + 1) {
                Some(i) => mant[i],
                None if i == limbs => guard,
                None => 0,
            };
            // 桁の番号を1つずらし、0 番を guard とする
            let shifted = std::array::from_fn(|i| funnel_shl(limb(i + 1), limb(i), bits));
            let guard = funnel_shl(limb(0), 0, bits);
            let exp = big.exp - (limbs as u32 * LIMB_BITS + bits) as i32;
            return Self::from_rounded(is_negative, exp, shifted, guard);
        }
        Self::from_rounded(is_negative, big.exp, mant, guard)
    }

    /// 0, 無限大, NaN を含む加算
    #[cold]
    fn add_special(self, rhs: Self) -> Self {
        match (self.class, rhs.class) {
            (Class::Nan, _) | (_, Class::Nan) => Self::NAN,
            (Class::Infinite, Class::Infinite) if self.is_negative != rhs.is_negative => Self::NAN,
            (Class::Infinite, _) => self,
            (_, Class::Infinite) => rhs,
            (Class::Zero, Class::Zero) => Self::special(Class::Zero, self.is_negative && rhs.is_negative),
            (Class::Zero, _) => rhs,
            (_, _) => self,
        }
    }

    /// 0, 無限大, NaN を含む乗算
    #[cold]
    fn mul_special(self, rhs: Self) -> Self {
        let is_negative = self.is_negative != rhs.is_negative;
        match (self.class, rhs.class) {
            (Class::Nan, _) | (_, Class::Nan) | (Class::Zero, Class::Infinite) | (Class::Infinite, Class::Zero) => Self::NAN,
            (Class::Infinite, _) | (_, Class::Infinite) => Self::special(Class::Infinite, is_negative),
            (_, _) => Self::special(Class::Zero, is_negative),
        }
    }

    /// 0, 無限大, NaN を含む除算
    #[cold]
    fn div_special(self, rhs: Self) -> Self {
        let is_negative = self.is_negative != rhs.is_negative;
        match (self.class, rhs.class) {
            (Class::Nan, _) | (_, Class::Nan) | (Class::Zero, Class::Zero) | (Class::Infinite, Class::Infinite) => Self::NAN,
            (Class::Infinite, _) | (_, Class::Zero) => Self::special(Class::Infinite, is_negative),
            (_, _) => Self::special(Class::Zero, is_negative),
        }
    }

    pub fn from_f64(v: f64) -> Self {
        const FRACTION_BITS: u32 = f64::MANTISSA_DIGITS - 1;
        const EXP_MASK: u64 = 0x7ff;
        const EXP_BIAS: i32 = 1023;

        let is_negative = v.is_sign_negative();
        match v.classify() {
            std::num::FpCategory::Nan => return Self::NAN,
            std::num::FpCategory::Infinite => return Self::special(Class::Infinite, is_negative),
            std::num::FpCategory::Zero => return Self::special(Class::Zero, is_negative),
            std::num::FpCategory::Normal | std::num::FpCategory::Subnormal => (),
        }
        let bits = v.to_bits();
        let fraction = bits & ((1 << FRACTION_BITS) - 1);
        let biased = ((bits >> FRACTION_BITS) & EXP_MASK) as i32;
        // v = integer * 2^(exp - FRACTION_BITS)
        let (integer, exp) = if biased == 0 { (fraction, 1 - EXP_BIAS) } else { (fraction | 1 << FRACTION_BITS, biased - EXP_BIAS) };
        let zeros = integer.leading_zeros();
        let mut mant = [0; N];
        mant[N - 1] = integer << zeros;
        Self { is_negative, class: Class::Finite, exp: exp - FRACTION_BITS as i32 + (LIMB_BITS - zeros) as i32, mant }
    }

    pub fn to_f64(self) -> f64 {
        let sign = if self.is_negative { -1.0 } else { 1.0 };
        match self.class {
            Class::Zero => return 0.0 * sign,
            Class::Infinite => return f64::INFINITY * sign,
            Class::Nan => return f64::NAN,
            Class::Finite => (),
        }
        // 下位の桁が残っていることを最下位ビットに残せば、as による変換で正しく丸められる
        let sticky = self.mant[..N - 1].iter().any(|&limb| limb != 0);
        let top = (self.mant[N - 1] | u64::from(sticky)) as f64;
        // 2^exp 自体が f64 で表せない場合があるので、2回に分けて掛ける
        let exp = (self.exp - LIMB_BITS as i32).clamp(-2200, 2200);
        let half = exp / 2;
        sign * top * 2.0f64.powi(half) * 2.0f64.powi(exp - half)
    }

    pub fn sqrt(self) -> Self {
        if self.class != Class::Finite {
            return if self.class == Class::Infinite && self.is_negative { Self::NAN } else { self };
        }
        if self.is_negative {
            return Self::NAN;
        }

        // self = a * 4^k, a = [0.25, 1)
        let k = (self.exp + 1).div_euclid(2);
        let a = Self { exp: self.exp - 2 * k, ..self };
        // 1 / √a をニュートン法で求める. 1回ごとに正しい桁数が2倍になる
        let mut x = Self::from_f64(1.0 / a.to_f64().sqrt());
        let mut bits = f64::MANTISSA_DIGITS - 3;
        while 2 * bits < Self::BITS {
            x += (x * (Self::one() - a * x * x)).mul_pow2(-1);
            bits *= 2;
        }
        // 最後の1回は √a を直接補正し、丸め誤差を減らす
        let root = a * x;
        let root = root + (x * (a - root * root)).mul_pow2(-1);
        root.mul_pow2(k)
    }
}

impl<const N: usize> Neg for BigFloat<N> {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self {
        Self { is_negative: !self.is_negative, ..self }
    }
}

impl<const N: usize> Add for BigFloat<N> {
    type Output = Self;
    #[inline]
    fn add(self, rhs: Self) -> Self {
        if !self.both_finite(&rhs) {
            return self.add_special(rhs);
        }
        if self.is_negative == rhs.is_negative {
            self.add_magnitude(&rhs, self.is_negative)
        } else {
            self.sub_magnitude(&rhs, self.is_negative)
        }
    }
}

impl<const N: usize> Sub for BigFloat<N> {
    type Output = Self;
    #[inline]
    fn sub(self, rhs: Self) -> Self {
        self + -rhs
    }
}

impl<const N: usize> Mul for BigFloat<N> {
    type Output = Self;
    #[inline]
    fn mul(self, rhs: Self) -> Self {
        if !self.both_finite(&rhs) {
            return self.mul_special(rhs);
        }

        // 筆算で、下位の桁から順に足す. 結果に影響しない下位の桁は、桁上がりを求めた後に捨てる
        let mut mant = [0; N];
        let mut guard = 0;
        for &r in &rhs.mant {
            let mut carry;
            (guard, carry) = mul_add(self.mant[0], r, mant[0], 0);
            for i in 1..N {
                (mant[i - 1], carry) = mul_add(self.mant[i], r, mant[i], carry);
            }
            mant[N - 1] = carry;
        }

        // 仮数同士の積は [0.25, 1) なので、高々1ビットだけずれる
        let mut exp = self.exp + rhs.exp;
        if mant[N - 1] >> (LIMB_BITS - 1) == 0 {
            for i in (1..N).rev() {
                mant[i] = funnel_shl(mant[i], mant[i - 1], 1);
            }
            mant[0] = funnel_shl(mant[0], guard, 1);
            guard <<= 1;
            exp -= 1;
        }
        Self::from_rounded(self.is_negative != rhs.is_negative, exp, mant, guard)
    }
}

impl<const N: usize> Div for BigFloat<N> {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        if !self.both_finite(&rhs) {
            return self.div_special(rhs);
        }

        // 被除数の仮数が除数以上なら半分にして、商の仮数を [0.5, 1) にする
        let mut exp = self.exp - rhs.exp;
        let mut rest = self.mant;
        let mut next = 0; // 被除数の、まだ下ろしていない桁
        if cmp_limbs(&rest, &rhs.mant) != Ordering::Less {
            next = rest[0] << (LIMB_BITS - 1);
            rest = Self::shifted_right(&rest, 1).0;
            exp += 1;
        }

        // 筆算で、上位の桁から順に商を求める (Knuth, Algorithm D). 常に rest < rhs.mant が成り立つ
        let divisor = u128::from(rhs.mant[N - 1]);
        let mut quotient = [0; N];
        for q in quotient.iter_mut().rev() {
            let top = rest[N - 1];
            let second = if N >= 2 { rest[N - 2] } else { next };
            // 除数の最上位の桁だけから見積もった商は、正しい値より最大2だけ大きい
            let estimate = ((u128::from(top) << LIMB_BITS | u128::from(second)) / divisor).min(u128::from(u64::MAX)) as u64;
            for i in (1..N).rev() {
                rest[i] = rest[i - 1];
            }
            rest[0] = next;
            next = 0;

            *q = estimate;
            let borrow = sub_mul(&mut rest, &rhs.mant, estimate);
            let mut excess = borrow.wrapping_sub(top);
            while excess != 0 {
                *q -= 1;
                excess -= u64::from(add_limbs(&mut rest, &rhs.mant));
            }
        }

        // 余りが除数の半分以上なら切り上げる
        let is_half = rest[N - 1] >> (LIMB_BITS - 1) == 1 || {
            let doubled = std::array::from_fn(|i| funnel_shl(rest[i], if i > 0 { rest[i - 1] } else { 0 }, 1));
            cmp_limbs(&doubled, &rhs.mant) != Ordering::Less
        };
        Self::from_rounded(self.is_negative != rhs.is_negative, exp, quotient, u64::from(is_half) << (LIMB_BITS - 1))
    }
}

impl<const N: usize> AddAssign for BigFloat<N> {
    fn add_assign(&mut self, rhs: Self) { *self = *self + rhs; }
}

impl<const N: usize> SubAssign for BigFloat<N> {
    fn sub_assign(&mut self, rhs: Self) { *self = *self - rhs; }
}

impl<const N: usize> MulAssign for BigFloat<N> {
    fn mul_assign(&mut self, rhs: Self) { *self = *self * rhs; }
}

impl<const N: usize> DivAssign for BigFloat<N> {
    fn div_assign(&mut self, rhs: Self) { *self = *self / rhs; }
}

impl<const N: usize> PartialEq for BigFloat<N> {
    fn eq(&self, rhs: &Self) -> bool {
        self.partial_cmp(rhs) == Some(Ordering::Equal)
    }
}

impl<const N: usize> PartialOrd for BigFloat<N> {
    #[inline]
    fn partial_cmp(&self, rhs: &Self) -> Option<Ordering> {
        /// 符号と大きさの組み合わせを、数直線上の順に並べた番号
        const fn rank(class: Class, is_negative: bool) -> i32 {
            let magnitude = match class {
                Class::Zero | Class::Nan => 0,
                Class::Finite => 1,
                Class::Infinite => 2,
            };
            if is_negative { -magnitude } else { magnitude }
        }

        if self.is_nan() || rhs.is_nan() {
            return None;
        }
        let order = rank(self.class, self.is_negative).cmp(&rank(rhs.class, rhs.is_negative));
        if order != Ordering::Equal || self.class != Class::Finite {
            return Some(order);
        }
        let magnitude = self.exp.cmp(&rhs.exp).then_with(|| cmp_limbs(&self.mant, &rhs.mant));
        Some(if self.is_negative { magnitude.reverse() } else { magnitude })
    }
}

impl<const N: usize> Zero for BigFloat<N> {
    fn zero() -> Self { Self::ZERO }
    fn is_zero(&self) -> bool { self.class == Class::Zero }
}

impl<const N: usize> One for BigFloat<N> {
    fn one() -> Self { Self::pow2(0) }
}
