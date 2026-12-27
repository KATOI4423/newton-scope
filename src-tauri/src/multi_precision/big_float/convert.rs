//! convert.rs
//!
//! BigFloat と文字列との変換
//!
//! 10進数との変換は速度が必要ないので、dashu に任せる

use std::fmt::LowerExp;
use std::str::FromStr;

use dashu::integer::{
    IBig,
    UBig,
};
use dashu_base::{
    Abs,
    Signed,
};
use dashu_float::{
    FBig,
    round::mode::HalfAway,
};
use num_traits::{
    Num,
    Zero,
};
use serde::{
    de,
    Deserialize,
    Deserializer,
    Serialize,
    Serializer,
};

use super::{
    BigFloat,
    Class,
    LIMB_BITS,
    MAX_EXP,
};

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct ParseBigFloatError;

impl std::fmt::Display for ParseBigFloatError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("invalid floating point number")
    }
}

impl std::error::Error for ParseBigFloatError {}

impl<const N: usize> BigFloat<N> {
    /// 10進数に直したときに意味のある桁数
    const DECIMAL_DIGITS: usize = (Self::BITS as f64 * std::f64::consts::LOG10_2) as usize;

    /// 値を変えずに変換する. 有限の値だけを渡すこと
    pub(super) fn to_fbig(self) -> FBig<HalfAway, 2> {
        debug_assert!(matches!(self.class, Class::Finite | Class::Zero));
        let bytes: Vec<u8> = self.mant.iter().flat_map(|limb| limb.to_le_bytes()).collect();
        let mant = IBig::from(UBig::from_le_bytes(&bytes));
        let exp = self.exp as isize - Self::BITS as isize;
        FBig::from_parts(if self.is_negative { -mant } else { mant }, exp)
    }

    /// 四捨五入して変換する
    pub fn from_ubig(value: &UBig) -> Self {
        Self::from_fbig(&FBig::from(IBig::from(value.clone())))
    }

    /// 四捨五入して変換する
    pub(super) fn from_fbig(value: &FBig<HalfAway, 2>) -> Self {
        let repr = value.repr();
        if repr.is_infinite() {
            return Self::special(Class::Infinite, value.is_negative());
        }
        let bytes = repr.significand().clone().abs().into_parts().1.to_le_bytes();
        let limbs: Vec<u64> = bytes.chunks(size_of::<u64>())
            .map(|chunk| {
                let mut limb = [0; size_of::<u64>()];
                limb[..chunk.len()].copy_from_slice(chunk);
                u64::from_le_bytes(limb)
            })
            .collect();
        let mant = Self::from_mantissa(&limbs);
        // 有限の値の指数が i32 を超えるのは、無限大または 0 とみなせる場合だけ
        let exp = repr.exponent() + (limbs.len() * LIMB_BITS as usize) as isize;
        let exp = exp.clamp(-2 * MAX_EXP as isize, 2 * MAX_EXP as isize) as i32;
        Self { is_negative: value.is_negative(), ..mant.mul_pow2(exp) }
    }
}

impl<const N: usize> Num for BigFloat<N> {
    type FromStrRadixErr = ParseBigFloatError;

    fn from_str_radix(str: &str, radix: u32) -> Result<Self, Self::FromStrRadixErr> {
        // 読み込んだ値の精度は文字列の桁数になるので、丸め誤差が影響しない精度に広げてから2進数に変換する
        const EXTRA_DIGITS: usize = 20;
        let decimal = FBig::<HalfAway, 10>::from_str_radix(str, radix)
            .map_err(|_| ParseBigFloatError)?
            .with_precision(Self::DECIMAL_DIGITS + EXTRA_DIGITS).value();
        Ok(Self::from_fbig(&decimal.with_base::<2>().value()))
    }
}

impl<const N: usize> FromStr for BigFloat<N> {
    type Err = ParseBigFloatError;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Self::from_str_radix(s, 10)
    }
}

impl<const N: usize> LowerExp for BigFloat<N> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let sign = if self.is_negative { "-" } else if f.sign_plus() { "+" } else { "" };
        let digits = f.precision().unwrap_or(Self::DECIMAL_DIGITS);
        match self.class {
            Class::Nan => return f.write_str("NaN"),
            Class::Infinite => return write!(f, "{sign}inf"),
            Class::Zero => return write!(f, "{sign}0.{:0<digits$}e+00", ""),
            Class::Finite => (),
        }

        // 小数点の前の1桁を加えた桁数に丸める
        let decimal = self.to_fbig().abs()
            .with_precision(Self::BITS as usize + LIMB_BITS as usize).value()
            .to_decimal().value()
            .with_precision(digits + 1).value();
        // 末尾の 0 は significand に含まれないので、補う
        let significand = decimal.repr().significand().to_string();
        let exp = decimal.repr().exponent() + significand.len() as isize - 1;
        write!(f, "{sign}{}.{:0<digits$}e{exp:+03}", &significand[..1], &significand[1..])
    }
}

/// 1ビットも変えずに保存するため、仮数の16進数と、2の指数を並べた文字列にする
impl<const N: usize> Serialize for BigFloat<N> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let sign = if self.is_negative { "-" } else { "" };
        serializer.serialize_str(&match self.class {
            Class::Zero => format!("{sign}0"),
            Class::Infinite => format!("{sign}inf"),
            Class::Nan => "NaN".to_string(),
            Class::Finite => {
                let mant: String = self.mant.iter().rev().map(|limb| format!("{limb:016x}")).collect();
                format!("{sign}{mant}p{}", self.exp)
            },
        })
    }
}

impl<'de, const N: usize> Deserialize<'de> for BigFloat<N> {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        /// 16進数で表した1要素の桁数
        const LIMB_DIGITS: usize = 16;

        let text = String::deserialize(deserializer)?;
        let error = || de::Error::invalid_value(de::Unexpected::Str(&text), &"a normalized hexadecimal float");
        let (is_negative, magnitude) = match text.strip_prefix('-') {
            Some(rest) => (true, rest),
            None => (false, text.as_str()),
        };
        match magnitude {
            "0" => return Ok(Self::special(Class::Zero, is_negative)),
            "inf" => return Ok(Self::special(Class::Infinite, is_negative)),
            "NaN" => return Ok(Self::NAN),
            _ => (),
        }

        let (digits, exp) = magnitude.split_once('p').ok_or_else(error)?;
        if digits.len() != N * LIMB_DIGITS || !digits.bytes().all(|b| b.is_ascii_hexdigit()) {
            return Err(error());
        }
        let mut mant = [0; N];
        for (i, limb) in mant.iter_mut().rev().enumerate() {
            *limb = u64::from_str_radix(&digits[i * LIMB_DIGITS..(i + 1) * LIMB_DIGITS], 16).map_err(|_| error())?;
        }
        let exp: i32 = exp.parse().map_err(|_| error())?;
        // 正規化されていない値を受け入れると、以降の計算がすべて誤った結果になる
        if mant[N - 1].leading_zeros() != 0 || !(-MAX_EXP..=MAX_EXP).contains(&exp) {
            return Err(error());
        }
        Ok(Self { is_negative, class: Class::Finite, exp, mant })
    }
}

impl<const N: usize> std::ops::Rem for BigFloat<N> {
    type Output = Self;
    fn rem(self, rhs: Self) -> Self {
        if rhs.class == Class::Infinite && matches!(self.class, Class::Finite | Class::Zero) {
            return self;
        }
        let quotient = (self / rhs).trunc();
        if quotient.is_zero() { self } else { self - quotient * rhs }
    }
}

impl<const N: usize> std::ops::RemAssign for BigFloat<N> {
    fn rem_assign(&mut self, rhs: Self) { *self = *self % rhs; }
}
