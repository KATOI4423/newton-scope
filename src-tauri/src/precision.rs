//! precision.rs
//!
//! フラクタルの計算に使う浮動小数点の精度の一覧
//!
//! 精度を追加するときは、次の3つを行う。
//!  1. 実数型に `RealMath`、複素数型に `ComplexNum`・`Gamma`・`Digamma` を実装する
//!  2. `Level` に列挙子を加え、1つ下の精度の `Level::higher` をそれに変え、実数型に `Precision` を実装する
//!  3. calculate.rs の `Fractal` と `with_fractal!` に列挙子を加える

use num_complex::Complex;
use num_traits::NumAssign;
use serde::Serialize;
use serde::de::DeserializeOwned;
use std::fmt::LowerExp;

use crate::multi_precision::{
    CalcComplex,
    ComplexF106,
    F106,
    F256,
    F512,
    RealMath,
    WrappedComplex,
};
use crate::special_function::gamma::{
    Digamma,
    Gamma,
};

/// 座標の保持と計算に使う実数型
pub(crate) trait Precision:
    RealMath + LowerExp + NumAssign + Serialize + DeserializeOwned + Send + Sync + 'static
{
    /// 数式の計算に使う複素数型
    type Complex: CalcComplex<Real = Self> + From<Complex<Self>> + Gamma + Digamma;
}

impl Precision for f64 {
    type Complex = Complex<f64>;
}

impl Precision for F106 {
    type Complex = ComplexF106;
}

impl Precision for F256 {
    type Complex = WrappedComplex<Self>;
}

impl Precision for F512 {
    type Complex = WrappedComplex<Self>;
}

/// 精度の段階
///
/// 番号は保存した画像に書き込むので、変更しない
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Level {
    F64 = 0,
    F106 = 1,
    F256 = 2,
    F512 = 3,
}

impl Level {
    const LOWEST: Self = Self::F64;

    /// # 1段階高い精度を返す
    const fn higher(self) -> Option<Self> {
        match self {
            Self::F64 => Some(Self::F106),
            Self::F106 => Some(Self::F256),
            Self::F256 => Some(Self::F512),
            Self::F512 => None,
        }
    }

    /// 精度の低い順
    fn all() -> impl Iterator<Item = Self> {
        std::iter::successors(Some(Self::LOWEST), |level| level.higher())
    }

    /// 画面に表示する名前
    pub const fn name(self) -> &'static str {
        match self {
            Self::F64 => "f64",
            Self::F106 => "F106",
            Self::F256 => "F256",
            Self::F512 => "F512",
        }
    }

    const fn epsilon(self) -> f64 {
        match self {
            Self::F64 => <f64 as RealMath>::EPSILON,
            Self::F106 => <F106 as RealMath>::EPSILON,
            Self::F256 => <F256 as RealMath>::EPSILON,
            Self::F512 => <F512 as RealMath>::EPSILON,
        }
    }

    /// # 隣り合うピクセルを十分に区別できるかどうかを判定する
    ///
    /// ## Params
    ///  - pixel_width: 隣り合うピクセルの間隔
    ///  - magnitude: 計算に現れる値の大きさ
    fn resolves(self, pixel_width: f64, magnitude: f64) -> bool {
        /// 隣り合うピクセルの間隔が、刻み幅の何倍以上必要か
        const MIN_ULPS_PER_PIXEL: f64 = 4.0;

        pixel_width >= MIN_ULPS_PER_PIXEL * self.epsilon() * magnitude
    }

    /// # 隣り合うピクセルを十分に区別できる、最も低い精度を返す
    ///
    /// どの精度でも足りない場合は、最も高い精度を返す. 引数は `resolves` と同じ
    pub fn required(pixel_width: f64, magnitude: f64) -> Self {
        let mut level = Self::LOWEST;
        while !level.resolves(pixel_width, magnitude)
            && let Some(higher) = level.higher()
        {
            level = higher;
        }
        level
    }

    /// # 隣り合うピクセルを十分に区別できる精度があるかどうかを判定する
    ///
    /// 引数は `resolves` と同じ
    pub fn is_available(pixel_width: f64, magnitude: f64) -> bool {
        Self::all().any(|level| level.resolves(pixel_width, magnitude))
    }

    pub fn from_index(index: usize) -> Option<Self> {
        Self::all().find(|level| level.index() == index)
    }

    pub const fn index(self) -> usize {
        self as usize
    }
}

/// # 実数の型を変換する
///
/// 変換先の精度が足りない場合は丸められる
pub(crate) fn convert_real<T: RealMath, U: RealMath>(value: &T) -> U {
    /// 値を分割する f64 の最大個数. 0 にならない値 (NaN など) で終わらなくなるのを防ぐ
    const MAX_PARTS: usize = 16;

    // 上位の桁から順に f64 で取り出して足し合わせる
    let mut rest = value.clone();
    let mut result = U::from_f64(0.0);
    for _ in 0..MAX_PARTS {
        let part = rest.to_f64();
        if part == 0.0 {
            break;
        }
        result = result + U::from_f64(part);
        rest = rest - T::from_f64(part);
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn required_level_rises_with_zoom() {
        assert_eq!(Level::required(1e-3, 1.0), Level::F64);
        assert_eq!(Level::required(1e-16, 1.0), Level::F106);
        assert_eq!(Level::required(1e-13, 1.0), Level::F64);
        assert_eq!(Level::required(1e-13, 1e3), Level::F106);
        assert_eq!(Level::required(1e-30, 1.0), Level::F106);
        assert_eq!(Level::required(1e-32, 1.0), Level::F256);
        assert_eq!(Level::required(1e-75, 1.0), Level::F256);
        assert_eq!(Level::required(1e-77, 1.0), Level::F512);
        // どの精度でも足りない場合
        assert_eq!(Level::required(1e-160, 1.0), Level::F512);
        assert_eq!(Level::required(0.0, 1.0), Level::F512);
    }

    #[test]
    fn no_level_is_available_beyond_highest_precision() {
        assert!(Level::is_available(1e-3, 1.0));
        assert!(Level::is_available(1e-152, 1.0));
        assert!(!Level::is_available(1e-152, 1e3));
        assert!(!Level::is_available(1e-160, 1.0));
        assert!(!Level::is_available(0.0, 1.0));
    }

    /// 保存済みの画像を読み込めるように、番号が変わらないこと
    #[test]
    fn level_index_is_stable() {
        for (index, level) in [(0, Level::F64), (1, Level::F106), (2, Level::F256), (3, Level::F512)] {
            assert_eq!(level.index(), index);
            assert_eq!(Level::from_index(index), Some(level));
        }
        assert_eq!(Level::from_index(Level::all().count()), None);
    }

    /// 画面の表示だけで精度を区別できること
    #[test]
    fn level_names_are_distinct() {
        let names: std::collections::HashSet<_> = Level::all().map(Level::name).collect();
        assert_eq!(names.len(), Level::all().count());
    }

    #[test]
    fn levels_are_in_ascending_order_of_precision() {
        assert!(Level::all().is_sorted_by(|a, b| a.epsilon() > b.epsilon()));
    }

    #[test]
    fn convert_real_keeps_all_digits() {
        let x = F106::from_f64(1.0) / F106::from_f64(3.0);
        assert_eq!(convert_real::<F106, F106>(&x), x);
        assert_eq!(convert_real::<F106, f64>(&x), 1.0 / 3.0);
        assert_eq!(convert_real::<f64, F106>(&0.1), F106::from_f64(0.1));
        assert_eq!(convert_real::<F106, F106>(&-x), -x);
        assert_eq!(convert_real::<f64, F106>(&0.0), F106::from_f64(0.0));
        assert!(convert_real::<f64, f64>(&f64::NAN).is_nan());

        let y = F512::from_f64(-1.0) / F512::from_f64(3.0);
        assert_eq!(convert_real::<F512, F512>(&y), y);
        let z = F256::from_f64(-1.0) / F256::from_f64(3.0);
        assert_eq!(convert_real::<F256, F512>(&z), z.resize());
        // 桁を減らすときの誤差は、最下位の桁の1つ分以下
        assert!((convert_real::<F512, F256>(&y) - z).abs() <= F256::from_f64(<F256 as RealMath>::EPSILON));
        assert!((convert_real::<F256, F106>(&z) + x).abs().to_f64() <= <F106 as RealMath>::EPSILON);
    }
}
