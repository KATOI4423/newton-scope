//! newton.rs
//!
//! 1つの初期値に対するニュートン法の反復と、収束の判定

use formulac::{
    CompiledFormulas,
    Scratch,
};
use num_complex::Complex;

use crate::btm::PixelCalc;
use crate::calculate::ARITY;
use crate::multi_precision::{
    CalcComplex,
    RealMath,
};

/// 収束とみなす相対誤差
pub const CONVERGENCE_ERROR: f64 = 10e-5;
/// 0 に収束するときの、相対誤差の分母の下限
///
/// 大きくすると 0 に近い根を区別できず、小さくすると f64 の丸め誤差の影響を受ける
pub const CONVERGENCE_SCALE_MIN: f64 = 1.0e-16;

/// [f, f'] を同時に計算する数式
pub type NewtonFormula<C> = CompiledFormulas<C, ARITY, 2>;

/// ニュートン写像 z -> z - a * f(z) / f'(z)
#[derive(Clone)]
pub struct NewtonMap<C: CalcComplex> {
    formula: NewtonFormula<C>,
    coeff: C,
}

impl<C: CalcComplex> NewtonMap<C> {
    pub fn new(formula: NewtonFormula<C>, coeff: C) -> Self {
        Self { formula, coeff }
    }

    pub fn new_scratch(&self) -> Scratch<C> {
        self.formula.new_scratch()
    }

    #[inline]
    pub fn step(&self, z: C, scratch: &mut Scratch<C>) -> C {
        #[allow(clippy::cloned_ref_to_slice_refs, reason = "引数が固定長配列の参照で、slice::from_ref では渡せないため")]
        let [f, df] = self.formula.eval_with_scratch(&[z.clone()], scratch);
        if C::Real::EXCEEDS_F64_RANGE && is_overflow(&f, &df) {
            return C::from_c64(f64::NAN.into());
        }
        let step = f / df;
        z - if self.coeff.is_one() { step } else { step * self.coeff.clone() }
    }
}

/// # f / df が、f64 ではオーバーフローして計算できないかどうかを判定する
///
/// f64 より指数の範囲が広い型では計算を続けられるが、f64 に切り替えて計算した結果と一致しなくなるので、
/// どの精度でも計算できないとみなす
#[inline]
fn is_overflow<C: CalcComplex>(f: &C, df: &C) -> bool {
    // 複素数の除算 f * conj(df) / |df|^2 に現れる値
    let (f, df) = (f.to_c64(), df.to_c64());
    !((f * df.conj()).is_finite() && df.norm_sqr().is_finite())
}

/// 画像全体が表す、複素数平面上の正方形の範囲
#[derive(Debug, Clone)]
pub struct View<C> {
    pub center: C,
    /// 1辺の長さ (Δx = Δy)
    pub width: f64,
    /// 1辺のピクセル数
    pub size: u16,
}

impl<C: CalcComplex> View<C> {
    /// # 画像の中心から、画像上の位置 (x, y) までの差
    ///
    /// 中心からの差は、中心座標と違い、f64 でも画像の幅に対して十分な精度がある
    #[inline]
    pub fn offset(&self, x: f64, y: f64) -> Complex<f64> {
        let size = f64::from(self.size);
        Complex::new((x / size - 0.5) * self.width, (y / size - 0.5) * self.width)
    }

    /// # 画像上の位置 (x, y) に対応する、複素数平面上の点
    #[inline]
    pub fn point(&self, x: f64, y: f64) -> C {
        self.center.clone() + C::from_c64(self.offset(x, y))
    }
}

/// # |lhs - rhs| / max(|lhs|, 1e-16) < relative_error かどうかを判定する
///
/// 0 に収束するときは、相対誤差だけでは、値が丸め誤差で 0 になるまで収束と判定されず、
/// 反復回数が計算精度によって変わる。そのため、|lhs| に下限を設ける
#[inline]
fn is_same<C>(lhs: &C, rhs: &C, relative_error: C::Real) -> bool
where
    C: CalcComplex,
{
    const NORM_SQR_MIN: f64 = CONVERGENCE_SCALE_MIN * CONVERGENCE_SCALE_MIN;
    // 2乗してもオーバーフローしない範囲
    const NORM_SQR_MAX: f64 = 1.0e+280;
    let norm_sqr = |z: &C| z.re() * z.re() + z.im() * z.im();

    let delta = lhs.clone() - rhs.clone();

    // 除算と平方根は重いので、可能なら2乗のまま比較する
    let lhs_norm = norm_sqr(lhs);
    let min = C::Real::from_f64(NORM_SQR_MIN);
    let scale = if lhs_norm < min { min } else { lhs_norm };
    if scale < C::Real::from_f64(NORM_SQR_MAX) {
        norm_sqr(&delta) < relative_error.clone() * relative_error * scale
    } else {
        delta.abs() < relative_error * lhs.clone().abs()
    }
}

/// # 実部または虚部が NaN かどうかを判定する
#[inline]
fn is_nan<C>(z: &C) -> bool
where
    C: CalcComplex,
{
    let is_nan = |x: C::Real| x.partial_cmp(&x).is_none();
    is_nan(z.re()) || is_nan(z.im())
}

/// # 以降の反復がまったく同じになる値かどうかを判定する
///
/// 分岐切断を持つ関数では 0 の符号で値が変わるので、+0 と -0 は区別する
#[inline]
fn is_identical<C>(lhs: &C, rhs: &C) -> bool
where
    C: CalcComplex,
{
    let has_same_sign = |l: C::Real, r: C::Real| l.is_sign_negative() == r.is_sign_negative();
    lhs == rhs && has_same_sign(lhs.re(), rhs.re()) && has_same_sign(lhs.im(), rhs.im())
}

/// # 反復 z1 -> z2 で収束したかどうかを判定する
#[inline]
fn has_converged<C>(z1: &C, z2: &C) -> bool
where
    C: CalcComplex,
{
    is_same(z1, z2, C::Real::from_f64(CONVERGENCE_ERROR))
}

/// 反復を途中まで計算した結果
pub enum Outcome<C> {
    /// この回数で収束した
    Converged(u16),
    /// 反復を続けても収束しない
    NeverConverges,
    /// 収束しないまま、指定された回数の反復を終えた. 最後の値を保持する
    Unfinished(C),
}

/// # 収束するまで、最大 max_itr 回反復する
#[inline]
pub fn iterate<C>(z: C, map: &NewtonMap<C>, scratch: &mut Scratch<C>, max_itr: u16) -> Outcome<C>
where
    C: CalcComplex,
{
    let mut z1 = z;

    // 周期軌道の検出 (Brent の方法): 過去の値を1つ保持し、更新間隔を2倍ずつ延ばすことで、任意の周期を検出する
    const FIRST_CHECKPOINT: u16 = 8;
    let mut checkpoint = z1.clone();
    let mut next_checkpoint = FIRST_CHECKPOINT;

    for n in 0..max_itr {
        let z2 = map.step(z1.clone(), scratch);

        if has_converged(&z1, &z2) {
            return Outcome::Converged(n);
        }
        if is_nan(&z2) {
            return Outcome::NeverConverges; // 以降も NaN のまま
        }
        if is_identical(&z2, &checkpoint) {
            return Outcome::NeverConverges; // 以降も同じ軌道を繰り返す
        }
        if n == next_checkpoint {
            checkpoint = z2.clone();
            next_checkpoint = next_checkpoint.saturating_mul(2);
        }

        z1 = z2;
    }

    Outcome::Unfinished(z1)
}

/// # 収束するまでの反復回数を計算する
///
/// max_itr 回以内に収束しない場合は、max_itr を返す
#[inline]
pub fn calc_escape_time<C>(z: C, map: &NewtonMap<C>, scratch: &mut Scratch<C>, max_itr: u16) -> u16
where
    C: CalcComplex,
{
    match iterate(z, map, scratch, max_itr) {
        Outcome::Converged(n) => n,
        Outcome::NeverConverges | Outcome::Unfinished(_) => max_itr,
    }
}

/// すべての反復を、同じ精度で計算する
pub struct DirectCalc<C: CalcComplex> {
    pub map: NewtonMap<C>,
    pub view: View<C>,
    pub max_itr: u16,
}

impl<C: CalcComplex> PixelCalc for DirectCalc<C> {
    type Scratch = Scratch<C>;

    fn new_scratch(&self) -> Self::Scratch {
        self.map.new_scratch()
    }

    #[inline]
    fn calc(&self, x: u32, y: u32, scratch: &mut Self::Scratch) -> u16 {
        let z = self.view.point(f64::from(x), f64::from(y));
        calc_escape_time(z, &self.map, scratch, self.max_itr)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use formulac::core::ComplexNum;
    use num_traits::{
        One,
        Zero,
    };

    fn map<C: CalcComplex>(formula: &str) -> NewtonMap<C> {
        let formula = formulac::Builder::<C, ARITY>::new(formula, ["z"])
            .compile_with_derivative_fused("z").unwrap();
        NewtonMap::new(formula, C::one())
    }

    #[test]
    fn is_same_handles_extreme_magnitudes() {
        let c = |re: f64| Complex::new(re, 0.0);
        for scale in [1e-15, 1.0, 1e150, 1e300] {
            assert!(is_same(&c(scale), &c(scale * 1.00001), 1e-4), "{scale}");
            assert!(!is_same(&c(scale), &c(scale * 1.001), 1e-4), "{scale}");
        }
        assert!(is_same(&c(0.0), &c(0.0), 1e-4));
        assert!(is_same(&c(1e-323), &c(5e-324), 1e-4));
        // 1e-16 より十分小さい値は、どれも 0 とみなす
        assert!(is_same(&c(1e-27), &c(0.0), 1e-4));
        assert!(!is_same(&c(1e-17), &c(0.0), 1e-4));
        assert!(!is_same(&c(1e-323), &c(1e-3), 1e-4));
        assert!(!is_same(&c(0.0), &c(1.0), 1e-4));
        assert!(!is_same(&c(1.0), &c(f64::NAN), 1e-4));
    }

    /// 収束せずに周期軌道に入った場合は、最大反復回数まで計算しなくても max_itr と判定されること
    #[test]
    fn periodic_orbit_stops_early() {
        use std::sync::atomic::{AtomicUsize, Ordering};
        static CALLS: AtomicUsize = AtomicUsize::new(0);
        const MAX_ITR: u16 = 4096;

        let probe = formulac::UserFn::new("probe", |[z]: [Complex<f64>; ARITY]| {
            CALLS.fetch_add(1, Ordering::Relaxed);
            z
        }).with_derivative([formulac::UserFn::new("probe'", |[_]: [Complex<f64>; ARITY]| Complex::one())]).unwrap();
        // z = 0 付近は 0 -> 1 -> 0 -> ... の周期軌道に引き込まれる
        let newton = formulac::Builder::<Complex<f64>, ARITY>::new("probe(z)^3 - 2*z + 2", ["z"])
            .with_user_functions([probe])
            .compile_with_derivative_fused("z").unwrap();
        let newton = NewtonMap::new(newton, Complex::one());
        let mut scratch = newton.new_scratch();

        for z in [Complex::zero(), Complex::new(0.01, 0.02), Complex::new(-0.03, 0.0)] {
            CALLS.store(0, Ordering::Relaxed);
            assert_eq!(calc_escape_time(z, &newton, &mut scratch, MAX_ITR), MAX_ITR);
            assert!(CALLS.load(Ordering::Relaxed) < 200, "{z}: {} calls", CALLS.load(Ordering::Relaxed));
        }
    }

    /// 周期軌道の検出の有無で、反復回数が変わらないこと
    #[test]
    fn cycle_detection_keeps_escape_time() {
        const MAX_ITR: u16 = 300;
        for formula in ["z^3 - 1", "z^3 - 2*z + 2", "z^2 + 1", "sqrt(z) + z^2 + 1", "ln(z) + z"] {
            let newton = map::<Complex<f64>>(formula);
            let mut scratch = newton.new_scratch();
            for i in 0..41 * 41 {
                let start = Complex::new((i % 41) as f64 / 10.0 - 2.0, (i / 41) as f64 / 10.0 - 2.0);
                let mut z = start;
                let expected = (0..MAX_ITR).find(|_| {
                    let next = newton.step(z, &mut scratch);
                    has_converged(&std::mem::replace(&mut z, next), &next)
                }).unwrap_or(MAX_ITR);
                let actual = calc_escape_time(start, &newton, &mut scratch, MAX_ITR);
                assert_eq!(actual, expected, "{formula} at {start}");
            }
        }
    }

    #[test]
    fn is_identical_distinguishes_signed_zero() {
        let c = |re: f64, im: f64| Complex::new(re, im);
        assert!(is_identical(&c(1.0, 0.0), &c(1.0, 0.0)));
        assert!(is_identical(&c(-0.0, 2.0), &c(-0.0, 2.0)));
        assert!(!is_identical(&c(1.0, 0.0), &c(1.0, -0.0)));
        assert!(!is_identical(&c(1.0, 0.0), &c(1.0, f64::EPSILON)));
        assert!(!is_identical(&c(f64::NAN, 0.0), &c(f64::NAN, 0.0)));

        use crate::multi_precision::{ComplexF106, F106};
        let c = |re: f64, im: f64| ComplexF106::from_parts(F106::from_f64(re), F106::from_f64(im));
        assert!(is_identical(&c(1.0, 0.0), &c(1.0, 0.0)));
        assert!(is_identical(&c(-0.0, 2.0), &c(-0.0, 2.0)));
        assert!(!is_identical(&c(1.0, 0.0), &c(1.0, -0.0)));
        assert!(!is_identical(&c(1.0, 0.0), &c(1.0, f64::EPSILON)));
    }

    /// 根が 0 の場合も、反復回数が計算精度によって変わらないこと
    #[test]
    fn escape_time_at_zero_root_does_not_depend_on_precision() {
        use crate::multi_precision::{ComplexF106, F106};

        const MAX_ITR: u16 = 200;
        // 0 への収束の速さが異なる数式 (1次, 2次, 3次)
        for formula in ["z^3", "z^2 - z", "sin(z)"] {
            let lo = map::<Complex<f64>>(formula);
            let hi = map::<ComplexF106>(formula);
            let (mut lo_scratch, mut hi_scratch) = (lo.new_scratch(), hi.new_scratch());

            for i in 0..21 * 21 {
                let (re, im) = ((i % 21) as f64 / 25.0 - 0.41, (i / 21) as f64 / 25.0 - 0.39);
                let z = ComplexF106::from_parts(F106::from_f64(re), F106::from_f64(im));
                assert_eq!(
                    calc_escape_time(Complex::new(re, im), &lo, &mut lo_scratch, MAX_ITR),
                    calc_escape_time(z, &hi, &mut hi_scratch, MAX_ITR),
                    "{formula} at ({re}, {im})",
                );
            }
        }
    }

    /// 根が 0 の場合も、F106 で収束と判定されること
    #[test]
    fn root_at_zero_converges_in_f106() {
        use crate::multi_precision::{ComplexF106, F106};

        let newton = map::<ComplexF106>("sin(z) - z/2");
        let mut scratch = newton.new_scratch();
        let z = ComplexF106::from_parts(F106::from_f64(-0.609375), F106::from_f64(-0.75));
        assert!(calc_escape_time(z, &newton, &mut scratch, 64) < 20);
    }

    /// f64 の範囲を超える値の扱いが、指数の範囲が広い型でも同じこと
    ///
    /// |z| が極めて大きいと、f / f' が 1 程度でも相対誤差の条件を満たし、収束したと誤って判定され得る
    #[test]
    fn overflow_never_converges_in_any_precision() {
        use crate::multi_precision::{ComplexF106, WrappedComplex, F256, F512};

        fn check<C: CalcComplex>() {
            const MAX_ITR: u16 = 64;
            for (formula, z) in [("exp(-z) - 1", -2.0e4), ("exp(-z) - 1", -400.0), ("z^3 - 1", 1.0e90)] {
                let newton = map::<C>(formula);
                let z = C::from_c64(Complex::new(z, 0.5));
                let actual = calc_escape_time(z.clone(), &newton, &mut newton.new_scratch(), MAX_ITR);
                assert_eq!(actual, MAX_ITR, "{formula} at {z:?}");
            }
        }
        check::<Complex<f64>>();
        check::<ComplexF106>();
        check::<WrappedComplex<F256>>();
        check::<WrappedComplex<F512>>();
    }
}
