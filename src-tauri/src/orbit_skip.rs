//! orbit_skip.rs
//!
//! 深いズームで、高精度の計算をほとんど使わずに反復回数を求める (軌道の早送り)
//!
//! 深いズームでは、最初の何回かの反復は、画像全体を滑らかに拡大するだけである。
//! そこで、画像を覆う円板が反復後にどう写るかを1つの多項式で表し、各ピクセルはその値から f64 で反復を始める。
//! 原理は docs/design_specification.md を参照

use formulac::Scratch;
use num_complex::Complex;
use rayon::prelude::*;
use std::f64::consts::TAU;

use crate::btm::{
    PixelCalc,
    Rect,
};
use crate::multi_precision::{
    CalcComplex,
    RealMath,
};
use crate::newton::{
    calc_escape_time,
    iterate,
    NewtonMap,
    Outcome,
    View,
    CONVERGENCE_ERROR,
    CONVERGENCE_SCALE_MIN,
};

type C64 = Complex<f64>;

/// 多項式を求めるために、円周上で高精度に計算する点の数
const SAMPLES: usize = 32;
/// 多項式の項数. SAMPLES との差の分の係数は、近似の誤差の見積もりに使う
const TERMS: usize = 10;
/// 許容する近似の誤差. 円板の半径に対する比率で、512px の画像なら 0.004px に相当する
const TOLERANCE: f64 = 1.0e-5;

/// 早送りした軌道から反復を始める計算方法
pub struct SkipCalc<C: CalcComplex> {
    high: NewtonMap<C>,
    low: NewtonMap<C64>,
    view: View<C>,
    max_itr: u16,
    disk: Disk,
    start: Start<C>,
}

/// 計算する矩形を覆う円板
struct Disk {
    /// 画像の中心から、円板の中心までの差
    offset: C64,
    radius: f64,
}

/// 早送りした結果
struct Start<C> {
    /// 早送りした反復回数
    itr: u16,
    /// この反復回数からは、f64 で計算できる
    low_from: u16,
    /// itr 回反復した後の円板の像
    image: Image<C>,
}

/// 単位円板からの写像 u -> origin + Σ coeffs[k] u^k
struct Image<C> {
    origin: C,
    coeffs: [C64; TERMS],
}

impl<C: CalcComplex> SkipCalc<C> {
    /// ## Params
    ///  - high: 画像の隣り合うピクセルを区別できる精度の写像
    ///  - low: high と同じ写像の f64 版
    ///  - rect: 計算する矩形. この範囲の外のピクセルは計算できない
    pub fn new(high: NewtonMap<C>, low: NewtonMap<C64>, view: View<C>, rect: &Rect, max_itr: u16) -> Self {
        let (w, h) = (f64::from(rect.width), f64::from(rect.height));
        let (x, y) = (f64::from(rect.x) + w / 2.0, f64::from(rect.y) + h / 2.0);
        let disk = Disk {
            offset: view.offset(x, y),
            radius: w.hypot(h) / 2.0 * view.width / f64::from(view.size),
        };
        let start = skip_orbit(&high, view.point(x, y), disk.radius, max_itr);
        let mut calc = Self { high, low, view, max_itr, disk, start };
        if !calc.is_low_accurate(rect) {
            calc.start.low_from = max_itr;
        }
        calc
    }

    /// # f64 に切り替えても正しく計算できるかどうかを、一部のピクセルで確かめる
    ///
    /// 切り替える時点で隣り合うピクセルを区別できても、その後の反復で f64 では桁落ちする数式がある。
    /// 例えば 1 - cos(z) は、根の近くで f と f' の両方が 0 に近づき、早く収束したと誤って判定される
    fn is_low_accurate(&self, rect: &Rect) -> bool {
        const PIXELS: u32 = 64;
        /// 境界上のピクセルは、丸め誤差だけでも値が変わるので、少数の不一致は許容する
        const MAX_MISMATCHES: usize = 2;
        /// 黄金比の小数部. 倍数の小数部が均等に散らばるので、矩形内に偏りなくピクセルを選べる
        const GOLDEN_RATIO: f64 = 0.618_033_988_749_894_9;

        if self.start.low_from >= self.max_itr {
            return true; // f64 を使わない
        }

        let mismatches = (0..PIXELS).into_par_iter()
            .map_init(|| self.new_scratch(), |scratch, i| {
                let (tx, ty) = ((f64::from(i) * GOLDEN_RATIO).fract(), (f64::from(i) + 0.5) / f64::from(PIXELS));
                let x = rect.x + (tx * f64::from(rect.width)) as u32;
                let y = rect.y + (ty * f64::from(rect.height)) as u32;
                self.calc(x, y, scratch) != self.calc_from(self.max_itr, x, y, scratch)
            })
            .filter(|&is_mismatch| is_mismatch)
            .count();
        mismatches <= MAX_MISMATCHES
    }

    /// # 反復回数が low_from 以降の計算を f64 で行い、ピクセルの反復回数を求める
    #[inline]
    fn calc_from(&self, low_from: u16, x: u32, y: u32, (high_scratch, low_scratch): &mut <Self as PixelCalc>::Scratch) -> u16 {
        let Start { itr, ref image, .. } = self.start;
        let u = (self.view.offset(f64::from(x), f64::from(y)) - self.disk.offset) / self.disk.radius;

        let (itr, z) = if low_from <= itr {
            (itr, image.origin.to_c64() + image.delta(u))
        } else {
            let z = image.origin.clone() + C::from_c64(image.delta(u));
            match iterate(z, &self.high, high_scratch, low_from - itr) {
                Outcome::Converged(n) => return itr + n,
                Outcome::NeverConverges => return self.max_itr,
                Outcome::Unfinished(z) => (low_from, z.to_c64()),
            }
        };
        itr + calc_escape_time(z, &self.low, low_scratch, self.max_itr - itr)
    }
}

impl<C: CalcComplex> PixelCalc for SkipCalc<C> {
    type Scratch = (Scratch<C>, Scratch<C64>);

    fn new_scratch(&self) -> Self::Scratch {
        (self.high.new_scratch(), self.low.new_scratch())
    }

    #[inline]
    fn calc(&self, x: u32, y: u32, scratch: &mut Self::Scratch) -> u16 {
        self.calc_from(self.start.low_from, x, y, scratch)
    }
}

impl<C: CalcComplex> Image<C> {
    /// 反復していない円板
    fn identity(center: C, radius: f64) -> Self {
        let mut coeffs = [C64::ZERO; TERMS];
        coeffs[1] = radius.into();
        Self { origin: center, coeffs }
    }

    /// # origin からの差を求める
    #[inline]
    fn delta(&self, u: C64) -> C64 {
        self.coeffs.iter().rev().fold(C64::ZERO, |sum, a| sum * u + a)
    }
}

/// 円周上に等間隔に並ぶ点の、ある反復での値
struct Ring<C> {
    points: Vec<C>,
    mean: C,
    /// mean からの差
    deltas: Vec<C64>,
}

impl<C: CalcComplex> Ring<C> {
    fn new(points: Vec<C>) -> Self {
        let sum = points.iter().cloned().fold(C::zero(), |sum, z| sum + z);
        let mean = sum * C::from_c64((1.0 / SAMPLES as f64).into());
        let deltas = points.iter().map(|z| (z.clone() - mean.clone()).to_c64()).collect();
        Self { points, mean, deltas }
    }

    fn is_finite(&self) -> bool {
        self.deltas.iter().all(|d| d.is_finite())
    }

    fn max_norm(&self) -> f64 {
        self.points.iter().map(|z| z.to_c64().norm()).fold(0.0, f64::max)
    }

    /// # 円板の像を表す多項式を求める
    ///
    /// 正則関数のテイラー係数は、円周上の値のフーリエ係数に等しい (コーシーの積分公式)
    ///
    /// ## Returns
    /// (多項式, 近似の誤差). 誤差は、円板の像の半径に対する比率
    fn image(&self, roots: &[C64]) -> (Image<C>, f64) {
        /// 省いた項の和を、その中で最大の係数の何倍と見積もるか
        const TAIL_FACTOR: f64 = 4.0;

        let coeff = |k: usize| -> C64 {
            let sum: C64 = self.deltas.iter().enumerate()
                .map(|(j, d)| d * roots[j * k % SAMPLES].conj())
                .sum();
            sum / SAMPLES as f64
        };
        let coeffs: [C64; TERMS] = std::array::from_fn(coeff);
        let tail = (TERMS..SAMPLES).map(|k| coeff(k).norm()).fold(0.0, f64::max);

        let error = TAIL_FACTOR * tail / coeffs[1].norm();
        (Image { origin: self.mean.clone(), coeffs }, error)
    }

    /// # 以降を f64 で計算しても、隣り合うピクセルを区別できるかどうかを判定する
    fn is_resolved_in_f64(&self) -> bool {
        /// f64 への変換と、その直後の反復で生じる丸め誤差
        const ROUNDING_ERROR: f64 = 8.0 * f64::EPSILON;

        // 円周上で最も伸びていない部分の、円板に対する倍率
        let min_gap = (0..SAMPLES)
            .map(|j| (self.deltas[(j + 1) % SAMPLES] - self.deltas[j]).norm())
            .fold(f64::INFINITY, f64::min);
        let scale = min_gap / (TAU / SAMPLES as f64);
        ROUNDING_ERROR * self.max_norm() < TOLERANCE * scale
    }

    /// # self -> next の反復で、円板の中に収束する点があり得るかどうかを判定する
    fn may_converge(&self, next: &Self) -> bool {
        /// 円板の境界付近で収束するかどうかが分かれる場合に、f64 で比較する誤差の余裕
        const MARGIN: f64 = 1.0 + 1.0e-6;

        // 円板の像を多項式で表せる間は、z も step も円板内で正則なので、絶対値は円周上で最大になる。
        // そのため、円板内のどの点でも、次の2つが成り立つ
        //  |z| <= max_norm, |step - mean_step| <= deviation
        let mean_step = (self.mean.clone() - next.mean.clone()).to_c64();
        let deviation = self.deltas.iter().zip(&next.deltas)
            .map(|(d1, d2)| (d1 - d2).norm())
            .fold(0.0, f64::max);
        let min_step = mean_step.norm() - deviation;
        let threshold = CONVERGENCE_ERROR * self.max_norm().max(CONVERGENCE_SCALE_MIN);

        // NaN の場合も、収束し得るとみなす
        min_step.is_nan() || min_step <= threshold * MARGIN
    }
}

/// # C の丸め誤差によって、円板の像に生じる誤差の見積もり
///
/// C の限界に近い深さでは、多項式の係数も C の丸め誤差を含み、丸め誤差がなければ多項式で表せる像も、表せないように見える。
/// この誤差は、すべての反復を C で計算しても避けられないので、近似の誤差もその程度まで許容する
struct RoundingError {
    /// これまでの反復で生じた誤差の合計. 円板の像の半径に対する比率
    total: f64,
    /// 1回の反復で生じる誤差. 値の最下位の桁を単位とする
    ulps: f64,
}

impl RoundingError {
    /// 反復していない円板
    fn new<C: CalcComplex>(ring: &Ring<C>, radius: f64) -> Self {
        Self { total: Self::ulp(ring, radius), ulps: 1.0 }
    }

    /// 最下位の桁の、円板の像の半径に対する比率
    fn ulp<C: CalcComplex>(ring: &Ring<C>, radius: f64) -> f64 {
        C::Real::EPSILON * ring.max_norm().max(1.0) / radius
    }

    /// 最初の反復での近似の誤差から、1回の反復で生じる誤差を求める
    ///
    /// gamma などの誤差は、四則演算より何桁も大きい.
    /// 丸め誤差が問題になる深さでは、円板が極めて小さいので、1回反復した像の高次の係数は丸め誤差だけになる
    fn measure<C: CalcComplex>(&mut self, ring: &Ring<C>, radius: f64, error: f64) {
        /// 円板内に極や分岐切断がある場合に、丸め誤差とみなさないための上限
        const MAX_ULPS: f64 = 1024.0;
        self.ulps = (error / Self::ulp(ring, radius)).clamp(1.0, MAX_ULPS);
    }

    /// 1回反復した後の円板の像に合わせる. それまでの誤差は、円板と同じ倍率で拡大されるので、比率は変わらない
    fn accumulate<C: CalcComplex>(&mut self, ring: &Ring<C>, radius: f64) {
        self.total += self.ulps * Self::ulp(ring, radius);
    }

    /// 許容する近似の誤差
    fn tolerance(&self) -> f64 {
        /// 円板内に極や分岐切断がある像を、多項式で表さないための上限
        const MAX_TOLERANCE: f64 = 0.1;
        self.total.clamp(TOLERANCE, MAX_TOLERANCE)
    }
}

/// # 円周上の点を反復する
///
/// 高精度の型では1回の反復に時間がかかるので、点ごとに並列に計算する.
/// 並列化の手間を減らすために、数回の反復をまとめて計算しておく
struct RingIterator<'a, C: CalcComplex> {
    map: &'a NewtonMap<C>,
    scratches: Vec<Scratch<C>>,
    /// 点ごとの、計算済みの反復の値. 後の反復ほど前に並ぶ
    orbits: Vec<Vec<C>>,
    points: Vec<C>,
}

impl<'a, C: CalcComplex> RingIterator<'a, C> {
    /// まとめて計算する反復回数
    const BATCH: usize = 8;

    fn new(map: &'a NewtonMap<C>, points: Vec<C>) -> Self {
        Self {
            map,
            scratches: points.iter().map(|_| map.new_scratch()).collect(),
            orbits: vec![Vec::new(); points.len()],
            points,
        }
    }

    /// 次の反復の値を求める
    fn next(&mut self) -> Ring<C> {
        if self.orbits.iter().any(Vec::is_empty) {
            let map = self.map;
            self.orbits.par_iter_mut().zip(&mut self.scratches).zip(&mut self.points)
                .for_each(|((orbit, scratch), z)| {
                    for _ in 0..Self::BATCH {
                        *z = map.step(z.clone(), scratch);
                        orbit.push(z.clone());
                    }
                    orbit.reverse();
                });
        }
        Ring::new(self.orbits.iter_mut().filter_map(Vec::pop).collect())
    }
}

/// # 円板を、多項式で表せて、どの点も収束しない範囲で、できるだけ先まで反復する
fn skip_orbit<C: CalcComplex>(map: &NewtonMap<C>, center: C, radius: f64, max_itr: u16) -> Start<C> {
    let roots: Vec<C64> = (0..SAMPLES)
        .map(|j| C64::from_polar(1.0, TAU * j as f64 / SAMPLES as f64))
        .collect();
    let mut ring = Ring::new(roots.iter().map(|root| center.clone() + C::from_c64(root * radius)).collect());
    let mut rings = RingIterator::new(map, ring.points.clone());
    let mut rounding_error = RoundingError::new(&ring, radius);

    // 反復する前の円板は、当てはめをしなくても正確に表せる
    let mut start = Start { itr: 0, low_from: max_itr, image: Image::identity(center, radius) };

    // 周期軌道の検出. 方法は newton::iterate と同じ
    const FIRST_CHECKPOINT: u16 = 8;
    let mut checkpoint = ring.points.clone();
    let mut next_checkpoint = FIRST_CHECKPOINT;

    let mut can_skip = true;
    for itr in 0..max_itr {
        if !ring.is_finite() {
            break;
        }

        // 一度でも多項式で表せなくなったら、円板内に極などがあり、円周上の点だけでは収束を見落とし得る
        if itr > 0 && can_skip {
            let (image, error) = ring.image(&roots);
            let radius = image.coeffs[1].norm();
            if itr == 1 {
                rounding_error.measure(&ring, radius, error);
            }
            rounding_error.accumulate(&ring, radius);
            if error < rounding_error.tolerance() {
                start = Start { itr, low_from: max_itr, image };
            } else {
                can_skip = false;
            }
        }
        if ring.is_resolved_in_f64() {
            start.low_from = start.low_from.min(itr);
            if !can_skip {
                break; // f64 で計算できるので、これ以上先まで調べる必要はない
            }
        }

        let next = rings.next();
        // 多項式で表せない場合は早送りしないので、収束する点があってもよい
        if can_skip && ring.may_converge(&next) {
            break;
        }
        if next.points == checkpoint {
            break; // 以降も同じ軌道を繰り返す
        }
        if itr == next_checkpoint {
            checkpoint = next.points.clone();
            next_checkpoint = next_checkpoint.saturating_mul(2);
        }
        ring = next;
    }
    start
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::btm::calc_rect;
    use crate::calculate::ARITY;
    use crate::multi_precision::{ComplexF106, F106, F256, F512, MD, WrappedComplex};
    use crate::multi_precision::dashu::ComplexMD;
    use crate::newton::DirectCalc;
    use crate::special_function::{user_functions, SpecialFunctions};
    use formulac::core::ComplexNum;

    const SIZE: u16 = 64;
    const MAX_ITR: u16 = 400;
    const WHOLE: Rect = Rect { x: 0, y: 0, width: SIZE as u32, height: SIZE as u32 };

    fn map<C: CalcComplex>(formula: &str) -> NewtonMap<C> {
        let formula = formulac::Builder::<C, ARITY>::new(formula, ["z"])
            .compile_with_derivative_fused("z").unwrap();
        NewtonMap::new(formula, C::one())
    }

    fn high(re: f64, im: f64) -> ComplexF106 {
        ComplexF106::from_c64(C64::new(re, im))
    }

    /// key の値が変わる境界の点を、a と b の間で求める
    fn bisect<C: CalcComplex, K: PartialEq + Sync>(mut a: C, mut b: C, key: impl Fn(C) -> K + Sync) -> C {
        // 高精度の型では時間がかかるので、区間を 2^BITS 個に分け、並列に調べる
        const BITS: usize = 4;
        const PARTS: usize = 1 << BITS;
        let key_a = key(a.clone());
        assert!(key_a != key(b.clone()));
        let digits = -C::Real::EPSILON.log2() as usize;
        for _ in 0..digits.div_ceil(BITS) {
            let at = |i: usize| {
                let t = C::from_c64((i as f64 / PARTS as f64).into());
                a.clone() + (b.clone() - a.clone()) * t
            };
            let next = (1..PARTS).into_par_iter()
                .find_first(|&i| key(at(i)) != key_a)
                .unwrap_or(PARTS);
            (a, b) = (at(next - 1), at(next));
        }
        a
    }

    /// 収束する根が変わる境界 (フラクタルの点)
    fn fractal_point<C: CalcComplex>(map: &NewtonMap<C>, a: C, b: C) -> C {
        bisect(a, b, |z| {
            let mut scratch = map.new_scratch();
            let itr = calc_escape_time(z.clone(), map, &mut scratch, MAX_ITR);
            let root = (0..=itr).fold(z, |z, _| map.step(z, &mut scratch)).to_c64();
            ((root.re * 100.0).round(), (root.im * 100.0).round())
        })
    }

    /// 反復回数が変わる滑らかな境界
    fn contour_point(map: &NewtonMap<ComplexF106>, a: ComplexF106, b: ComplexF106) -> ComplexF106 {
        let start = calc_escape_time(a, map, &mut map.new_scratch(), MAX_ITR);
        bisect(a, b, |z| calc_escape_time(z, map, &mut map.new_scratch(), MAX_ITR) == start)
    }

    fn skip_calc(formula: &str, center: ComplexF106, width: f64, rect: &Rect) -> SkipCalc<ComplexF106> {
        SkipCalc::new(map(formula), map(formula), View { center, width, size: SIZE }, rect, MAX_ITR)
    }

    /// すべての反復を F106 で計算した結果と異なるピクセルの数
    fn count_mismatches(formula: &str, center: ComplexF106, width: f64, rect: &Rect) -> usize {
        let skip = skip_calc(formula, center, width, rect);
        let direct = DirectCalc { map: map(formula), view: View { center, width, size: SIZE }, max_itr: MAX_ITR };
        (rect.y..rect.y + rect.height).into_par_iter()
            .map_init(|| (skip.new_scratch(), direct.new_scratch()), |scratch, y| {
                (rect.x..rect.x + rect.width)
                    .filter(|&x| skip.calc(x, y, &mut scratch.0) != direct.calc(x, y, &mut scratch.1))
                    .count()
            })
            .sum()
    }

    #[test]
    fn matches_direct_calculation_on_fractal() {
        for (formula, a, b) in [
            ("z^3 - 1", high(-0.6, 0.35), high(0.9, 0.31)),
            ("z^3 - 2*z + 2", high(-1.7, 0.2), high(0.9, 0.9)),
            ("sin(z)", high(0.3, 0.2), high(2.9, 0.33)),
            ("exp(z) - z^2", high(-0.7, 0.1), high(1.6, 1.5)),
        ] {
            let center = fractal_point(&map(formula), a, b);
            for width in [1e-2, 1e-8, 1e-17, 1e-25] {
                let mismatches = count_mismatches(formula, center, width, &WHOLE);
                assert!(mismatches <= 4, "{formula}, width = {width}: {mismatches}");
            }
            // 高精度の計算を、実際に省略できていること
            for width in [1e-20, 1e-28] {
                let start = skip_calc(formula, center, width, &WHOLE).start;
                assert!(
                    start.itr > 20 && start.low_from <= start.itr,
                    "{formula}, width = {width}: {} {}", start.itr, start.low_from,
                );
            }
        }
    }

    /// F106 の限界に近い深さでも、すべての反復を F106 で計算した場合と同程度に正確なこと
    ///
    /// この深さでは F106 の直接計算も丸め誤差で変わるので、更に高精度な計算結果と比較する
    #[test]
    fn is_as_accurate_as_direct_calculation_near_limit() {
        type Exact = ComplexMD<160>;
        const STEP: usize = 4; // 時間がかかるので、ピクセルを間引いて比較する
        const WIDTH: f64 = 1e-28;
        let exact_real = |x: F106| MD::<160>::from_f64(x.to_f64()) + MD::from_f64((x - F106::from_f64(x.to_f64())).to_f64());

        for formula in ["z^3 - 1", "z^3 - 2*z + 2"] {
            let center = fractal_point(&map(formula), high(-1.7, 0.2), high(0.9, 0.9));
            let exact_center = Exact::from_parts(exact_real(center.re()), exact_real(center.im()));
            let skip = skip_calc(formula, center, WIDTH, &WHOLE);
            let exact = DirectCalc {
                map: map::<Exact>(formula),
                view: View { center: exact_center, width: WIDTH, size: SIZE },
                max_itr: MAX_ITR,
            };

            let pixels: Vec<(u32, u32)> = (0..WHOLE.height).step_by(STEP)
                .flat_map(|y| (0..WHOLE.width).step_by(STEP).map(move |x| (x, y)))
                .collect();
            let mismatches = pixels.par_iter()
                .filter(|&&(x, y)| skip.calc(x, y, &mut skip.new_scratch()) != exact.calc(x, y, &mut exact.new_scratch()))
                .count();
            assert!(mismatches * 100 <= pixels.len() * 3, "{formula}: {mismatches} / {}", pixels.len());
        }
    }

    /// 限界に近い深さの画像を、高精度の反復をほとんど使わずに、直接計算と同程度に正確に計算できること
    fn check_near_limit<C: CalcComplex>(map: impl Fn() -> NewtonMap<C>, low: NewtonMap<C64>, (a, b): (C64, C64), width: f64) {
        const STEP: usize = 8; // 直接計算には時間がかかるので、ピクセルを間引いて比較する
        let center = fractal_point(&map(), C::from_c64(a), C::from_c64(b));
        let view = || View { center: center.clone(), width, size: SIZE };
        let skip = SkipCalc::new(map(), low, view(), &WHOLE, MAX_ITR);
        assert!(
            skip.start.itr > 20 && skip.start.low_from <= skip.start.itr + 1,
            "width = {width}: {} {}", skip.start.itr, skip.start.low_from,
        );

        let direct = DirectCalc { map: map(), view: view(), max_itr: MAX_ITR };
        let pixels: Vec<(u32, u32)> = (0..WHOLE.height).step_by(STEP)
            .flat_map(|y| (0..WHOLE.width).step_by(STEP).map(move |x| (x, y)))
            .collect();
        let mismatches = pixels.par_iter()
            .filter(|&&(x, y)| skip.calc(x, y, &mut skip.new_scratch()) != direct.calc(x, y, &mut direct.new_scratch()))
            .count();
        assert!(mismatches <= 3, "width = {width}: {mismatches} / {}", pixels.len());
    }

    #[test]
    fn high_precisions_are_accurate_near_limit() {
        const POINTS: (C64, C64) = (C64::new(-0.6, 0.35), C64::new(0.9, 0.31));
        check_near_limit(|| map::<WrappedComplex<F256>>("z^3 - 1"), map("z^3 - 1"), POINTS, 1e-71);
        check_near_limit(|| map::<WrappedComplex<F512>>("z^3 - 1"), map("z^3 - 1"), POINTS, 1e-148);
    }

    /// 誤差が四則演算より大きい関数でも、丸め誤差を、多項式で表せない像と誤って判定しないこと
    #[test]
    fn skips_despite_rounding_errors_of_special_functions() {
        fn special_map<C: CalcComplex + SpecialFunctions>(formula: &str) -> NewtonMap<C> {
            let formula = formulac::Builder::<C, ARITY>::new(formula, ["z"])
                .with_user_functions(user_functions())
                .compile_with_derivative_fused("z").unwrap();
            NewtonMap::new(formula, C::one())
        }
        for (formula, a, b, width) in [
            ("gamma(z) - 1", C64::new(1.3, 0.2), C64::new(3.4, 0.4), 1e-28),
            // |z| に比例して丸め誤差が大きくなる分、限界が浅い
            ("zeta(z)", C64::new(0.6, 14.5), C64::new(0.7, 20.5), 1e-26),
        ] {
            check_near_limit(|| special_map::<ComplexF106>(formula), special_map(formula), (a, b), width);
        }
    }

    /// 画像が滑らかな等高線だけを含み、f64 に切り替えられない場合
    #[test]
    fn matches_direct_calculation_on_contour() {
        for (formula, a, b) in [
            ("z^3 - 1", high(1.05, 0.02), high(1.6, 0.9)),
            ("sin(z)", high(3.1, 0.02), high(1.8, 0.5)),
        ] {
            // 等高線の真上のピクセルは、丸め誤差で値が変わるので、少しずらす
            let center = contour_point(&map(formula), a, b) + high(1e-23, 1e-23);
            let skip = skip_calc(formula, center, 1e-20, &WHOLE);
            let image = calc_rect(&skip, &WHOLE);
            assert!(image.iter().any(|&v| v != image[0]), "{formula}: no contour");
            assert_eq!(count_mismatches(formula, center, 1e-20, &WHOLE), 0, "{formula}");
        }
    }

    /// 画像の中に、f' = 0 の点に写る点がある場合
    #[test]
    fn matches_direct_calculation_around_critical_point() {
        // N(z) = 0 となる点. z^3 - 1 の導関数は 0 で 0 になる
        let map = map::<ComplexF106>("z^3 - 1");
        let half = F106::from_f64(0.5);
        let preimage = ComplexF106::from_parts(-(half.ln() / F106::from_f64(3.0)).exp(), F106::from_f64(0.0));
        assert!(map.step(preimage, &mut map.new_scratch()).to_c64().norm() < 1e-30);

        for center in [high(0.0, 0.0), preimage] {
            for width in [1e-3, 1e-20] {
                let mismatches = count_mismatches("z^3 - 1", center, width, &WHOLE);
                assert!(mismatches <= 4, "{center:?}, width = {width}: {mismatches}");
            }
        }
    }

    /// 画像の中に根がある場合. 円周上の点より、内側の点のほうが早く収束する
    #[test]
    fn matches_direct_calculation_around_root() {
        for (formula, root) in [("z^3 - 1", 1.0), ("sin(z)", 0.0), ("z^2 - z", 0.0)] {
            for width in [0.3, 1e-2, 1e-3, 1e-5, 1e-20] {
                let mismatches = count_mismatches(formula, high(root, 0.0), width, &WHOLE);
                assert_eq!(mismatches, 0, "{formula}, width = {width}");
            }
        }
    }

    /// 画像の中を分岐切断が横切る場合
    #[test]
    fn matches_direct_calculation_across_branch_cut() {
        for formula in ["sqrt(z) + z^2 + 1", "ln(z) + z", "z^2.5 - 1"] {
            for center in [high(-0.7, 0.0), high(-1.3, 0.0)] {
                for width in [1e-3, 1e-20] {
                    let mismatches = count_mismatches(formula, center, width, &WHOLE);
                    assert!(mismatches <= 4, "{formula} at {center:?}, width = {width}: {mismatches}");
                }
            }
        }
    }

    /// f と f' が同時に 0 に近づき、f64 では桁落ちする場合
    #[test]
    fn matches_direct_calculation_with_cancellation() {
        // cosh(z) = cos(iz) なので、虚軸に沿って同じ構造が現れる
        for (formula, axis) in [("1 - cos(z)", high(1.0, 0.0)), ("cosh(z) - 1", high(0.0, 1.0))] {
            let center = fractal_point(&map(formula), high(0.5, 0.4) * axis, high(5.5, 0.3) * axis);
            let mismatches = count_mismatches(formula, center, 1e-20, &WHOLE);
            assert!(mismatches <= 4, "{formula}: {mismatches}");
        }
    }

    /// 収束しない周期軌道に入る場合に、最大反復回数まで早送りの準備を続けないこと
    #[test]
    fn stops_skipping_on_periodic_orbit() {
        use std::sync::atomic::{AtomicUsize, Ordering};
        static CALLS: AtomicUsize = AtomicUsize::new(0);

        let probe = formulac::UserFn::new("probe", |[z]: [ComplexF106; ARITY]| {
            CALLS.fetch_add(1, Ordering::Relaxed);
            z
        }).with_derivative([formulac::UserFn::new("probe'", |[_]: [ComplexF106; ARITY]| high(1.0, 0.0))]).unwrap();
        // z = 0 付近は 0 -> 1 -> 0 -> ... の周期軌道に引き込まれる
        let formula = formulac::Builder::<ComplexF106, ARITY>::new("probe(z)^3 - 2*z + 2", ["z"])
            .with_user_functions([probe])
            .compile_with_derivative_fused("z").unwrap();
        skip_orbit(&NewtonMap::new(formula, high(1.0, 0.0)), high(0.01, 0.02), 1e-20, u16::MAX);

        let calls_per_sample = CALLS.load(Ordering::Relaxed) / SAMPLES;
        assert!(calls_per_sample < 200, "{calls_per_sample}");
    }

    /// 画像を分割して計算しても、全体を計算した結果と一致すること
    #[test]
    fn tiles_match_whole_image() {
        let center = fractal_point(&map("z^3 - 1"), high(-0.6, 0.35), high(0.9, 0.31));
        for rect in [
            Rect { x: 0, y: 0, width: 64, height: 3 },
            Rect { x: 61, y: 5, width: 3, height: 59 },
            Rect { x: 20, y: 30, width: 1, height: 1 },
        ] {
            assert_eq!(count_mismatches("z^3 - 1", center, 1e-20, &rect), 0, "{rect:?}");
        }
    }
}
