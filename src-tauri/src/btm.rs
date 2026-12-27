use bitvec::prelude::*;
use formulac::core::ComplexNum;
use formulac::{
    CompiledFormulas,
    Scratch,
};
use rayon::prelude::*;
use std::ops::{
    Add,
    Div,
};
use std::collections::VecDeque;
use crate::calculate::{
    ARITY,
};
use crate::multi_precision::RealMath;

const UNCALCULATED: u16 = u16::MAX;

type PushedFlags = BitSlice<u8, Lsb0>;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Coordinates {
    pub x: i64,
    pub y: i64,
}

impl Coordinates {
    #[inline]
    const fn all_directions() -> [Self; 8] {
        [
            Self { x: -1, y: -1 }, Self { x: 0, y: -1 }, Self { x: 1, y: -1 },
            Self { x: -1, y:  0 },                       Self { x: 1, y:  0 },
            Self { x: -1, y:  1 }, Self { x:  0, y: 1 }, Self { x: 1, y:  1 }
        ]
    }

    /// # 指定された矩形内の座標かどうかを判定する
    ///
    /// ## Returns
    ///  - true: `{0, 0} <= self < {width, height}`
    ///  - false: `self < {0, 0}` or `{width, height} <= self`
    #[inline]
    fn is_in_rect(&self, width: i64, height: i64) -> bool {
        (0 <= self.x && self.x < width) && (0 <= self.y && self.y < height)
    }

    /// # 2次元配列用の引数[y][x]の組から、1次元配列用の引数[idx]を計算する
    #[inline]
    fn to_index(&self, width: i64) -> usize {
        (self.y * width + self.x) as usize
    }
}

impl Add for Coordinates {
    type Output = Self;
    fn add(self, rhs: Self) -> Self::Output {
        Self { x: self.x + rhs.x, y: self.y + rhs.y }
    }
}

pub struct CalcInfo<C>
where
    C: ComplexNum<Real: RealMath + Send + Sync> + Div<Output = C> + Send + Sync + 'static,
{
    pub start:  Coordinates,
    pub width:  u32,
    pub height: u32,
    pub max_itr:u16,
    pub size:   C::Real,
    pub center: C,
    pub range:  C::Real,
    pub newton: CompiledFormulas<C, ARITY, 2>, // [f, f']
    pub coeff:  C
}

impl<C> CalcInfo<C>
where
    C: ComplexNum<Real: RealMath + Send + Sync> + Div<Output = C> + Send + Sync + 'static,
{
    /// ## Params
    ///  - x, y: top-left coordinates of rectangle
    ///  - w, h: width and height of rectangle
    ///  - max_iter: max iterator counter of newton-method loop
    ///  - size: the number of pixels in the complex plane axis
    ///  - center: center coordinates of whole complex plane
    ///  - range: the range value of whole complex plane axis (Δx = Δy)
    pub fn new(
        x: u32, y: u32, w: u32, h: u32,
        max_itr: u16, size: C::Real, center: C, range: C::Real,
        newton: CompiledFormulas<C, ARITY, 2>,
        coeff: C,
    ) -> Self {
        Self {
            start: Coordinates{ x: x as i64, y: y as i64 },
            width: w, height: h,
            max_itr, size, center, range, newton,
            coeff,
        }
    }

    #[inline]
    fn get_complex(&self, x: i64, y: i64) -> C {
        let size = self.size.clone();
        let range = self.range.clone();
        let center = self.center.clone();
        let half = C::Real::from_f64(0.5);
        let x = C::Real::from_f64((self.start.x + x) as f64);
        let y = C::Real::from_f64((self.start.y + y) as f64);

        C::from_parts(
            (x / size.clone() - half.clone()) * range.clone() + center.re(),
            (y / size - half) * range + center.im()
        )
    }
}

#[inline]
fn newton_method<C>(
    z: C, a: C,
    newton: &CompiledFormulas<C, ARITY, 2>, scratch: &mut Scratch<C>,
) -> C
where
    C: ComplexNum<Real: RealMath + Send + Sync> + Div<Output = C> + Send + Sync + 'static,
{
    let [f, df] = newton.eval_with_scratch(&[z.clone()], scratch);
    let step = f / df;
    z - if a.is_one() { step } else { step * a }
}

/// # |lhs - rhs| / max(|lhs|, 1e-16) < relative_error かどうかを判定する
///
/// 0 に収束するときは、相対誤差だけでは、値が丸め誤差で 0 になるまで収束と判定されず、
/// 反復回数が計算精度によって変わる。そのため、|lhs| に下限を設ける
#[inline]
fn is_same<C>(lhs: &C, rhs: &C, relative_error: C::Real) -> bool
where
    C: ComplexNum<Real: RealMath + Send + Sync> + Div<Output = C> + Send + Sync + 'static,
{
    // |lhs| の下限の2乗。大きくすると 0 に近い根を区別できず、小さくすると f64 の丸め誤差の影響を受ける
    const NORM_SQR_MIN: f64 = 1.0e-32;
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
    C: ComplexNum<Real: RealMath>,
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
    C: ComplexNum<Real: RealMath>,
{
    let has_same_sign = |l: C::Real, r: C::Real| l.is_sign_negative() == r.is_sign_negative();
    lhs == rhs && has_same_sign(lhs.re(), rhs.re()) && has_same_sign(lhs.im(), rhs.im())
}

fn calc_escape_time<C>(
    z: C, a: &C,
    newton: &CompiledFormulas<C, ARITY, 2>, scratch: &mut Scratch<C>,
    max_itr: u16,
) -> u16
where
    C: ComplexNum<Real: RealMath + Send + Sync> + Div<Output = C> + Send + Sync + 'static,
{
    let mut z1 = z;
    let epsilon: C::Real = C::Real::from_f64(10e-5);

    // 周期軌道の検出 (Brent の方法): 過去の値を1つ保持し、更新間隔を2倍ずつ延ばすことで、任意の周期を検出する
    const FIRST_CHECKPOINT: u16 = 8;
    let mut checkpoint = z1.clone();
    let mut next_checkpoint = FIRST_CHECKPOINT;

    for n in 0..max_itr {
        let z2 = newton_method(z1.clone(), a.clone(), newton, scratch);

        if is_same(&z1, &z2, epsilon.clone()) {
            return n;
        }
        if is_nan(&z2) {
            break; // 以降も NaN のままで、収束しない
        }
        if is_identical(&z2, &checkpoint) {
            break; // 以降も同じ軌道を繰り返し、収束しない
        }
        if n == next_checkpoint {
            checkpoint = z2.clone();
            next_checkpoint = next_checkpoint.saturating_mul(2);
        }

        z1 = z2;
    }

    max_itr
}

/// # 値をセットし、境界条件ならqueueに追加
#[inline]
fn update_boundary(
    buffer: &mut [u16],
    is_pushed: &mut PushedFlags,
    queue: &mut VecDeque<Coordinates>,
    idx: usize,
    prev_idx: usize,
    coord: Coordinates,
    val: u16,
) {
    buffer[idx] = val;
    if !is_pushed[idx] && (val != buffer[prev_idx]) {
        is_pushed.set(idx, true);
        queue.push_back(coord);
    }
}

fn calc_edge<C>(
    buffer: &mut [u16],
    is_pushed: &mut PushedFlags,
    boundaries: &mut VecDeque<Coordinates>,
    info: &CalcInfo<C>,
    scratch: &mut Scratch<C>,
)
where
    C: ComplexNum<Real: RealMath + Send + Sync> + Div<Output = C> + Send + Sync + 'static,
{
    let w: i64 = info.width as i64;
    let h = info.height as i64;

    // 上辺 (y=0)
    let idx_start = 0;
    buffer[idx_start] = calc_escape_time(info.get_complex(0, 0), &info.coeff, &info.newton, scratch, info.max_itr);
    for x in 1..w {
        let idx = x as usize;
        let val = calc_escape_time(info.get_complex(x, 0), &info.coeff, &info.newton, scratch, info.max_itr);
        update_boundary(buffer, is_pushed, boundaries, idx, idx - 1, Coordinates { x, y: 0 }, val);
    }

    // 下辺 (y=h-1)
    let y_bottom = h - 1;
    let offset_bottom = (y_bottom * w) as usize;
    buffer[offset_bottom] = calc_escape_time(info.get_complex(0, y_bottom), &info.coeff, &info.newton, scratch, info.max_itr);
    for x in 1..w {
        let idx = offset_bottom + x as usize;
        let val = calc_escape_time(info.get_complex(x, y_bottom), &info.coeff, &info.newton, scratch, info.max_itr);
        update_boundary(buffer, is_pushed, boundaries, idx, idx - 1, Coordinates { x, y: y_bottom }, val);
    }

    // 右辺・左辺 (y=1..h-1)
    for y in 1..(h - 1) {
        for x in [0, w - 1] {
            let idx = ((y * w) + x) as usize;
            let idx_above = idx - w as usize ; // 上のマスと比較
            let val = calc_escape_time(info.get_complex(x, y), &info.coeff, &info.newton, scratch, info.max_itr);
            update_boundary(buffer, is_pushed, boundaries, idx, idx_above, Coordinates { x, y }, val);
        }
    }
}

fn track_boundary<C>(
    buffer: &mut [u16],
    is_pushed: &mut PushedFlags,
    boundaries: &mut VecDeque<Coordinates>,
    info: &CalcInfo<C>,
    scratch: &mut Scratch<C>,
)
where
    C: ComplexNum<Real: RealMath + Send + Sync> + Div<Output = C> + Send + Sync + 'static,
{
    let w = info.width as i64;
    let h = info.height as i64;

    while let Some(boundary) = boundaries.pop_back() {
        let boundary_val = buffer[boundary.to_index(w)];

        for d in Coordinates::all_directions() {
            let target = boundary + d;
            if !target.is_in_rect(w, h) {
                continue;
            }

            let idx = target.to_index(w);
            if buffer[idx] == UNCALCULATED {
                buffer[idx] = calc_escape_time(info.get_complex(target.x, target.y), &info.coeff, &info.newton, scratch, info.max_itr);
            }
            if (buffer[idx] != boundary_val) && !is_pushed[idx] {
                is_pushed.set(idx, true);
                boundaries.push_back(target);
            }
        }
    }
}

fn fill_in_the_rest(buffer: &mut [u16], width: u32, height: u32)
{
    let w = width as usize;
    let h = height as usize;

    for y in 1..(h - 1) {
        let row_start = y * w;
        let mut fill_value = buffer[row_start];

        for x in 1..(w - 1) {
            let idx = row_start + x;
            match buffer[idx] {
                UNCALCULATED => buffer[idx] = fill_value,
                other => fill_value = other, // 計算済みのセルに当たったら、使用する値を更新
            }
        }
    }
}

/// # 長さ len を task_num 個にほぼ均等に分割し、(開始位置, 長さ) を返す
fn split_evenly(len: u32, task_num: u32) -> impl Iterator<Item = (u32, u32)> {
    let (base, rest) = (len / task_num, len % task_num);
    (0..task_num).map(move |i| (base * i + i.min(rest), base + u32::from(i < rest)))
}

fn create_split_infos<C>(info: &CalcInfo<C>, task_num: u32, is_horizontal_split: bool) -> Vec<CalcInfo<C>>
where
    C: ComplexNum<Real: RealMath + Send + Sync> + Div<Output = C> + Send + Sync + 'static,
{
    let x = info.start.x as u32;
    let y = info.start.y as u32;
    let len = if is_horizontal_split { info.width } else { info.height };

    split_evenly(len, task_num)
        .map(|(offset, len)| {
            let (x, y, w, h) = if is_horizontal_split {
                (x + offset, y, len, info.height)
            } else {
                (x, y + offset, info.width, len)
            };
            CalcInfo::new(
                x, y, w, h, info.max_itr, info.size.clone(), info.center.clone(), info.range.clone(),
                info.newton.clone(), info.coeff.clone(),
            )
        })
        .collect()
}

fn calc_rect_parallel<C>(info: &CalcInfo<C>) -> Vec<u16>
where
    C: ComplexNum<Real: RealMath + Send + Sync> + Div<Output = C> + Send + Sync + 'static,
{
    let w = info.width as usize;
    let h = info.height as usize;
    let len = w * h;

    let mut boundaries = VecDeque::new();
    let mut is_pushed = bitvec![u8, Lsb0; 0 /* false  */; len];
    let mut buffer = vec![UNCALCULATED; len];
    let mut scratch = info.newton.new_scratch();

    calc_edge(&mut buffer, &mut is_pushed, &mut boundaries, info, &mut scratch);
    track_boundary(&mut buffer, &mut is_pushed, &mut boundaries, info, &mut scratch);
    fill_in_the_rest(&mut buffer, info.width, info.height);

    buffer
}

pub fn calc_rect<C>(info: CalcInfo<C>) -> Vec<u16>
where
    C: ComplexNum<Real: RealMath + Send + Sync> + Div<Output = C> + Send + Sync + 'static,
{
    const TASKS_RATE: usize = 8; // フラクタルは場所によって計算コストが大幅に異なるので、タスクを細かく分割するように補正をかける
    const MIN_TASK_LEN: usize = 8; // 細かく分割しすぎると、境界追跡で内部の計算を省略できなくなる
    let w = info.width as usize;
    let h = info.height as usize;
    if w == 0 || h == 0 {
        return Vec::new();
    }

    let is_horizontal = info.width > info.height;
    let n = (rayon::current_num_threads() * TASKS_RATE)
        .min(w.max(h) / MIN_TASK_LEN)
        .max(1) as u32;
    let infos = create_split_infos(&info, n, is_horizontal);

    let mut buffer = vec![UNCALCULATED; w * h];
    let results: Vec<Vec<u16>> = infos.into_par_iter()
        .map(|info| calc_rect_parallel(&info))
        .collect();

    if is_horizontal {
        let mut x_offset = 0;
        for result in results {
            let sub_w = result.len() / h;
            for y in 0..h {
                let start = y * w + x_offset;
                let sub_start = y * sub_w;
                buffer[start..(start+sub_w)].copy_from_slice(&result[sub_start..(sub_start+sub_w)]);
            }
            x_offset += sub_w;
        }
    } else {
        let mut offset = 0;
        for result in results {
            let len = result.len();
            buffer[offset..(offset+len)].copy_from_slice(&result);
            offset += len;
        }
    }

    buffer
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_complex::Complex;
    use num_traits::{
        One,
        Zero,
    };

    fn info(w: u32, h: u32) -> CalcInfo<Complex<f64>> {
        let newton = formulac::Builder::new("z^3 - 1", ["z"])
            .compile_with_derivative_fused("z").unwrap();
        CalcInfo::new(0, 0, w, h, 64, 512.0, Complex::zero(), 2.0, newton, Complex::one())
    }

    #[test]
    fn split_evenly_covers_whole_range() {
        for (len, n) in [(512, 192), (512, 64), (7, 7), (1, 1), (100, 3)] {
            let mut next = 0;
            for (start, size) in split_evenly(len, n) {
                assert_eq!(start, next);
                assert!(size == len / n || size == len / n + 1);
                next += size;
            }
            assert_eq!(next, len);
        }
    }

    /// タスク数より小さい矩形でも panic せず、各ピクセルを個別に計算した値と一致すること
    #[test]
    fn calc_rect_of_small_sizes() {
        for (w, h) in [(0, 5), (5, 0), (1, 1), (1, 40), (40, 1), (2, 3), (20, 156), (156, 20)] {
            let result = calc_rect(info(w, h));
            assert_eq!(result.len(), (w * h) as usize);

            let info = info(w, h);
            let mut scratch = info.newton.new_scratch();
            let mismatch = result.iter().enumerate().filter(|(i, val)| {
                let (x, y) = (*i as i64 % w as i64, *i as i64 / w as i64);
                **val != calc_escape_time(info.get_complex(x, y), &info.coeff, &info.newton, &mut scratch, info.max_itr)
            }).count();
            assert_eq!(mismatch, 0, "{w}x{h}");
        }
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
        let mut scratch = newton.new_scratch();

        for z in [Complex::zero(), Complex::new(0.01, 0.02), Complex::new(-0.03, 0.0)] {
            CALLS.store(0, Ordering::Relaxed);
            assert_eq!(calc_escape_time(z, &Complex::one(), &newton, &mut scratch, MAX_ITR), MAX_ITR);
            assert!(CALLS.load(Ordering::Relaxed) < 200, "{z}: {} calls", CALLS.load(Ordering::Relaxed));
        }
    }

    /// 周期軌道の検出の有無で、反復回数が変わらないこと
    #[test]
    fn cycle_detection_keeps_escape_time() {
        const MAX_ITR: u16 = 300;
        for formula in ["z^3 - 1", "z^3 - 2*z + 2", "z^2 + 1", "sqrt(z) + z^2 + 1", "ln(z) + z"] {
            let newton = formulac::Builder::<Complex<f64>, ARITY>::new(formula, ["z"])
                .compile_with_derivative_fused("z").unwrap();
            let mut scratch = newton.new_scratch();
            for i in 0..41 * 41 {
                let start = Complex::new((i % 41) as f64 / 10.0 - 2.0, (i / 41) as f64 / 10.0 - 2.0);
                let mut z = start;
                let expected = (0..MAX_ITR).find(|_| {
                    let next = newton_method(z, Complex::one(), &newton, &mut scratch);
                    is_same(&std::mem::replace(&mut z, next), &next, 10e-5)
                }).unwrap_or(MAX_ITR);
                let actual = calc_escape_time(start, &Complex::one(), &newton, &mut scratch, MAX_ITR);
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
            let lo = formulac::Builder::<Complex<f64>, ARITY>::new(formula, ["z"])
                .compile_with_derivative_fused("z").unwrap();
            let hi = formulac::Builder::<ComplexF106, ARITY>::new(formula, ["z"])
                .compile_with_derivative_fused("z").unwrap();
            let (mut lo_scratch, mut hi_scratch) = (lo.new_scratch(), hi.new_scratch());

            for i in 0..21 * 21 {
                let (re, im) = ((i % 21) as f64 / 25.0 - 0.41, (i / 21) as f64 / 25.0 - 0.39);
                let z = ComplexF106::from_parts(F106::from_f64(re), F106::from_f64(im));
                assert_eq!(
                    calc_escape_time(Complex::new(re, im), &Complex::one(), &lo, &mut lo_scratch, MAX_ITR),
                    calc_escape_time(z, &ComplexF106::one(), &hi, &mut hi_scratch, MAX_ITR),
                    "{formula} at ({re}, {im})",
                );
            }
        }
    }

    /// 根が 0 の場合も、F106 で収束と判定されること
    #[test]
    fn root_at_zero_converges_in_f106() {
        use crate::multi_precision::{ComplexF106, F106};

        let newton = formulac::Builder::<ComplexF106, ARITY>::new("sin(z) - z/2", ["z"])
            .compile_with_derivative_fused("z").unwrap();
        let mut scratch = newton.new_scratch();
        let z = ComplexF106::from_parts(F106::from_f64(-0.609375), F106::from_f64(-0.75));
        assert!(calc_escape_time(z, &ComplexF106::one(), &newton, &mut scratch, 64) < 20);
    }
}
