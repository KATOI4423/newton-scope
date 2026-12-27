use bitvec::prelude::*;
use formulac::core::ComplexNum;
use formulac::{
    CompiledFormula,
    Scratch,
};
use num_traits::Zero;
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
    pub func:   CompiledFormula<C, ARITY>,
    pub deriv:  CompiledFormula<C, ARITY>,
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
        func: CompiledFormula<C, ARITY>, deriv: CompiledFormula<C, ARITY>,
        coeff: C,
    ) -> Self {
        Self {
            start: Coordinates{ x: x as i64, y: y as i64 },
            width: w, height: h,
            max_itr, size, center, range, func, deriv,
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
    func: &CompiledFormula<C, ARITY>, fs: &mut Scratch<C>,
    deriv: &CompiledFormula<C, ARITY>, ds: &mut Scratch<C>,
) -> C
where
    C: ComplexNum<Real: RealMath + Send + Sync> + Div<Output = C> + Send + Sync + 'static,
{
    let args = [z.clone()];
    z - func.eval_with_scratch(&args, fs) / deriv.eval_with_scratch(&args, ds) * a
}

#[inline]
fn is_same<C>(lhs: &C, rhs: &C, relative_error: C::Real) -> bool
where
    C: ComplexNum<Real: RealMath + Send + Sync> + Div<Output = C> + Send + Sync + 'static,
{
    let delta = lhs.clone() - rhs.clone();

    if !(lhs.re().is_zero() && lhs.im().is_zero()) {
        (delta / lhs.clone()).abs() < relative_error
    } else if !(rhs.re().is_zero() && rhs.im().is_zero()) {
        (delta / rhs.clone()).abs() < relative_error
    } else {
        true
    }
}

fn calc_escape_time<C>(
    z: C, a: &C,
    func: &CompiledFormula<C, ARITY>, fs: &mut Scratch<C>,
    deriv: &CompiledFormula<C, ARITY>, ds: &mut Scratch<C>,
    max_itr: u16,
) -> u16
where
    C: ComplexNum<Real: RealMath + Send + Sync> + Div<Output = C> + Send + Sync + 'static,
{
    let mut z1 = z;
    let epsilon: C::Real = C::Real::from_f64(10e-5);

    for n in 0..max_itr {
        let z2 = newton_method(z1.clone(), a.clone(), func, fs, deriv, ds);

        if is_same(&z1, &z2, epsilon.clone()) {
            return n;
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
    fs: &mut Scratch<C>, ds: &mut Scratch<C>,
)
where
    C: ComplexNum<Real: RealMath + Send + Sync> + Div<Output = C> + Send + Sync + 'static,
{
    let w: i64 = info.width as i64;
    let h = info.height as i64;

    // 上辺 (y=0)
    let idx_start = 0;
    buffer[idx_start] = calc_escape_time(info.get_complex(0, 0), &info.coeff, &info.func, fs, &info.deriv, ds, info.max_itr);
    for x in 1..w {
        let idx = x as usize;
        let val = calc_escape_time(info.get_complex(x, 0), &info.coeff, &info.func, fs, &info.deriv, ds, info.max_itr);
        update_boundary(buffer, is_pushed, boundaries, idx, idx - 1, Coordinates { x, y: 0 }, val);
    }

    // 下辺 (y=h-1)
    let y_bottom = h - 1;
    let offset_bottom = (y_bottom * w) as usize;
    buffer[offset_bottom] = calc_escape_time(info.get_complex(0, y_bottom), &info.coeff, &info.func, fs, &info.deriv, ds, info.max_itr);
    for x in 1..w {
        let idx = offset_bottom + x as usize;
        let val = calc_escape_time(info.get_complex(x, y_bottom), &info.coeff, &info.func, fs, &info.deriv, ds, info.max_itr);
        update_boundary(buffer, is_pushed, boundaries, idx, idx - 1, Coordinates { x, y: y_bottom }, val);
    }

    // 右辺・左辺 (y=1..h-1)
    for y in 1..(h - 1) {
        for x in [0, w - 1] {
            let idx = ((y * w) + x) as usize;
            let idx_above = idx - w as usize ; // 上のマスと比較
            let val = calc_escape_time(info.get_complex(x, y), &info.coeff, &info.func, fs, &info.deriv, ds, info.max_itr);
            update_boundary(buffer, is_pushed, boundaries, idx, idx_above, Coordinates { x, y }, val);
        }
    }
}

fn track_boundary<C>(
    buffer: &mut [u16],
    is_pushed: &mut PushedFlags,
    boundaries: &mut VecDeque<Coordinates>,
    info: &CalcInfo<C>,
    fs: &mut Scratch<C>, ds: &mut Scratch<C>,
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
                buffer[idx] = calc_escape_time(info.get_complex(target.x, target.y), &info.coeff, &info.func, fs, &info.deriv, ds, info.max_itr);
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

fn create_split_infos<C>(info: &CalcInfo<C>, task_num: usize, is_horizontal_split: bool) -> Vec<CalcInfo<C>>
where
    C: ComplexNum<Real: RealMath + Send + Sync> + Div<Output = C> + Send + Sync + 'static,
{
    let x = info.start.x as u32;
    let y = info.start.y as u32;
    let mut infos = Vec::with_capacity(task_num);

    if is_horizontal_split {
        let dw = info.width / task_num as u32;
        for i in 0..task_num as u32 {
            let x = x + dw * i;
            let w = if i as usize == (task_num - 1) {
                info.width - (dw * i)
            } else {
                dw
            };
            infos.push(CalcInfo::new(
                x, y, w, info.height, info.max_itr, info.size.clone(), info.center.clone(), info.range.clone(),
                info.func.clone(), info.deriv.clone(), info.coeff.clone(),
            ));
        }
    } else {
        let dh = info.height / task_num as u32;
        for i in 0..task_num as u32 {
            let y = y + dh * i;
            let h = if i as usize == (task_num - 1) {
                info.height - (dh * i)
            } else {
                dh
            };
            infos.push(CalcInfo::new(
                x, y, info.width, h, info.max_itr, info.size.clone(), info.center.clone(), info.range.clone(),
                info.func.clone(), info.deriv.clone(), info.coeff.clone(),
            ));
        }
    }

    infos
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
    let mut fs = info.func.new_scratch();
    let mut ds = info.deriv.new_scratch();

    calc_edge(&mut buffer, &mut is_pushed, &mut boundaries, &info, &mut fs, &mut ds);
    track_boundary(&mut buffer, &mut is_pushed, &mut boundaries, &info, &mut fs, &mut ds);
    fill_in_the_rest(&mut buffer, info.width, info.height);

    buffer
}

pub fn calc_rect<C>(info: CalcInfo<C>) -> Vec<u16>
where
    C: ComplexNum<Real: RealMath + Send + Sync> + Div<Output = C> + Send + Sync + 'static,
{
    const TASKS_RATE: usize = 8; // フラクタルは場所によって計算コストが大幅に異なるので、タスクを細かく分割するように補正をかける
    let n = (rayon::current_num_threads() * TASKS_RATE).max(1);
    let w = info.width as usize;
    let h = info.height as usize;

    let is_horizontal = info.width > info.height;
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
