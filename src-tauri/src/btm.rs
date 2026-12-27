use bitvec::prelude::*;
use rayon::prelude::*;
use std::ops::Add;
use std::collections::VecDeque;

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

/// 1ピクセルの反復回数の計算方法
///
/// 境界追跡法は「どのピクセルを計算するか」だけを決め、値の計算方法には依存しない
pub trait PixelCalc: Sync {
    /// 計算に使う作業領域. スレッドごとに作る
    type Scratch;

    fn new_scratch(&self) -> Self::Scratch;

    /// # 画像全体の左上を原点とする位置 (x, y) のピクセルの反復回数を計算する
    fn calc(&self, x: u32, y: u32, scratch: &mut Self::Scratch) -> u16;
}

/// 画像内の矩形領域
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rect {
    pub x: u32,
    pub y: u32,
    pub width: u32,
    pub height: u32,
}

/// 矩形内の座標のピクセルを計算する
#[inline]
fn calc_at<P: PixelCalc>(pixel: &P, rect: &Rect, x: i64, y: i64, scratch: &mut P::Scratch) -> u16 {
    // 矩形内の座標なので、負にならず u32 に収まる
    pixel.calc(rect.x + x as u32, rect.y + y as u32, scratch)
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

fn calc_edge<P: PixelCalc>(
    buffer: &mut [u16],
    is_pushed: &mut PushedFlags,
    boundaries: &mut VecDeque<Coordinates>,
    pixel: &P,
    rect: &Rect,
    scratch: &mut P::Scratch,
)
{
    let w: i64 = i64::from(rect.width);
    let h = i64::from(rect.height);

    // 上辺 (y=0)
    let idx_start = 0;
    buffer[idx_start] = calc_at(pixel, rect, 0, 0, scratch);
    for x in 1..w {
        let idx = x as usize;
        let val = calc_at(pixel, rect, x, 0, scratch);
        update_boundary(buffer, is_pushed, boundaries, idx, idx - 1, Coordinates { x, y: 0 }, val);
    }

    // 下辺 (y=h-1)
    let y_bottom = h - 1;
    let offset_bottom = (y_bottom * w) as usize;
    buffer[offset_bottom] = calc_at(pixel, rect, 0, y_bottom, scratch);
    for x in 1..w {
        let idx = offset_bottom + x as usize;
        let val = calc_at(pixel, rect, x, y_bottom, scratch);
        update_boundary(buffer, is_pushed, boundaries, idx, idx - 1, Coordinates { x, y: y_bottom }, val);
    }

    // 右辺・左辺 (y=1..h-1)
    for y in 1..(h - 1) {
        for x in [0, w - 1] {
            let idx = ((y * w) + x) as usize;
            let idx_above = idx - w as usize ; // 上のマスと比較
            let val = calc_at(pixel, rect, x, y, scratch);
            update_boundary(buffer, is_pushed, boundaries, idx, idx_above, Coordinates { x, y }, val);
        }
    }
}

fn track_boundary<P: PixelCalc>(
    buffer: &mut [u16],
    is_pushed: &mut PushedFlags,
    boundaries: &mut VecDeque<Coordinates>,
    pixel: &P,
    rect: &Rect,
    scratch: &mut P::Scratch,
)
{
    let w = i64::from(rect.width);
    let h = i64::from(rect.height);

    while let Some(boundary) = boundaries.pop_back() {
        let boundary_val = buffer[boundary.to_index(w)];

        for d in Coordinates::all_directions() {
            let target = boundary + d;
            if !target.is_in_rect(w, h) {
                continue;
            }

            let idx = target.to_index(w);
            if buffer[idx] == UNCALCULATED {
                buffer[idx] = calc_at(pixel, rect, target.x, target.y, scratch);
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

/// # 矩形を、長辺の方向に task_num 個に分割する
fn split_rect(rect: &Rect, task_num: u32) -> Vec<Rect> {
    if rect.width > rect.height {
        split_evenly(rect.width, task_num)
            .map(|(offset, width)| Rect { x: rect.x + offset, width, ..*rect })
            .collect()
    } else {
        split_evenly(rect.height, task_num)
            .map(|(offset, height)| Rect { y: rect.y + offset, height, ..*rect })
            .collect()
    }
}

fn calc_rect_single<P: PixelCalc>(pixel: &P, rect: &Rect) -> Vec<u16> {
    let len = rect.width as usize * rect.height as usize;

    let mut boundaries = VecDeque::new();
    let mut is_pushed = bitvec![u8, Lsb0; 0 /* false  */; len];
    let mut buffer = vec![UNCALCULATED; len];
    let mut scratch = pixel.new_scratch();

    calc_edge(&mut buffer, &mut is_pushed, &mut boundaries, pixel, rect, &mut scratch);
    track_boundary(&mut buffer, &mut is_pushed, &mut boundaries, pixel, rect, &mut scratch);
    fill_in_the_rest(&mut buffer, rect.width, rect.height);

    buffer
}

/// # 矩形領域の反復回数を、境界追跡法で並列に計算する
pub fn calc_rect<P: PixelCalc>(pixel: &P, rect: &Rect) -> Vec<u16> {
    const TASKS_RATE: usize = 8; // フラクタルは場所によって計算コストが大幅に異なるので、タスクを細かく分割するように補正をかける
    const MIN_TASK_LEN: usize = 8; // 細かく分割しすぎると、境界追跡で内部の計算を省略できなくなる
    let w = rect.width as usize;
    let h = rect.height as usize;
    if w == 0 || h == 0 {
        return Vec::new();
    }

    let n = (rayon::current_num_threads() * TASKS_RATE)
        .min(w.max(h) / MIN_TASK_LEN)
        .max(1) as u32;
    let results: Vec<(Rect, Vec<u16>)> = split_rect(rect, n).into_par_iter()
        .map(|sub| (sub, calc_rect_single(pixel, &sub)))
        .collect();

    let mut buffer = vec![UNCALCULATED; w * h];
    for (sub, result) in results {
        let x_offset = (sub.x - rect.x) as usize;
        let y_offset = (sub.y - rect.y) as usize;
        for (y, row) in result.chunks_exact(sub.width as usize).enumerate() {
            let start = (y_offset + y) * w + x_offset;
            buffer[start..(start + row.len())].copy_from_slice(row);
        }
    }

    buffer
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 値が 0..=6 の、同心円の縞
    struct Rings;

    impl PixelCalc for Rings {
        type Scratch = ();
        fn new_scratch(&self) {}
        fn calc(&self, x: u32, y: u32, _: &mut ()) -> u16 {
            let (x, y) = (f64::from(x) - 90.0, f64::from(y) - 70.0);
            (x.hypot(y) / 20.0).min(6.0) as u16
        }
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
    fn calc_rect_matches_each_pixel() {
        for (width, height) in [(0, 5), (5, 0), (1, 1), (1, 40), (40, 1), (2, 3), (20, 156), (156, 20), (150, 150)] {
            for (x, y) in [(0, 0), (31, 17)] {
                let rect = Rect { x, y, width, height };
                let expected: Vec<u16> = (y..y + height)
                    .flat_map(|y| (x..x + width).map(move |x| Rings.calc(x, y, &mut ())))
                    .collect();
                assert_eq!(calc_rect(&Rings, &rect), expected, "{rect:?}");
            }
        }
    }
}
