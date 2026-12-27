//! color.rs
//!
//! 反復回数に割り当てる色
//!
//! 画面と保存する画像で色が食い違わないように、どちらもここで作る色の表を使う

pub type Rgba = [u8; 4];

fn jet(t: f64) -> Rgba {
    const MIN: f64 = 0.0;
    const MAX: f64 = 1.0;
    let t = t.clamp(MIN, MAX);
    let r = (1.5 - (4.0 * t - 3.0).abs()).clamp(MIN, MAX);
    let g = (1.5 - (4.0 * t - 2.0).abs()).clamp(MIN, MAX);
    let b = (1.5 - (4.0 * t - 1.0).abs()).clamp(MIN, MAX);

    [
        (r * u8::MAX as f64) as u8,
        (g * u8::MAX as f64) as u8,
        (b * u8::MAX as f64) as u8,
        u8::MAX, // Alphaは常に1.0
    ]
}

/// # 反復回数 0..=max_iter に割り当てる色の表を作る
pub fn color_table(max_iter: u16) -> Vec<Rgba> {
    (0..=max_iter)
        .map(|iter| jet(f64::from(iter) / f64::from(max_iter)))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 表の両端が、色の範囲の両端に対応すること
    #[test]
    fn table_covers_whole_range() {
        for max_iter in [1, 16, 4096] {
            let table = color_table(max_iter);
            assert_eq!(table.len(), usize::from(max_iter) + 1);
            assert_eq!(table[0], [0, 0, 127, 255]);
            assert_eq!(table[usize::from(max_iter)], [127, 0, 0, 255]);
        }
    }
}
