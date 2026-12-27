//! color.rs
//!
//! 反復回数に割り当てる色
//!
//! 画面と保存する画像で色が食い違わないように、どちらもここで作る色の表を使う

use serde::{
    Deserialize,
    Serialize,
};

pub type Rgba = [u8; 4];
type Rgb = [u8; 3];

/// 反復回数 0 から最大反復回数までの色の並び
///
/// 名前は保存した画像に書き込むので、変更しない
#[derive(Debug, Default, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum Palette {
    #[default]
    Jet,
    JetInsertBlack,
    JetInsertWhite,
    Gray,
    Viridis,
    Inferno,
    ColorCircle,
    /// 画面で編集した色の並び
    Custom(CustomStops),
}

/// 色を決める点. 間の色は線形に補間する
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Stop {
    /// 最大反復回数に対する比率
    position: f64,
    color: Rgb,
}

/// 画面や保存した画像から受け取った色の並び. 1つ以上の点が、position の小さい順に並ぶ
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "Vec<Stop>")]
pub struct CustomStops(Vec<Stop>);

impl TryFrom<Vec<Stop>> for CustomStops {
    type Error = String;

    fn try_from(stops: Vec<Stop>) -> Result<Self, Self::Error> {
        /// 最大反復回数より細かく分けても意味がないので、その桁数に合わせた上限
        const MAX_STOPS: usize = 4096;
        if stops.is_empty() || stops.len() > MAX_STOPS {
            return Err(format!("The number of colors must be between 1 and {MAX_STOPS}: {}", stops.len()));
        }
        if !stops.iter().all(|stop| (0.0..=1.0).contains(&stop.position)) {
            return Err("The position of a color must be between 0 and 1".into());
        }
        if !stops.is_sorted_by(|a, b| a.position <= b.position) {
            return Err("Colors must be sorted by position".into());
        }
        Ok(Self(stops))
    }
}

impl Palette {
    /// あらかじめ用意したパレット
    pub const PRESETS: [Self; 7] = [
        Self::Jet,
        Self::JetInsertBlack,
        Self::JetInsertWhite,
        Self::Gray,
        Self::Viridis,
        Self::Inferno,
        Self::ColorCircle,
    ];

    /// 画面に表示する名前
    pub const fn label(&self) -> &'static str {
        match self {
            Self::Jet => "Jet",
            Self::JetInsertBlack => "Jet (insert black)",
            Self::JetInsertWhite => "Jet (insert white)",
            Self::Gray => "Gray",
            Self::Viridis => "Viridis",
            Self::Inferno => "Inferno",
            Self::ColorCircle => "Color circle",
            Self::Custom(_) => "Custom",
        }
    }

    pub fn stops(&self) -> Vec<Stop> {
        // 0xRRGGBB を、等間隔に並べる
        let colors: &[u32] = match self {
            Self::Jet => &[
                0x00007f, 0x0000ff, 0x007fff, 0x00ffff, 0x7fff7f, 0xffff00, 0xff7f00, 0xff0000, 0x7f0000,
            ],
            Self::JetInsertBlack => &[
                0x000030, 0x000090, 0x000fff, 0x0090ff, 0x0fffee, 0x90ff70, 0xffee00, 0xff7000, 0xee0000, 0x7f0000,
            ],
            Self::JetInsertWhite => &[
                0xffffff, 0x000090, 0x000fff, 0x0090ff, 0x0fffee, 0x90ff70, 0xffee00, 0xff7000, 0xee0000, 0x7f0000,
            ],
            Self::Gray => &[0x000000, 0xffffff],
            // Viridis と Inferno は、matplotlib の色を10色に間引いたもの
            Self::Viridis => &[
                0x440154, 0x482878, 0x3e4a89, 0x31688e, 0x26828e, 0x1f9e89, 0x35b779, 0x6ece58, 0xb5de2b, 0xfde725,
            ],
            Self::Inferno => &[
                0x000004, 0x1b0c41, 0x4a0c6b, 0x781c6d, 0xa52c60, 0xcf4446, 0xed6925, 0xfb9b06, 0xf7d13d, 0xfcffa4,
            ],
            Self::ColorCircle => &[0xff0000, 0xffff00, 0x00ff00, 0x00ffff, 0x0000ff, 0xff00ff, 0xff0000],
            Self::Custom(stops) => return stops.0.clone(),
        };
        let last = (colors.len() - 1) as f64;
        colors.iter().enumerate()
            .map(|(i, &color)| {
                let [_, r, g, b] = color.to_be_bytes();
                Stop { position: i as f64 / last, color: [r, g, b] }
            })
            .collect()
    }

    /// # 反復回数 0..=max_iter に割り当てる色の表を作る
    pub fn color_table(&self, max_iter: u16) -> Vec<Rgba> {
        let stops = self.stops();
        (0..=max_iter)
            .map(|iter| {
                let [r, g, b] = color_at(&stops, f64::from(iter) / f64::from(max_iter.max(1)));
                [r, g, b, u8::MAX]
            })
            .collect()
    }
}

/// # position の色を、前後の点から補間する
///
/// ## Params
///  - stops: position の小さい順に並べた、1つ以上の点
fn color_at(stops: &[Stop], position: f64) -> Rgb {
    let next = stops.partition_point(|stop| stop.position <= position);
    if next == 0 {
        return stops[0].color;
    }
    let from = &stops[next - 1];
    let Some(to) = stops.get(next) else { return from.color };

    let ratio = (position - from.position) / (to.position - from.position);
    std::array::from_fn(|i| {
        let (a, b) = (f64::from(from.color[i]), f64::from(to.color[i]));
        (a + (b - a) * ratio).round() as u8
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 表の両端が、色の並びの両端に対応すること
    #[test]
    fn table_covers_whole_range() {
        for palette in Palette::PRESETS {
            let stops = palette.stops();
            for max_iter in [1, 16, 4096] {
                let table = palette.color_table(max_iter);
                assert_eq!(table.len(), usize::from(max_iter) + 1);
                assert_eq!(table[0][..3], stops[0].color, "{palette:?}");
                assert_eq!(table[usize::from(max_iter)][..3], stops[stops.len() - 1].color, "{palette:?}");
                assert!(table.iter().all(|color| color[3] == u8::MAX));
            }
        }
    }

    #[test]
    fn colors_are_interpolated_between_stops() {
        let stops = [
            Stop { position: 0.2, color: [0, 100, 200] },
            Stop { position: 0.6, color: [100, 0, 200] },
        ];
        assert_eq!(color_at(&stops, 0.0), [0, 100, 200]);
        assert_eq!(color_at(&stops, 0.2), [0, 100, 200]);
        assert_eq!(color_at(&stops, 0.3), [25, 75, 200]);
        assert_eq!(color_at(&stops, 0.6), [100, 0, 200]);
        assert_eq!(color_at(&stops, 1.0), [100, 0, 200]);
    }

    /// 初期値のパレットが、一般的な jet の定義式と、丸め誤差を除いて一致すること
    #[test]
    fn jet_matches_formula() {
        const MAX_ITER: u16 = 1000;
        for (iter, color) in Palette::Jet.color_table(MAX_ITER).into_iter().enumerate() {
            let t = iter as f64 / f64::from(MAX_ITER);
            for (channel, center) in color.into_iter().zip([3.0, 2.0, 1.0]) {
                let expected = (1.5 - (4.0 * t - center).abs()).clamp(0.0, 1.0) * 255.0;
                assert!((f64::from(channel) - expected).abs() <= 1.0, "{iter}: {channel} != {expected}");
            }
        }
    }

    /// 保存済みの画像を読み込めるように、名前が変わらないこと
    #[test]
    fn palette_names_are_stable() {
        let names = Palette::PRESETS.map(|palette| serde_json::to_string(&palette).unwrap());
        assert_eq!(names, [
            r#""jet""#, r#""jet-insert-black""#, r#""jet-insert-white""#, r#""gray""#, r#""viridis""#, r#""inferno""#,
            r#""color-circle""#,
        ]);
    }

    /// 編集した色が、保存と読み込みで変わらないこと
    #[test]
    fn custom_palette_round_trips() {
        let json = r#"{"custom":[{"position":0.1,"color":[1,2,3]},{"position":0.5,"color":[255,0,9]},{"position":0.5,"color":[0,0,0]}]}"#;
        let palette: Palette = serde_json::from_str(json).unwrap();
        assert_eq!(serde_json::to_string(&palette).unwrap(), json);
        // 同じ位置に2つの点を置くと、色がそこで切り替わる
        let table = palette.color_table(10);
        assert_eq!((table[0], table[1], table[5], table[10]), ([1, 2, 3, 255], [1, 2, 3, 255], [0, 0, 0, 255], [0, 0, 0, 255]));
    }

    /// 壊れた画像のメタデータなどから、不正な色の並びを受け取らないこと
    #[test]
    fn malformed_custom_palettes_are_rejected() {
        for stops in [
            "[]",
            r#"[{"position":-0.1,"color":[0,0,0]}]"#,
            r#"[{"position":1.5,"color":[0,0,0]}]"#,
            r#"[{"position":null,"color":[0,0,0]}]"#,
            r#"[{"position":0.5,"color":[0,0,256]}]"#,
            r#"[{"position":0.5,"color":[0,0]}]"#,
            r#"[{"position":0.5,"color":[0,0,0]},{"position":0.4,"color":[0,0,0]}]"#,
        ] {
            let json = format!(r#"{{"custom":{stops}}}"#);
            assert!(serde_json::from_str::<Palette>(&json).is_err(), "{json}");
        }
    }

    /// 最大反復回数が 0 でも、表が空にならないこと
    #[test]
    fn table_is_not_empty_for_zero_iterations() {
        assert_eq!(Palette::Gray.color_table(0), [[0, 0, 0, 255]]);
    }
}
