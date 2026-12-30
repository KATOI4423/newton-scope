//! web.rs
//!
//! Web 版の画面 (web/js/worker.js) から呼び出す関数
//!
//! ファイルを扱う PNG の入出力と、バージョンの取得を除いて、名前と引数は commands.rs にそろえる

use serde::{
    Deserialize,
    Serialize,
};
use wasm_bindgen::prelude::*;

use crate::btm::Rect;
use crate::calculate;
use crate::color::Palette;

/// 画面で選べる、最大の画像サイズ. src/index.html の presetSize に合わせる
const MAX_SIZE: u16 = 8192;

/// 引数と戻り値を JSON で表せるコマンド
///
/// 引数がないコマンドも、args として空のオブジェクトを受け取るので、`{}` を付ける
#[derive(Deserialize)]
#[serde(tag = "command", content = "args", rename_all = "snake_case", rename_all_fields = "camelCase")]
enum Command {
    GetVersion {},
    Initialize {},
    GetDefaultFormula {},
    GetDefaultSize {},
    GetDefaultMaxIter {},
    GetDefaultPalette {},
    GetAvailableSyntax {},
    GetPalettes {},
    GetPaletteStops {},
    GetPrecisionStr {},
    GetCenterStr {},
    GetScaleStr {},
    GetSize {},
    SetSize { size: u16 },
    SetMaxIter { max_iter: u16 },
    SetPalette { palette: Palette },
    SetFormula { formula: String },
    MoveView { dx: f64, dy: f64 },
    ZoomView { level: i32, x: f64, y: f64 },
}

#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(js_namespace = console, js_name = error)]
    fn console_error(message: &str);
}

/// wasm は panic すると、内容を出力せずに異常終了するので、コンソールに出力する
#[wasm_bindgen(start)]
fn start() {
    std::panic::set_hook(Box::new(|info| console_error(&info.to_string())));
}

/// # コマンドを実行する
///
/// ## Params
///  - request: `{"command": コマンド名, "args": 引数}` の形の JSON
///
/// ## Returns
/// 戻り値の JSON
#[wasm_bindgen]
pub fn execute(request: &str) -> Result<String, String> {
    match serde_json::from_str(request).map_err(|e| e.to_string())? {
        Command::GetVersion {} => to_json(&env!("CARGO_PKG_VERSION")),
        Command::Initialize {} => to_json(&calculate::initialize()),
        Command::GetDefaultFormula {} => to_json(&calculate::get_default_formula()),
        Command::GetDefaultSize {} => to_json(&calculate::get_default_size()),
        Command::GetDefaultMaxIter {} => to_json(&calculate::get_default_max_iter()),
        Command::GetDefaultPalette {} => to_json(&calculate::get_default_palette()),
        Command::GetAvailableSyntax {} => to_json(&calculate::get_available_syntax()),
        Command::GetPalettes {} => to_json(&calculate::get_palettes()),
        Command::GetPaletteStops {} => to_json(&calculate::get_palette_stops()),
        Command::GetPrecisionStr {} => to_json(&calculate::get_precision_str()),
        Command::GetCenterStr {} => to_json(&calculate::get_center_str()),
        Command::GetScaleStr {} => to_json(&calculate::get_scale_str()),
        Command::GetSize {} => to_json(&calculate::get_size()),
        Command::SetSize { size } => to_json(&calculate::set_size(size)),
        Command::SetMaxIter { max_iter } => to_json(&calculate::set_max_iter(max_iter)),
        Command::SetPalette { palette } => to_json(&calculate::set_palette(palette)),
        Command::SetFormula { formula } => to_json(&calculate::set_formula(&formula)?),
        Command::MoveView { dx, dy } => to_json(&calculate::move_view(dx, dy)),
        Command::ZoomView { level, x, y } => to_json(&calculate::zoom_view(level, x, y)),
    }
}

#[wasm_bindgen]
pub fn render_tile(x: u32, y: u32, w: u32, h: u32) -> Vec<u8> {
    calculate::render_tile(&Rect { x, y, width: w, height: h })
}

#[wasm_bindgen]
pub fn get_color_table() -> Vec<u8> {
    calculate::get_color_table()
}

#[wasm_bindgen]
pub fn encode_png() -> Result<Vec<u8>, String> {
    calculate::encode_png()
}

/// 復元した設定を JSON で返す
#[wasm_bindgen]
pub fn import_png(data: &[u8]) -> Result<String, String> {
    to_json(&calculate::import_png(data, MAX_SIZE)?)
}

fn to_json(value: &impl Serialize) -> Result<String, String> {
    serde_json::to_string(value).map_err(|e| e.to_string())
}
