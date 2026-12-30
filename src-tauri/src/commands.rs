//! commands.rs
//!
//! デスクトップ版の画面から呼び出す Tauri コマンド
//!
//! 時間のかかる処理は、画面が固まらないように、メインスレッドとは別のスレッドで実行する

use tauri::async_runtime::spawn_blocking;
use tauri::ipc::Response;

use crate::btm::Rect;
use crate::calculate::{
    self,
    ImportResult,
    PaletteItem,
    Syntax,
};
use crate::color::{
    Palette,
    Stop,
};

#[tauri::command]
pub fn initialize() {
    calculate::initialize();
}

#[tauri::command]
pub fn get_default_formula() -> String {
    calculate::get_default_formula()
}

#[tauri::command]
pub fn get_default_size() -> i32 {
    calculate::get_default_size()
}

#[tauri::command]
pub fn get_default_max_iter() -> i32 {
    calculate::get_default_max_iter()
}

#[tauri::command]
pub fn get_default_palette() -> Palette {
    calculate::get_default_palette()
}

#[tauri::command]
pub fn get_available_syntax() -> Syntax {
    calculate::get_available_syntax()
}

#[tauri::command]
pub fn get_palettes() -> Vec<PaletteItem> {
    calculate::get_palettes()
}

#[tauri::command]
pub fn get_palette_stops() -> Vec<Stop> {
    calculate::get_palette_stops()
}

#[tauri::command]
pub fn get_color_table() -> Response {
    Response::new(calculate::get_color_table())
}

#[tauri::command]
pub fn get_precision_str() -> &'static str {
    calculate::get_precision_str()
}

#[tauri::command]
pub fn get_center_str() -> String {
    calculate::get_center_str()
}

#[tauri::command]
pub fn get_scale_str() -> String {
    calculate::get_scale_str()
}

#[tauri::command]
pub fn get_size() -> i32 {
    calculate::get_size()
}

#[tauri::command]
pub fn set_size(size: u16) {
    calculate::set_size(size);
}

#[tauri::command]
pub fn set_max_iter(max_iter: u16) {
    calculate::set_max_iter(max_iter);
}

#[tauri::command]
pub fn set_palette(palette: Palette) {
    calculate::set_palette(palette);
}

#[tauri::command]
pub async fn set_formula(formula: String) -> Result<(), String> {
    spawn_blocking(move || calculate::set_formula(&formula))
        .await
        .map_err(|e| e.to_string())?
}

#[tauri::command]
pub async fn move_view(dx: f64, dy: f64) {
    let _ = spawn_blocking(move || calculate::move_view(dx, dy)).await;
}

#[tauri::command]
pub async fn zoom_view(level: i32, x: f64, y: f64) -> Result<bool, String> {
    spawn_blocking(move || calculate::zoom_view(level, x, y))
        .await
        .map_err(|e| e.to_string())
}

#[tauri::command]
pub async fn render_tile(x: u32, y: u32, w: u32, h: u32) -> Result<Response, String> {
    spawn_blocking(move || calculate::render_tile(&Rect { x, y, width: w, height: h }))
        .await
        .map(Response::new)
        .map_err(|e| e.to_string())
}

#[tauri::command]
pub async fn save_png(path: String) -> Result<(), String> {
    spawn_blocking(move || {
        // 計算に失敗しても既存のファイルが残るように、すべて計算してから書き込む
        let data = calculate::encode_png()?;
        std::fs::write(path, data).map_err(|e| e.to_string())
    })
        .await
        .map_err(|e| e.to_string())?
}

#[tauri::command]
pub async fn import_from_png(path: String) -> Result<ImportResult, String> {
    spawn_blocking(move || {
        let data = std::fs::read(&path).map_err(|e| e.to_string())?;
        calculate::import_png(&data, u16::MAX).map_err(|e| format!("{e} in {path}"))
    })
        .await
        .map_err(|e| e.to_string())?
}
