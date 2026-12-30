use formulac::{
    Builder,
    err::ParseError,
};
use num_complex::Complex;
use num_traits::One;
use once_cell::sync::Lazy;
use png::text_metadata::TEXtChunk;
use rayon::prelude::*;
use serde::{
    Serialize, Deserialize,
};
use std::str::FromStr;
use std::sync::{
    Mutex,
};
use tauri::ipc::Response;

use crate::btm::{
    self,
    Rect,
};
use crate::color::{
    Palette,
    Rgba,
    Stop,
};
use crate::multi_precision::{
    CalcComplex,
    F106,
    F256,
    F512,
    RealMath,
};
use crate::newton::{
    DirectCalc,
    NewtonFormula,
    NewtonMap,
    View,
};
use crate::orbit_skip::SkipCalc;
use crate::precision::{
    convert_real,
    Level,
    Precision,
};
use crate::special_function::{
    user_functions,
    SpecialFunctions,
};

/// 初期値
mod default {
    pub const FORMULA: &str = "z^3 - 1";
    pub const CANVAS_ZOOM_LEVEL: i32 = 0;
    pub const CANVAS_SIZE: u16 = 512;
    pub const FRACTAL_MAX_ITER: u16 = 64;
}

/// formulacのarity
pub(crate) const ARITY: usize = 1;

/// formulacの変数を保持する構造体
#[derive(Clone)]
struct Formulac<C: CalcComplex> {
    /// [f, f'] を同時に計算する数式
    newton: NewtonFormula<C>,
}

impl<C: CalcComplex> std::fmt::Debug for Formulac<C> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Formulac")
            .field("Generics", &std::any::type_name::<C>())
            .finish_non_exhaustive()
    }
}

impl<C> Formulac<C>
where
    C: CalcComplex + SpecialFunctions,
{
    fn new(formula: &str) -> Result<Self, ParseError> {
        let newton = Builder::<C, ARITY>::new(formula, ["z"])
            .with_user_functions(user_functions())
            .compile_with_derivative_fused("z")?;
        Ok(Self { newton })
    }

    fn newton(&self) -> &NewtonFormula<C> {
        &self.newton
    }
}

impl<C> Default for Formulac<C>
where
    C: CalcComplex + SpecialFunctions,
{
    fn default() -> Self {
        Self::new(default::FORMULA).expect("The default formula is valid")
    }
}

/// 複素数平面の情報を保持する構造体
#[derive(Debug, Clone, Serialize, Deserialize)]
struct Canvas<T: RealMath>
{
    center: num_complex::Complex<T>,
    zoom_level:  i32,
    size: u16,
}

impl<T: Precision> Canvas<T> {
    fn set_center(&mut self, re: T, im: T) {
        self.center.re = re;
        self.center.im = im;
    }

    fn set_size(&mut self, size: u16) {
        self.size = size;
    }

    /// # ズーム後にマウス位置が動かないようにズームする
    ///
    /// ## Params
    ///  - level: ズーム段階
    ///  - mouse_x_ratio: マウスのx座標 [0.0, 1.0]
    ///  - mouse_y_ratio: マウスのy座標 [0.0, 1.0]
    fn zoom_around_point(&mut self, level: i32, mouse_x_ratio: f64, mouse_y_ratio: f64) {
        let old_width = self.width();

        self.zoom(level);
        let new_width = self.width();

        let d_width = old_width - new_width;

        // 座標中心は0.5なので、マウスの座標の偏差によって補正する
        let delta = Complex::new(
            d_width.clone() * T::from_f64(mouse_x_ratio - 0.5),
            d_width * T::from_f64(0.5 - mouse_y_ratio)
        );

        self.center += delta;
    }

    /// # 計算精度が足りる範囲で、できるだけ level に近い段階までズームする
    ///
    /// 引数は `zoom_around_point` と同じ. 縮小は制限しない
    ///
    /// ## Returns
    /// 表示範囲が変わったかどうか
    fn zoom_within_precision(&mut self, level: i32, mouse_x_ratio: f64, mouse_y_ratio: f64) -> bool {
        let zoomed = |level| {
            let mut canvas = self.clone();
            canvas.zoom_around_point(level, mouse_x_ratio, mouse_y_ratio);
            canvas
        };
        let result = if level > 0 {
            (1..=level).map(zoomed)
                .take_while(|canvas| Level::is_available(canvas.pixel_width(), canvas.magnitude()))
                .last()
        } else {
            (level < 0).then(|| zoomed(level))
        };

        let Some(canvas) = result else { return false };
        *self = canvas;
        true
    }

    /// 計算に現れる値の大きさ
    fn magnitude(&self) -> f64 {
        // 中心が 0 に近くても、反復の途中の値は 1 程度の大きさになるので、1 を下限とする
        self.center.re.to_f64().abs().max(self.center.im.to_f64().abs()).max(1.0)
    }

    fn center(&self) -> &num_complex::Complex<T> {
        &self.center
    }

    fn size(&self) -> u16 {
        self.size
    }

    fn zoom(&mut self, level: i32) {
        self.zoom_level += level;
    }

    fn zoom_step() -> f64 {
        const STEP:f64 = 1.0 / 8.0;
        STEP
    }

    fn width_f64(&self) -> f64 {
        // 2.0 * 2.0^(-zoom_level * zoom_step) = 2.0^(-zoom_level * zoom_step + 1)
        //  └> [-1.0, 1.0].width() = 2.0
        2.0f64.powf(-self.zoom_level as f64 * Self::zoom_step() + 1.0)
    }

    fn width(&self) -> T {
        T::from_f64(self.width_f64())
    }

    /// 隣り合うピクセルの間隔
    fn pixel_width(&self) -> f64 {
        self.width_f64() / f64::from(self.size)
    }

    fn scale(&self) -> f64 {
        2.0f64.powf(self.zoom_level as f64 * Self::zoom_step())
    }
}

impl<T: RealMath> Default for Canvas<T>
{
    fn default() -> Self {
        Self {
            center: num_complex::Complex::<T>::new(T::zero(), T::zero()),
            zoom_level: default::CANVAS_ZOOM_LEVEL,
            size: default::CANVAS_SIZE,
        }
    }
}


/// フラクタル計算に使用する情報を保持する構造体
#[derive(Clone, Serialize, Deserialize)]
#[serde(bound = "T: Precision")]
struct FractalInner<T: Precision> {
    #[serde(skip)] // 数式文字列の情報のみで良いため、Formulacはserializeしない
    formulac:   Formulac<T::Complex>,
    formula:    String,
    canvas:     Canvas<T>,
    max_iter:   u16,
    #[serde(default)] // パレットを選べなかったバージョンで保存した画像には、この項目がない
    palette:    Palette,
}

impl<T: Precision> std::fmt::Debug for FractalInner<T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("FractalInner")
            .field("formula", &self.formula)
            .field("canvas", &self.canvas)
            .field("max_iter", &self.max_iter)
            .field("palette", &self.palette)
            .finish_non_exhaustive()
    }
}

impl<T: Precision> FractalInner<T> {
    fn formulac(&self) -> &Formulac<T::Complex> {
        &self.formulac
    }

    fn set_formula(&mut self, formula: &str) -> Result<(), ParseError> {
        self.formulac = Formulac::new(formula)?;
        self.formula = formula.to_string();
        Ok(())
    }

    fn formula(&self) -> &str {
        &self.formula
    }

    fn canvas(&self) -> &Canvas<T> {
        &self.canvas
    }

    fn canvas_mut(&mut self) -> &mut Canvas<T> {
        &mut self.canvas
    }

    fn set_max_iter(&mut self, max_iter: u16) {
        self.max_iter = max_iter;
    }

    fn max_iter(&self) -> u16 {
        self.max_iter
    }

    fn set_palette(&mut self, palette: Palette) {
        self.palette = palette;
    }

    fn palette(&self) -> &Palette {
        &self.palette
    }

    /// 反復回数 0..=max_iter に割り当てる色
    fn color_table(&self) -> Vec<Rgba> {
        self.palette.color_table(self.max_iter)
    }

    fn view(&self) -> View<T::Complex> {
        View {
            center: self.canvas().center().clone().into(),
            width: self.canvas().width_f64(),
            size: self.canvas().size(),
        }
    }

    /// 表示範囲の計算に必要な精度
    fn required_level(&self) -> Level {
        Level::required(self.canvas().pixel_width(), self.canvas().magnitude())
    }

    /// 計算精度を変換する
    fn convert<U: Precision>(&self) -> FractalInner<U> {
        let center = self.canvas().center();
        FractalInner {
            formulac: Formulac::new(self.formula()).expect("The formula has already been compiled once"),
            formula: self.formula.clone(),
            canvas: Canvas {
                center: Complex::new(convert_real(&center.re), convert_real(&center.im)),
                zoom_level: self.canvas().zoom_level,
                size: self.canvas().size(),
            },
            max_iter: self.max_iter,
            palette: self.palette.clone(),
        }
    }
}

impl<T: Precision> Default for FractalInner<T> {
    fn default() -> Self {
        Self {
            formulac:   Formulac::default(),
            formula:    default::FORMULA.to_string(),
            canvas:     Canvas::default(),
            max_iter:   default::FRACTAL_MAX_ITER,
            palette:    Palette::default(),
        }
    }
}

/// 計算精度ごとのフラクタル
#[derive(Debug, Clone)]
enum Fractal {
    F64(FractalInner<f64>),
    F106(FractalInner<F106>),
    F256(FractalInner<F256>),
    F512(FractalInner<F512>),
}

/// 計算精度によらず同じ処理を、`Fractal` の中身に対して行う
macro_rules! with_fractal {
    ($fractal:expr, $f:ident => $body:expr) => {
        match $fractal {
            Fractal::F64($f) => $body,
            Fractal::F106($f) => $body,
            Fractal::F256($f) => $body,
            Fractal::F512($f) => $body,
        }
    };
}

impl Default for Fractal {
    fn default() -> Self {
        Self::F64(FractalInner::default())
    }
}

impl Fractal {
    const fn level(&self) -> Level {
        match self {
            Self::F64(_) => Level::F64,
            Self::F106(_) => Level::F106,
            Self::F256(_) => Level::F256,
            Self::F512(_) => Level::F512,
        }
    }

    /// 表示範囲に合わせて、計算精度を切り替える
    ///
    /// 表示範囲または画像サイズを変更した後に呼ぶ
    fn adjust_precision(&mut self) {
        let level = with_fractal!(self, f => f.required_level());
        if level != self.level() {
            *self = self.convert(level);
        }
    }

    /// # 計算精度が足りる範囲でズームし、計算精度を切り替える
    ///
    /// 引数と戻り値は `Canvas::zoom_within_precision` と同じ
    fn zoom(&mut self, level: i32, mouse_x_ratio: f64, mouse_y_ratio: f64) -> bool {
        let is_changed = with_fractal!(
            self, f => f.canvas_mut().zoom_within_precision(level, mouse_x_ratio, mouse_y_ratio)
        );
        self.adjust_precision();
        is_changed
    }

    fn convert(&self, level: Level) -> Self {
        match level {
            Level::F64 => Self::F64(with_fractal!(self, f => f.convert())),
            Level::F106 => Self::F106(with_fractal!(self, f => f.convert())),
            Level::F256 => Self::F256(with_fractal!(self, f => f.convert())),
            Level::F512 => Self::F512(with_fractal!(self, f => f.convert())),
        }
    }

    /// 指定された矩形領域の反復回数を計算する
    fn render(&self, rect: &Rect) -> Vec<u16> {
        match self {
            Self::F64(f) => render_direct(f, rect),
            Self::F106(f) => render_with_skip(f, rect),
            Self::F256(f) => render_with_skip(f, rect),
            Self::F512(f) => render_with_skip(f, rect),
        }
    }
}

static FRACTAL: Lazy<Mutex<Fractal>> = Lazy::new(|| {
    Mutex::new(Fractal::default())
});

/// 現在のFRACTALを複製する
///
/// 重い計算の間ロックを保持すると、メインスレッドで動く同期コマンドも待たされて、画面が固まる。
/// そのため、計算には複製を使う
fn snapshot() -> Fractal {
    FRACTAL.lock().unwrap().clone()
}

/// FRACTALの初期化関数
#[tauri::command]
pub fn initialize() {
    let fractal = Fractal::default();

    *FRACTAL.lock().unwrap() = fractal;
}

#[tauri::command]
pub fn get_default_formula() -> String {
    default::FORMULA.to_string()
}

#[derive(Debug, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct Syntax {
    variables: Vec<String>,
    operators: Vec<String>,
    constants: Vec<String>,
    functions: Vec<String>,
}

#[tauri::command]
pub fn get_available_syntax() -> Syntax {
    let from = |vec: Vec<&str>| -> Vec<String> {
        vec.iter().map(|str| str.to_string()).collect()
    };

    let operators = {
        let mut operators = from(formulac::operators::OperatorKind::symbols().to_vec());
        operators.append(&mut vec!["(".to_string(), ")".to_string()]);
        operators
    };

    let mut constants = from(formulac::constants::BUILTIN_CONSTANT_NAMES.to_vec());
    constants.push(formulac::lexer::IMAGINARY_UNIT.to_string());

    let mut functions = from(formulac::functions::FunctionKind::symbols().to_vec());
    functions.extend(user_functions::<Complex<f64>>().iter().map(|function| function.name().to_string()));

    Syntax {
        variables: from(["z"].into()),
        operators,
        constants,
        functions,
    }
}

/// 指数表記の際に、小数点がない場合は ".0" を追加する
fn format_with_decimal<T>(x: &T) -> String
where
    T: RealMath + std::fmt::LowerExp,
{
    let s = format!("{:e}", x);
    if s.contains('.') {
        s
    } else {
        s.replacen('e', ".0e", 1)
    }
}

// Tの差を吸収するために別関数にする
#[inline]
fn get_center_str_inner<T>(center: &Complex<T>) -> String
where
    T: RealMath + std::fmt::LowerExp,
{
    format!("({re}, {im})",
        re = format_with_decimal(&center.re),
        im = format_with_decimal(&center.im)
    )
}

#[tauri::command]
pub fn get_center_str() -> String {
    with_fractal!(&*FRACTAL.lock().unwrap(), f => get_center_str_inner(f.canvas().center()))
}

#[tauri::command]
pub fn get_scale_str() -> String {
    with_fractal!(&*FRACTAL.lock().unwrap(), f => format_with_decimal(&f.canvas().scale()))
}

/// 座標の計算に使っている精度の名前を返す
#[tauri::command]
pub fn get_precision_str() -> &'static str {
    FRACTAL.lock().unwrap().level().name()
}

#[tauri::command]
pub fn get_default_size() -> i32 {
    default::CANVAS_SIZE.into()
}

#[tauri::command]
pub fn get_size() -> i32 {
    with_fractal!(&*FRACTAL.lock().unwrap(), f => f.canvas().size().into())
}

#[tauri::command]
pub fn get_default_max_iter() -> i32 {
    default::FRACTAL_MAX_ITER.into()
}

/// 数式をformulacに設定する
///
/// # Returns:
/// - 成功: "OK"
/// - エラー: "<エラーメッセージ>"
#[tauri::command]
pub async fn set_formula(formula: String) -> Result<(), String> {
    let result = tauri::async_runtime::spawn_blocking(move || -> String {
        let result = with_fractal!(&mut *FRACTAL.lock().unwrap(), f => f.set_formula(&formula));
        match result {
            Ok(_) => "".to_string(),
            Err(e) => e.to_string(),
        }
    })
    .await;

    match result {
        Ok(ret) => if ret.is_empty() {
            Ok(())
        } else {
            Err(ret)
        },
        Err(e) => Err(e.to_string()),
    }
}

#[tauri::command]
pub fn set_max_iter(max_iter: u16) {
    with_fractal!(&mut *FRACTAL.lock().unwrap(), f => f.set_max_iter(max_iter))
}

/// 現在の設定で、反復回数 0..=max_iter に割り当てる色を、RGBA の順に並べて返す
#[tauri::command]
pub fn get_color_table() -> Response {
    let colors = with_fractal!(&*FRACTAL.lock().unwrap(), f => f.color_table());
    Response::new(colors.into_flattened())
}

#[derive(Debug, Serialize)]
pub struct PaletteItem {
    id: Palette,
    label: &'static str,
}

/// あらかじめ用意したパレットの一覧を返す
#[tauri::command]
pub fn get_palettes() -> Vec<PaletteItem> {
    Palette::PRESETS.into_iter()
        .map(|id| PaletteItem { label: id.label(), id })
        .collect()
}

/// 現在のパレットの、色を決める点を返す
#[tauri::command]
pub fn get_palette_stops() -> Vec<Stop> {
    with_fractal!(&*FRACTAL.lock().unwrap(), f => f.palette().stops())
}

#[tauri::command]
pub fn get_default_palette() -> Palette {
    Palette::default()
}

#[tauri::command]
pub fn set_palette(palette: Palette) {
    with_fractal!(&mut *FRACTAL.lock().unwrap(), f => f.set_palette(palette))
}

#[tauri::command]
pub fn set_size(size: u16) {
    let mut fractal = FRACTAL.lock().unwrap();
    with_fractal!(&mut *fractal, f => f.canvas_mut().set_size(size));
    fractal.adjust_precision();
}

// Tの差を吸収するために別関数にする
fn move_view_inner<T: Precision>(f: &mut FractalInner<T>, dx: f64, dy: f64) {
    let width = f.canvas().width();
    let center = f.canvas().center().clone();
    let re = center.re - T::from_f64(dx) * width.clone();
    let im = center.im + T::from_f64(dy) * width;
    f.canvas_mut().set_center(re, im);
}

/// 中心座標を移動させる
#[tauri::command]
pub async fn move_view(dx: f64, dy: f64) {
    let _ = tauri::async_runtime::spawn_blocking(move || {
        let mut fractal = FRACTAL.lock().unwrap();
        with_fractal!(&mut *fractal, f => move_view_inner(f, dx, dy));
        fractal.adjust_precision();
    }).await;
}

/// # 縮尺を変更する
///
/// 計算精度が足りなくなる深さまでは拡大しない
///
/// ## Returns
/// 表示範囲が変わったかどうか
#[tauri::command]
pub async fn zoom_view(level: i32, x: f64, y: f64) -> Result<bool, String> {
    tauri::async_runtime::spawn_blocking(move || FRACTAL.lock().unwrap().zoom(level, x, y))
        .await
        .map_err(|e| e.to_string())
}

/// すべての反復を、型 T で計算する
fn render_direct<T: Precision>(fr: &FractalInner<T>, rect: &Rect) -> Vec<u16> {
    let pixel = DirectCalc {
        map: NewtonMap::new(fr.formulac().newton().clone(), T::Complex::one()),
        view: fr.view(),
        max_itr: fr.max_iter(),
    };
    btm::calc_rect(&pixel, rect)
}

/// 型 T の計算をできるだけ省略し、残りの反復を f64 で計算する
fn render_with_skip<T: Precision>(fr: &FractalInner<T>, rect: &Rect) -> Vec<u16> {
    let low = Formulac::new(fr.formula()).expect("The formula has already been compiled once");
    let pixel = SkipCalc::new(
        NewtonMap::new(fr.formulac().newton().clone(), T::Complex::one()),
        NewtonMap::new(low.newton().clone(), Complex::one()),
        fr.view(),
        rect,
        fr.max_iter(),
    );
    btm::calc_rect(&pixel, rect)
}

/// # 指定された矩形領域のデータのみを生成して返す
///
/// ## Params
///  - x: 矩形領域の左上のX座標（canvas全体に対するオフセット）
///  - y: 矩形領域の左上のY座標（canvas全体に対するオフセット）
///  - w: 矩形領域の幅
///  - h: 矩形領域の高さ
///
/// ## Returns
/// 反復回数 (u16) を並べた、リトルエンディアンのバイト列
///  └> 数値の配列のまま返すとJSONに変換され、計算以上に時間がかかる
#[tauri::command]
pub async fn render_tile(x: u32, y: u32, w: u32, h: u32) -> Result<Response, String> {
    let result = tauri::async_runtime::spawn_blocking(move || {
        to_le_bytes(&snapshot().render(&Rect { x, y, width: w, height: h }))
    }).await;

    match result {
        Ok(data) => Ok(Response::new(data)),
        Err(e) => Err(e.to_string())
    }
}

fn to_le_bytes(data: &[u16]) -> Vec<u8> {
    data.iter().flat_map(|v| v.to_le_bytes()).collect()
}

/// # 反復回数を色に変換する
///
/// ## Params
///  - colors: 反復回数の順に並べた色. 範囲を超える反復回数には、最後の色を割り当てる
fn apply_color_map(buffer: Vec<u16>, colors: &[Rgba]) -> Vec<u8> {
    const CHUNK: usize = 1 << 16; // 1タスクで処理するピクセル数

    let last = colors.len() - 1;
    let mut rgba = vec![0; buffer.len() * 4];
    rgba.par_chunks_mut(CHUNK * 4)
        .zip(buffer.par_chunks(CHUNK))
        .for_each(|(rgba, iters)| {
            for (pixel, &iter) in rgba.as_chunks_mut().0.iter_mut().zip(iters) {
                *pixel = colors[usize::from(iter).min(last)];
            }
        });
    rgba
}

fn save_png_get_data<T: Precision>(f: &FractalInner<T>) -> Result<(String, u32, Vec<Rgba>), String> {
    let size = f.canvas().size() as u32;
    let metadata = serde_json::to_string(f)
        .map_err(|e| format!("Inner Error: JSON serialization failed: {}", e))?;
    Ok((metadata, size, f.color_table()))
}

#[tauri::command]
pub async fn save_png(path: String) -> Result<(), String> {
    // 途中で設定が変更されても画像とメタデータが一致するように、同じ複製から両方を作る
    tauri::async_runtime::spawn_blocking(move || save_png_inner(&snapshot(), &path))
        .await
        .map_err(|e| e.to_string())?
}

fn save_png_inner(fractal: &Fractal, path: &str) -> Result<(), String> {
    let (metadata, size, colors) = with_fractal!(fractal, f => save_png_get_data(f)?);
    let enum_index = fractal.level().index();

    let calc_data = {
        let mut raw_data = fractal.render(&Rect { x: 0, y: 0, width: size, height: size });
        let size = size as usize;

        // canvasとy軸が反転しているので、行の順番を逆転させる
        // chunks(size).rev().flat_map(|row| row.iter().copied()).collect() でも実装可能だが、
        // メモリ消費量を抑えるために、インプレースする
        for i in 0..(size / 2) {
            let top = i * size;
            let bottom = (size - i - 1) * size;
            for x in 0..size {
                raw_data.swap(top + x, bottom + x);
            }
        }

        raw_data
    };
    let rgba_data = apply_color_map(calc_data, &colors);

    let file = std::fs::File::create(path)
        .map_err(|e| e.to_string())?;
    let mut writer = std::io::BufWriter::new(file);

    let mut encoder = png::Encoder::new(&mut writer, size, size);
    encoder.set_color(png::ColorType::Rgba);
    encoder.set_depth(png::BitDepth::Eight);
    let _ = encoder.add_text_chunk("FractalParameters".to_string(), metadata);
    let _ = encoder.add_text_chunk("Generics".to_string(), format!("{}", enum_index));

    let mut png_writer = encoder.write_header().map_err(|e| e.to_string())?;
    png_writer.write_image_data(&rgba_data).map_err(|e| e.to_string())?;

    Ok(())
}


#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ImportResult {
    formula:    String,
    size:       u32,
    max_iter:   u16,
    palette:    Palette,
    precision_str: &'static str,
    center_str: String,
    scale_str:  String,
}

fn import_from_png_build_fractal_inner<T: Precision>(metadata_text: &TEXtChunk) -> Result<FractalInner<T>, String> {
    let mut f: FractalInner<T> = serde_json::from_str(&metadata_text.text)
        .map_err(|e| e.to_string())?;

    // Formulacはserializeされないので、数式文字列から作り直す
    let formula = f.formula().to_string();
    f.set_formula(&formula)
        .map_err(|e| e.to_string())?;

    Ok(f)
}


#[tauri::command]
pub async fn import_from_png(path: String) -> Result<ImportResult, String> {
    let file = std::fs::File::open(&path)
        .map_err(|e| e.to_string())?;
    let reader = std::io::BufReader::new(file);

    let decoder = png::Decoder::new(reader);
    let reader = decoder.read_info()
        .map_err(|e| e.to_string())?;

    let metadata_text = reader.info().uncompressed_latin1_text.iter()
        .find(|chunk| chunk.keyword == "FractalParameters")
        .ok_or(format!("Not Found Fractal Parameters in {}.", path))?;
    let enum_index = usize::from_str(&reader.info().uncompressed_latin1_text.iter()
        .find(|chunk| chunk.keyword == "Generics")
        .unwrap_or(&TEXtChunk { keyword: "Generics".into(), text: "0".into() }) /* 存在しない場合は f64 とする */
        .text
    ).map_err(|e| e.to_string())?;

    let (formula, size, max_iter, palette) = {
        // center_strとscale_strの取得時にFRACTALをlockするので、デッドロックしないように、
        // FRACTALの設定時に応答値を同時に取得する
        let mut f = FRACTAL.lock().map_err(|e| e.to_string())?;
        let level = Level::from_index(enum_index)
            .ok_or_else(|| format!("Invalid Generics Parameters ({}) in {}.", enum_index, path))?;
        let mut fractal = match level {
            Level::F64 => Fractal::F64(import_from_png_build_fractal_inner(metadata_text)?),
            Level::F106 => Fractal::F106(import_from_png_build_fractal_inner(metadata_text)?),
            Level::F256 => Fractal::F256(import_from_png_build_fractal_inner(metadata_text)?),
            Level::F512 => Fractal::F512(import_from_png_build_fractal_inner(metadata_text)?),
        };
        fractal.adjust_precision();
        let params = with_fractal!(&fractal, fr => (fr.formula().to_string(), fr.canvas().size().into(), fr.max_iter(), fr.palette().clone()));
        *f = fractal;
        params
    };

    Ok(ImportResult {
        formula,
        size,
        max_iter,
        palette,
        precision_str: get_precision_str(),
        center_str: get_center_str(),
        scale_str: get_scale_str(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::multi_precision::ComplexF106;
    use formulac::core::ComplexNum;

    /// F64 と F106 で、数式とその導関数の値が f64 の精度で一致すること
    #[test]
    fn f64_and_f106_formulas_agree() {
        const EPSILON: f64 = 1e-10;
        let formulas = [
            "z^3 - 1", "z^3 - 0.1", "1.1 * z", "z^0.3333", "1.0e-3 + z", "z^2.5", "z^-2", "z^(1+i)", "1 / z", "gamma(z)", "beta(z, 2.5)", "beta(z^2, z + 1)", "zeta(z)", "zeta(z)^2 + z", "PI * z + E",
            "sin(z)", "cos(z)", "tan(z)", "asin(z)", "acos(z)", "atan(z)",
            "sinh(z)", "cosh(z)", "tanh(z)", "asinh(z)", "acosh(z)", "atanh(z)",
            "exp(z)", "ln(z)", "log10(z)", "sqrt(z)", "sin(z) * cos(z)",
        ];

        for formula in formulas {
            let lo = Formulac::<Complex<f64>>::new(formula).unwrap();
            let hi = Formulac::<ComplexF106>::new(formula).unwrap();

            for (re, im) in [(0.7, 0.3), (1.8, -0.6), (-0.4, 1.2)] {
                let z = [Complex::new(re, im)];
                let w = [ComplexF106::from_parts(F106::from_f64(re), F106::from_f64(im))];
                for (a, b) in lo.newton().eval(&z).into_iter().zip(hi.newton().eval(&w)) {
                    let b = Complex::new(b.re().to_f64(), b.im().to_f64());
                    assert!((a - b).norm() <= EPSILON * a.norm().max(1.0), "{formula} at {z:?}: {a} != {b}");
                }
            }
        }
    }

    /// 中心座標が、保存と読み込みで1ビットも変わらないこと
    #[test]
    fn f106_fractal_survives_png_metadata() {
        let mut fr = Fractal::default().convert(Level::F106);
        let Fractal::F106(fr) = &mut fr else { unreachable!() };
        for i in 1..200 {
            let x = F106::from_f64(i as f64) / F106::from_f64(7.3);
            fr.canvas_mut().set_center(x, -x / F106::from_f64(3.0e5));
            fr.set_formula("z^2 - 2").unwrap();

            let (text, _, _) = save_png_get_data(fr).unwrap();
            let chunk = TEXtChunk { keyword: "FractalParameters".into(), text };
            let loaded: FractalInner<F106> = import_from_png_build_fractal_inner(&chunk).unwrap();
            assert_eq!(loaded.canvas().center(), fr.canvas().center());
            assert_eq!(loaded.formula(), "z^2 - 2");
        }
    }

    fn fractal_at(zoom_level: i32, size: u16, re: f64, im: f64) -> Fractal {
        let canvas = Canvas { center: Complex::new(re, im), zoom_level, size };
        let mut fractal = Fractal::F64(FractalInner { canvas, ..Default::default() });
        fractal.adjust_precision();
        fractal
    }

    /// f64 で計算する範囲では、どの画像サイズでも、隣り合うピクセルの座標を区別できること
    #[test]
    fn f64_is_used_only_while_pixels_are_distinct() {
        for size in [256, 512, 1024, 2048, 4096, 8192] {
            for (re, im) in [(0.0, 0.0), (0.386, 0.427), (-1.9, 0.1), (100.0, -3.0)] {
                let mut switched = false;
                for zoom_level in -400..=400 {
                    match fractal_at(zoom_level, size, re, im) {
                        Fractal::F64(f) => {
                            assert!(!switched, "{size}px at ({re}, {im}): back to f64 at {zoom_level}");
                            let pixel = f.canvas().pixel_width();
                            assert!((re + pixel) - re > pixel * 0.5 && (re + pixel) - re < pixel * 1.5);
                            assert!((im + pixel) - im > pixel * 0.5 && (im + pixel) - im < pixel * 1.5);
                        },
                        _ => switched = true,
                    }
                }
                assert!(switched, "{size}px at ({re}, {im})");
            }
        }
    }

    /// 画像サイズの変更だけでも精度が切り替わり、設定が引き継がれること
    #[test]
    fn precision_follows_image_size() {
        const ZOOM_LEVEL: i32 = 320;
        let mut fractal = fractal_at(ZOOM_LEVEL, 512, 0.386, 0.427);
        let Fractal::F64(f) = &mut fractal else { panic!("f64 is enough for 512 px") };
        f.set_formula("z^4 - 1").unwrap();
        f.canvas_mut().set_size(8192);

        fractal.adjust_precision();
        let Fractal::F106(f) = &mut fractal else { panic!("f64 is not enough for 8192 px") };
        assert_eq!((f.formula(), f.canvas().zoom_level, f.canvas().size()), ("z^4 - 1", ZOOM_LEVEL, 8192));
        f.canvas_mut().set_size(512);

        fractal.adjust_precision();
        let Fractal::F64(f) = &fractal else { panic!("f64 is enough for 512 px") };
        assert_eq!((f.formula(), *f.canvas().center()), ("z^4 - 1", Complex::new(0.386, 0.427)));
    }

    fn canvas_state(fractal: &Fractal) -> (i32, String) {
        with_fractal!(fractal, f => (f.canvas().zoom_level, get_center_str_inner(f.canvas().center())))
    }

    /// 最も高い精度でも足りなくなる直前で拡大が止まり、縮小はできること
    #[test]
    fn zoom_stops_at_precision_limit() {
        const MOUSE: (f64, f64) = (0.8, 0.3);
        for (size, re, im) in [(512, 0.0, 0.0), (512, 1.593, 0.2), (8192, 0.386, 0.427), (512, 100.0, -3.0)] {
            let mut fractal = fractal_at(0, size, re, im);
            let steps = (0..5000).take_while(|_| fractal.zoom(1, MOUSE.0, MOUSE.1)).count();
            let limit = canvas_state(&fractal);
            assert_eq!(limit.0, steps as i32);

            let Fractal::F512(f) = &fractal else { panic!("stopped before the highest precision") };
            let (pixel, magnitude) = (f.canvas().pixel_width(), f.canvas().magnitude());
            assert!(Level::is_available(pixel, magnitude));
            assert!(!Level::is_available(pixel * 0.9, magnitude), "stopped too early at {steps}");

            // 拡大できないときは、中心座標も動かない
            assert!(!fractal.zoom(1, MOUSE.0, MOUSE.1));
            assert!(!fractal.zoom(100, MOUSE.0, MOUSE.1));
            assert_eq!(canvas_state(&fractal), limit);

            // 縮小した後に限界を超える段階を指定すると、限界まで拡大する
            assert!(fractal.zoom(-20, 0.5, 0.5));
            assert_eq!(canvas_state(&fractal).0, limit.0 - 20);
            assert!(fractal.zoom(100, 0.5, 0.5));
            assert_eq!(canvas_state(&fractal), limit);
        }
    }

    /// 画像サイズの変更などで既に限界を超えている場合も、縮小で戻れること
    #[test]
    fn zoom_out_is_possible_beyond_precision_limit() {
        const BEYOND_LIMIT: i32 = 4200;
        let mut fractal = fractal_at(BEYOND_LIMIT, 512, 0.386, 0.427);
        assert!(!fractal.zoom(1, 0.5, 0.5));
        assert!(!fractal.zoom(0, 0.5, 0.5));
        assert!(fractal.zoom(-1, 0.5, 0.5));
        assert_eq!(canvas_state(&fractal).0, BEYOND_LIMIT - 1);
    }

    /// 拡大に合わせて精度が上がり、縮小すると戻ること. 中心座標の桁も失われないこと
    #[test]
    fn precision_follows_zoom() {
        let mut fractal = fractal_at(0, 512, 0.386, 0.427);
        let mut levels = vec![fractal.level()];
        while fractal.zoom(8, 0.8, 0.3) {
            if levels.last() != Some(&fractal.level()) {
                levels.push(fractal.level());
            }
        }
        assert_eq!(levels, [Level::F64, Level::F106, Level::F256, Level::F512]);

        // 拡大する前から映っていた点は、縮小しても画像の中に残る
        while with_fractal!(&fractal, f => f.canvas().zoom_level) > 0 {
            assert!(fractal.zoom(-8, 0.5, 0.5));
        }
        let Fractal::F64(f) = &fractal else { panic!("f64 is enough") };
        assert!((f.canvas().center().re - (0.386 + 0.3 * 2.0)).abs() < 1e-14);
        assert!((f.canvas().center().im - (0.427 + 0.2 * 2.0)).abs() < 1e-14);
    }

    /// F256 と F512 の中心座標が、保存と読み込みで1ビットも変わらないこと
    #[test]
    fn high_precision_fractals_survive_png_metadata() {
        fn check<T: Precision>(fr: &mut FractalInner<T>) {
            let x = T::from_f64(1.0) / T::from_f64(7.3);
            fr.canvas_mut().set_center(x.clone(), -x / T::from_f64(3.0e5));
            let (text, _, _) = save_png_get_data(fr).unwrap();
            let chunk = TEXtChunk { keyword: "FractalParameters".into(), text };
            let loaded: FractalInner<T> = import_from_png_build_fractal_inner(&chunk).unwrap();
            assert_eq!(loaded.canvas().center(), fr.canvas().center());
        }
        for level in [Level::F256, Level::F512] {
            with_fractal!(&mut Fractal::default().convert(level), f => check(f));
        }
    }

    /// 深いズームでも、画像の一部だけを描画しても、すべての反復を F106 で計算した結果と一致すること
    #[test]
    fn f106_render_matches_direct_calculation() {
        const ZOOM_LEVEL: i32 = 480;
        for formula in ["z^3 - 1", "gamma(z) - 1", "zeta(z)"] {
            let mut fractal = fractal_at(ZOOM_LEVEL, 64, 0.0, 0.0);
            with_fractal!(&mut fractal, f => f.set_formula(formula).unwrap());
            let Fractal::F106(f) = &fractal else { panic!("f64 is not enough") };
            for rect in [Rect { x: 0, y: 0, width: 64, height: 64 }, Rect { x: 50, y: 0, width: 14, height: 64 }] {
                assert_eq!(fractal.render(&rect), render_direct(f, &rect), "{formula}, {rect:?}");
            }
        }
    }

    /// フロントエンドで Uint16Array として読めるバイト列を返すこと
    #[test]
    fn render_tile_returns_little_endian_bytes() {
        use tauri::ipc::{InvokeResponseBody, IpcResponse};

        assert_eq!(to_le_bytes(&[0x0102, 0xfffe]), [0x02, 0x01, 0xfe, 0xff]);

        let response = tauri::async_runtime::block_on(render_tile(0, 0, 8, 4)).unwrap();
        let InvokeResponseBody::Raw(bytes) = response.body().unwrap() else { panic!("sent as JSON") };
        assert_eq!(bytes.len(), 8 * 4 * 2);
    }

    /// ピクセルごとに、反復回数に対応する色が並ぶこと
    #[test]
    fn color_map_follows_color_table() {
        for max_iter in [1, 64, 4096] {
            // 複数のチャンクにまたがり、max_iter を超える値も含むデータ
            let buffer: Vec<u16> = (0..150_000u32).map(|i| (i % (u32::from(max_iter) + 3)) as u16).collect();
            let colors = Palette::default().color_table(max_iter);
            let expected: Vec<u8> = buffer.iter()
                .flat_map(|&iter| colors[usize::from(iter.min(max_iter))])
                .collect();
            assert!(apply_color_map(buffer, &colors) == expected, "max_iter = {max_iter}");
        }
        assert!(apply_color_map(Vec::new(), &Palette::default().color_table(64)).is_empty());
    }

    /// 保存したPNGの画像とメタデータが、保存に使った設定と一致すること
    #[test]
    fn saved_png_matches_fractal() {
        const SIZE: u16 = 32;
        const MAX_ITER: u16 = 20;
        let mut fractal = Fractal::default();
        let Fractal::F64(f) = &mut fractal else { unreachable!() };
        f.set_formula("z^4 - 1").unwrap();
        f.set_max_iter(MAX_ITER);
        f.set_palette(Palette::Viridis);
        f.canvas_mut().set_size(SIZE);
        f.canvas_mut().set_center(0.25, -0.5);

        let path = std::env::temp_dir().join(format!("newton-scope-test-{}.png", std::process::id()));
        save_png_inner(&fractal, path.to_str().unwrap()).unwrap();
        let file = std::io::BufReader::new(std::fs::File::open(&path).unwrap());
        let mut reader = png::Decoder::new(file).read_info().unwrap();
        let mut pixels = vec![0; reader.output_buffer_size().unwrap()];
        reader.next_frame(&mut pixels).unwrap();
        std::fs::remove_file(&path).unwrap();

        let text = |keyword: &str| reader.info().uncompressed_latin1_text.iter()
            .find(|chunk| chunk.keyword == keyword).unwrap().clone();
        assert_eq!(text("Generics").text, "0");
        let loaded: FractalInner<f64> = import_from_png_build_fractal_inner(&text("FractalParameters")).unwrap();
        assert_eq!((loaded.formula(), loaded.max_iter(), loaded.palette()), ("z^4 - 1", MAX_ITER, &Palette::Viridis));

        // 画像は上端が先頭で、計算結果は下端が先頭になっている
        let size = usize::from(SIZE);
        let data = Fractal::F64(loaded).render(&Rect { x: 0, y: 0, width: SIZE.into(), height: SIZE.into() });
        let colors = Palette::Viridis.color_table(MAX_ITER);
        let expected: Vec<u8> = data.chunks(size).rev().flatten()
            .flat_map(|&iter| colors[usize::from(iter)])
            .collect();
        assert_eq!(pixels, expected);
    }

    /// パレットを選べなかったバージョンで保存した画像も、読み込めること
    #[test]
    fn metadata_without_palette_is_loaded_as_default() {
        let mut json = serde_json::to_value(FractalInner::<f64>::default()).unwrap();
        json.as_object_mut().unwrap().remove("palette").unwrap();
        let chunk = TEXtChunk { keyword: "FractalParameters".into(), text: json.to_string() };
        let loaded: FractalInner<f64> = import_from_png_build_fractal_inner(&chunk).unwrap();
        assert_eq!(loaded.palette(), &Palette::Jet);
    }

    /// 計算精度が切り替わっても、パレットが引き継がれること
    #[test]
    fn palette_survives_precision_change() {
        let mut fractal = Fractal::default();
        with_fractal!(&mut fractal, f => f.set_palette(Palette::Inferno));
        let palette = with_fractal!(&fractal.convert(Level::F106), f => f.palette().clone());
        assert_eq!(palette, Palette::Inferno);
    }

    #[test]
    fn available_constants_include_builtins_and_imaginary_unit() {
        let constants = get_available_syntax().constants;
        for name in ["PI", "E", "i"] {
            assert!(constants.iter().any(|c| c == name), "{name}");
        }
    }
}
