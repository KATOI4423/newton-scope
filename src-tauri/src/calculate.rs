use formulac::{
    Builder,
    CompiledFormulas,
    core::ComplexNum,
    err::ParseError,
    UserFn,
};
use num_complex::Complex;
use once_cell::sync::Lazy;
use png;
use png::text_metadata::TEXtChunk;
use rayon::prelude::*;
use serde::{
    Serialize, Deserialize,
};
use serde::de::DeserializeOwned;
use std::ops::{
    AddAssign,
    Div,
    SubAssign,
    MulAssign,
    DivAssign,
    RemAssign,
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
use crate::multi_precision::{
    ComplexF106,
    F106,
    RealMath,
};
use crate::newton::{
    DirectCalc,
    NewtonMap,
    View,
};
use crate::special_function::{
    gamma::{
        Gamma,
        Digamma,
    },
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
struct FormulacInner<C: ComplexNum>
where
{
    /// [f, f'] を同時に計算する数式
    newton: CompiledFormulas<C, ARITY, 2>,
}

impl<C> std::fmt::Debug for FormulacInner<C>
where
    C: ComplexNum,
{
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("FormulacInner")
            .field("Generics", &std::any::type_name::<C>())
            .finish_non_exhaustive()
    }
}

impl<C> FormulacInner<C>
where
    C: ComplexNum + Gamma + Digamma + Send + Sync + 'static,
{
    fn new() -> Self {
        Self {
            newton: Self::initialize(default::FORMULA).unwrap(),
        }
    }

    fn initialize(formula: &str) -> Result<CompiledFormulas<C, ARITY, 2>, ParseError>
    {
        let gamma = UserFn::new("gamma", |[z]: [C; ARITY]| z.gamma())
            .with_derivative([UserFn::new("gamma'", |[z]: [C; ARITY]| { z.gamma() * z.digamma()})])
            .expect("The count of derivatives are different from ARITY");
        Builder::<C, ARITY>::new(formula, ["z"])
            .with_user_functions([
                gamma
            ])
            .compile_with_derivative_fused("z")
    }

    fn set_formula(&mut self, formula: &str) -> Result<(), ParseError>
    {
        self.newton = Self::initialize(formula)?;
        Ok(())
    }

    fn newton(&self) -> &CompiledFormulas<C, ARITY, 2> {
        &self.newton
    }
}

impl<C: ComplexNum> Default for FormulacInner<C>
where
    C: ComplexNum + Gamma + Digamma + Send + Sync + 'static,
{
    fn default() -> Self {
        let mut default = Self::new();
        let _ = default.set_formula(default::FORMULA); // 失敗しないので
        default
    }
}

/// FormulacInnerのジェネリクス切り替え用enum
#[derive(Debug, Clone)]
enum Formulac {
    F64(FormulacInner<Complex<f64>>),
    F106(FormulacInner<ComplexF106>),
}

impl Default for Formulac {
    fn default() -> Self {
        Self::F64(FormulacInner::default())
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

impl<T: RealMath> Canvas<T>
where
    T: RealMath + FromStr + Send + Sync + 'static
        + AddAssign + SubAssign + MulAssign + DivAssign + RemAssign,
{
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

    fn scale(&self) -> T {
        T::from_f64(2.0f64.powf(self.zoom_level as f64 * Self::zoom_step()))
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
struct FractalInner<T>
where
    T: RealMath + FromStr + Send + Sync + 'static
        + AddAssign + SubAssign + MulAssign + DivAssign + RemAssign,
{
    #[serde(skip)] // 数式文字列の情報のみで良いため、Formulacはserializeしない
    formulac:   Formulac,
    formula:    String,
    canvas:     Canvas<T>,
    max_iter:   u16,
}

impl<T> std::fmt::Debug for FractalInner<T>
where
    T: RealMath + FromStr + Send + Sync + 'static
        + AddAssign + SubAssign + MulAssign + DivAssign + RemAssign,
{
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("FractalInner")
            .field("formula", &self.formula)
            .field("canvas", &self.canvas)
            .field("max_iter", &self.max_iter)
            .finish_non_exhaustive()
    }
}

impl<T> FractalInner<T>
where
    T: RealMath + FromStr + Send + Sync + 'static
        + AddAssign + SubAssign + MulAssign + DivAssign + RemAssign,
{
    fn formulac(&self) -> &Formulac {
        &self.formulac
    }

    fn formulac_mut(&mut self) ->&mut Formulac {
        &mut self.formulac
    }

    fn set_formula(&mut self, formula: &str) -> Result<(), ParseError> {
        match self.formulac_mut() {
            Formulac::F64(f) => f.set_formula(formula)?,
            Formulac::F106(f) => f.set_formula(formula)?,
        }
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
}

impl<T> Default for FractalInner<T>
where
    T: RealMath + FromStr + Send + Sync + 'static
        + AddAssign + SubAssign + MulAssign + DivAssign + RemAssign,
{
    fn default() -> Self {
        Self {
            formulac:   Formulac::default(),
            formula:    default::FORMULA.to_string(),
            canvas:     Canvas::default(),
            max_iter:   default::FRACTAL_MAX_ITER,
        }
    }
}

#[derive(Debug, Clone)]
enum Fractal {
    F64(FractalInner<f64>),
    F106(FractalInner<F106>),
}

impl Default for Fractal {
    fn default() -> Self {
        Self::F64(FractalInner::default())
    }
}

impl Fractal {
    const fn to_index(&self) -> usize {
        match self {
            Self::F64(_) => 0,
            Self::F106(_) => 1,
        }
    }

    /// 隣り合うピクセルを、f64 では十分に区別できないかどうかを判定する
    fn needs_f106(&self) -> bool {
        /// 隣り合うピクセルの間隔が、f64 の刻み幅の何倍以上必要か
        const MIN_ULPS_PER_PIXEL: f64 = 4.0;

        let (center, pixel) = match self {
            Self::F64(f) => (*f.canvas().center(), f.canvas().pixel_width()),
            Self::F106(f) => {
                let center = f.canvas().center();
                (Complex::new(center.re.to_f64(), center.im.to_f64()), f.canvas().pixel_width())
            },
        };
        // 中心が 0 に近くても、反復の途中の値は 1 程度の大きさになるので、1 を下限とする
        let magnitude = center.re.abs().max(center.im.abs()).max(1.0);
        pixel < MIN_ULPS_PER_PIXEL * f64::EPSILON * magnitude
    }

    /// 表示範囲に合わせて、計算精度を切り替える
    ///
    /// 表示範囲または画像サイズを変更した後に呼ぶ
    fn adjust_precision(&mut self) {
        // TODO: F106 でも不足する場合のために、更に高精度な型の実装
        if self.needs_f106() {
            self.up();
        } else {
            self.down();
        }
    }

    // 浮動小数点のビット幅を1段階下げる
    fn down(&mut self) {
        match self {
            Self::F64(_) => (), // 最低値
            // Self::F128(f) => {
            Self::F106(f) => {
                let max_iter = f.max_iter();

                let center = f.canvas().center();
                let center = Complex::new(center.re.to_f64(), center.im.to_f64());
                let zoom_level = f.canvas().zoom_level;
                let size = f.canvas().size();
                let canvas = Canvas { center, zoom_level, size };

                let formula = f.formula.clone();
                let mut formulac = FormulacInner::new();
                formulac.set_formula(&formula).unwrap(); // 一回作成に成功しているので、失敗しない
                let formulac = Formulac::F64(formulac);

                *self = Self::F64(FractalInner { formulac, formula, canvas, max_iter });
            }
        }
    }

    // 浮動小数点のビット幅を1段階上げる
    fn up(&mut self) {
        match self {
            Self::F64(f) => {
                let max_iter = f.max_iter();

                let center = f.canvas().center();
                let center = Complex::new(F106::from_f64(center.re), F106::from_f64(center.im));
                let zoom_level = f.canvas().zoom_level;
                let size = f.canvas().size();
                let canvas = Canvas { center, zoom_level, size };

                let formula = f.formula.clone();
                let mut formulac = FormulacInner::new();
                formulac.set_formula(&formula).unwrap(); // 一回作成に成功しているので、失敗しない
                let formulac = Formulac::F106(formulac);

                *self = Self::F106(FractalInner { formulac, formula, canvas, max_iter })
            },
            Self::F106(_) => (), // 最大値
        }
    }

    /// 指定された矩形領域の反復回数を計算する
    fn render(&self, x: u32, y: u32, w: u32, h: u32) -> Vec<u16> {
        match self {
            Self::F64(fr) => {
                let Formulac::F64(fo) = fr.formulac() else { unreachable!() };
                render_tile_inner(fr, fo, x, y, w, h)
            },
            Self::F106(fr) => {
                let Formulac::F106(fo) = fr.formulac() else { unreachable!() };
                render_tile_inner(fr, fo, x, y, w, h)
            },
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
    operators: Vec<String>,
    constants: Vec<String>,
    functions: Vec<String>,
}

#[tauri::command]
pub fn get_available_syntax() -> Syntax {
    let from = |vec: Vec<&str>| -> Vec<String> {
        vec.iter().map(|str| str.to_string()).collect()
    };

    let operators = from(formulac::operators::OperatorKind::symbols().to_vec());

    let mut constants = from(formulac::constants::BUILTIN_CONSTANT_NAMES.to_vec());
    constants.push(formulac::lexer::IMAGINARY_UNIT.to_string());

    let mut functions = from(formulac::functions::FunctionKind::symbols().to_vec());
    functions.push("gamma".into());

    Syntax {
        operators,
        constants,
        functions,
    }
}

/// 指数表記の際に、小数点がない場合は ".0" を追加する
fn format_with_decimal<T>(x: T) -> String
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
fn get_center_str_inner<T>(center: Complex<T>) -> String
where
    T: RealMath + std::fmt::LowerExp,
{
    format!("({re}, {im})",
        re = format_with_decimal(center.re),
        im = format_with_decimal(center.im)
    )
}

#[tauri::command]
pub fn get_center_str() -> String {
    match &*FRACTAL.lock().unwrap() {
        Fractal::F64(f) => get_center_str_inner(f.canvas().center().clone()),
        Fractal::F106(f) => get_center_str_inner(f.canvas().center().clone()),
    }
}

#[tauri::command]
pub fn get_scale_str() -> String {
    match &*FRACTAL.lock().unwrap() {
        Fractal::F64(f) => format_with_decimal(f.canvas().scale().clone()),
        Fractal::F106(f) => format_with_decimal(f.canvas().scale().clone()),
    }
}

#[tauri::command]
pub fn get_default_size() -> i32 {
    default::CANVAS_SIZE.into()
}

#[tauri::command]
pub fn get_size() -> i32 {
    match &*FRACTAL.lock().unwrap() {
        Fractal::F64(f) => f.canvas().size().into(),
        Fractal::F106(f) => f.canvas().size().into(),
    }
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
        let result = match &mut *FRACTAL.lock().unwrap() {
            Fractal::F64(f) => f.set_formula(&formula),
            Fractal::F106(f) => f.set_formula(&formula),
        };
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
    match &mut *FRACTAL.lock().unwrap() {
        Fractal::F64(f) => f.set_max_iter(max_iter),
        Fractal::F106(f) => f.set_max_iter(max_iter),
    }
}

#[tauri::command]
pub fn set_size(size: u16) {
    let mut fractal = FRACTAL.lock().unwrap();
    match &mut *fractal {
        Fractal::F64(f) => f.canvas_mut().set_size(size),
        Fractal::F106(f) => f.canvas_mut().set_size(size),
    }
    fractal.adjust_precision();
}

// Tの差を吸収するために別関数にする
fn move_view_inner<T>(f: &mut FractalInner<T>, dx: f64, dy: f64)
where
    T: RealMath + FromStr + Send + Sync + 'static
        + AddAssign + SubAssign + MulAssign + DivAssign + RemAssign,
{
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
        match &mut *fractal {
            Fractal::F64(f) => move_view_inner(f, dx, dy),
            Fractal::F106(f) => move_view_inner(f, dx, dy),
        }
        fractal.adjust_precision();
    }).await;
}

/// # 縮尺を変更する
#[tauri::command]
pub async fn zoom_view(level: i32, x: f64, y: f64) {
    let _ = tauri::async_runtime::spawn_blocking(move || {
        let mut fractal = FRACTAL.lock().unwrap();
        match &mut *fractal {
            Fractal::F64(f) => f.canvas_mut().zoom_around_point(level, x, y),
            Fractal::F106(f) => f.canvas_mut().zoom_around_point(level, x, y),
        }
        fractal.adjust_precision();
    }).await;
}

fn render_tile_inner<T, C>(fr: &FractalInner<T>, fo: &FormulacInner<C>, x: u32, y: u32, w: u32, h: u32) -> Vec<u16>
where
    T: RealMath + FromStr + Send + Sync + 'static
        + AddAssign + SubAssign + MulAssign + DivAssign + RemAssign,
    C: ComplexNum<Real = T> + From<Complex<T>> + Div<Output = C>
        + Gamma + Digamma + Send + Sync + 'static,
{
    let pixel = DirectCalc {
        map: NewtonMap::new(fo.newton().clone(), C::one()),
        view: View {
            center: C::from(fr.canvas().center().clone()),
            width: fr.canvas().width_f64(),
            size: fr.canvas().size(),
        },
        max_itr: fr.max_iter(),
    };
    btm::calc_rect(&pixel, &Rect { x, y, width: w, height: h })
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
        to_le_bytes(&snapshot().render(x, y, w, h))
    }).await;

    match result {
        Ok(data) => Ok(Response::new(data)),
        Err(e) => Err(e.to_string())
    }
}

fn to_le_bytes(data: &[u16]) -> Vec<u8> {
    data.iter().flat_map(|v| v.to_le_bytes()).collect()
}

fn jet(t: f64) -> [u8; 4] {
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

fn apply_color_map(buffer: Vec<u16>, max_iter: u16) -> Vec<u8> {
    const CHUNK: usize = 1 << 16; // 1タスクで処理するピクセル数

    // 反復回数は高々 max_iter 通りなので、色を先に計算しておく
    let colors: Vec<[u8; 4]> = (0..=max_iter)
        .map(|iter| jet(iter as f64 / max_iter as f64))
        .collect();

    let mut rgba = vec![0; buffer.len() * 4];
    rgba.par_chunks_mut(CHUNK * 4)
        .zip(buffer.par_chunks(CHUNK))
        .for_each(|(rgba, iters)| {
            for (pixel, &iter) in rgba.as_chunks_mut().0.iter_mut().zip(iters) {
                *pixel = colors[usize::from(iter.min(max_iter))];
            }
        });
    rgba
}

fn save_png_get_data<T>(f: &FractalInner<T>) -> Result<(String, u32, u16), String>
where
    T: RealMath + FromStr + Send + Sync + 'static
        + AddAssign + SubAssign + MulAssign + DivAssign + RemAssign
        + Serialize,
{
    let size = f.canvas().size() as u32;
    let max_iter = f.max_iter();
    let metadata = serde_json::to_string(f)
        .map_err(|e| format!("Inner Error: JSON serialization failed: {}", e))?;
    Ok((metadata, size, max_iter))
}

#[tauri::command]
pub async fn save_png(path: String) -> Result<(), String> {
    // 途中で設定が変更されても画像とメタデータが一致するように、同じ複製から両方を作る
    tauri::async_runtime::spawn_blocking(move || save_png_inner(&snapshot(), &path))
        .await
        .map_err(|e| e.to_string())?
}

fn save_png_inner(fractal: &Fractal, path: &str) -> Result<(), String> {
    let (metadata, size, max_iter) = match fractal {
        Fractal::F64(f) => save_png_get_data(f)?,
        Fractal::F106(f) => save_png_get_data(f)?,
    };
    let enum_index = fractal.to_index();

    let calc_data = {
        let mut raw_data = fractal.render(0, 0, size, size);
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
    let rgba_data = apply_color_map(calc_data, max_iter);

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
    center_str: String,
    scale_str:  String,
}

fn import_from_png_build_fractal_inner<T>(metadata_text: &TEXtChunk, formulac: Formulac) -> Result<FractalInner<T>, String>
where
    T: RealMath + FromStr + Send + Sync + 'static
        + AddAssign + SubAssign + MulAssign + DivAssign + RemAssign
        + DeserializeOwned,
{
    let mut f: FractalInner<T> = serde_json::from_str(&metadata_text.text)
        .map_err(|e| e.to_string())?;

    // Formulacはserializeされないので、T に対応するものを設定する
    f.formulac = formulac;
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
        .ok_or(format!("Not Found Fractal Parameters in {}.", &path))?;
    let enum_index = usize::from_str(&reader.info().uncompressed_latin1_text.iter()
        .find(|chunk| chunk.keyword == "Generics")
        .unwrap_or(&&TEXtChunk { keyword: "Generics".into(), text: "0".into() }) /* 存在しない場合は f64 とする */
        .text
    ).map_err(|e| e.to_string())?;

    let (formula, size, max_iter) = {
        // center_strとscale_strの取得時にFRACTALをlockするので、デッドロックしないように、
        // FRACTALの設定時に応答値を同時に取得する
        let mut f = FRACTAL.lock().map_err(|e| e.to_string())?;
        let mut fractal = match enum_index {
            0 => Fractal::F64(import_from_png_build_fractal_inner(
                metadata_text, Formulac::F64(FormulacInner::new()),
            )?),
            1 => Fractal::F106(import_from_png_build_fractal_inner(
                metadata_text, Formulac::F106(FormulacInner::new()),
            )?),
            _ => return Err(format!("Invalid Generics Parameters ({}) in {}.", enum_index, &path)),
        };
        fractal.adjust_precision();
        let params = match &fractal {
            Fractal::F64(fr) => (fr.formula().to_string(), fr.canvas().size().into(), fr.max_iter()),
            Fractal::F106(fr) => (fr.formula().to_string(), fr.canvas().size().into(), fr.max_iter()),
        };
        *f = fractal;
        params
    };

    Ok(ImportResult {
        formula,
        size,
        max_iter,
        center_str: get_center_str(),
        scale_str: get_scale_str(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// F64 と F106 で、数式とその導関数の値が f64 の精度で一致すること
    #[test]
    fn f64_and_f106_formulas_agree() {
        const EPSILON: f64 = 1e-10;
        let formulas = [
            "z^3 - 1", "z^3 - 0.1", "1.1 * z", "z^0.3333", "1.0e-3 + z", "z^2.5", "z^-2", "z^(1+i)", "1 / z", "gamma(z)", "PI * z + E",
            "sin(z)", "cos(z)", "tan(z)", "asin(z)", "acos(z)", "atan(z)",
            "sinh(z)", "cosh(z)", "tanh(z)", "asinh(z)", "acosh(z)", "atanh(z)",
            "exp(z)", "ln(z)", "log10(z)", "sqrt(z)", "sin(z) * cos(z)",
        ];

        for formula in formulas {
            let mut lo = FormulacInner::<Complex<f64>>::new();
            let mut hi = FormulacInner::<ComplexF106>::new();
            lo.set_formula(formula).unwrap();
            hi.set_formula(formula).unwrap();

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
        let mut fr = Fractal::default();
        fr.up();
        let Fractal::F106(fr) = &mut fr else { unreachable!() };
        for i in 1..200 {
            let x = F106::from_f64(i as f64) / F106::from_f64(7.3);
            fr.canvas_mut().set_center(x, -x / F106::from_f64(3.0e5));
            fr.set_formula("z^2 - 2").unwrap();

            let (text, _, _) = save_png_get_data(fr).unwrap();
            let chunk = TEXtChunk { keyword: "FractalParameters".into(), text };
            let loaded: FractalInner<F106> = import_from_png_build_fractal_inner(
                &chunk, Formulac::F106(FormulacInner::new()),
            ).unwrap();
            assert_eq!(loaded.canvas().center(), fr.canvas().center());
            assert_eq!(loaded.formula(), "z^2 - 2");
            assert!(matches!(loaded.formulac(), Formulac::F106(_)));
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
                        Fractal::F106(_) => switched = true,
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
        assert!(matches!(f.formulac(), Formulac::F106(_)));
        assert_eq!((f.formula(), f.canvas().zoom_level, f.canvas().size()), ("z^4 - 1", ZOOM_LEVEL, 8192));
        f.canvas_mut().set_size(512);

        fractal.adjust_precision();
        let Fractal::F64(f) = &fractal else { panic!("f64 is enough for 512 px") };
        assert!(matches!(f.formulac(), Formulac::F64(_)));
        assert_eq!((f.formula(), *f.canvas().center()), ("z^4 - 1", Complex::new(0.386, 0.427)));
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

    /// 色の表を引いた結果が、ピクセルごとに計算した色と一致すること
    #[test]
    fn color_map_matches_jet() {
        for max_iter in [1, 64, 4096] {
            // 複数のチャンクにまたがり、max_iter を超える値も含むデータ
            let buffer: Vec<u16> = (0..150_000u32).map(|i| (i % (u32::from(max_iter) + 3)) as u16).collect();
            let expected: Vec<u8> = buffer.iter()
                .flat_map(|&iter| jet(f64::from(iter) / f64::from(max_iter)))
                .collect();
            assert!(apply_color_map(buffer, max_iter) == expected, "max_iter = {max_iter}");
        }
        assert!(apply_color_map(Vec::new(), 64).is_empty());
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
        let loaded: FractalInner<f64> = import_from_png_build_fractal_inner(
            &text("FractalParameters"), Formulac::F64(FormulacInner::new()),
        ).unwrap();
        assert_eq!((loaded.formula(), loaded.max_iter()), ("z^4 - 1", MAX_ITER));

        // 画像は上端が先頭で、計算結果は下端が先頭になっている
        let size = usize::from(SIZE);
        let data = Fractal::F64(loaded).render(0, 0, SIZE.into(), SIZE.into());
        let expected: Vec<u8> = data.chunks(size).rev().flatten()
            .flat_map(|&iter| jet(f64::from(iter) / f64::from(MAX_ITER)))
            .collect();
        assert_eq!(pixels, expected);
    }

    #[test]
    fn available_constants_include_builtins_and_imaginary_unit() {
        let constants = get_available_syntax().constants;
        for name in ["PI", "E", "i"] {
            assert!(constants.iter().any(|c| c == name), "{name}");
        }
    }
}
