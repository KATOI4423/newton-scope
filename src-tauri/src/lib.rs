mod calculate;
mod btm;
mod color;
#[cfg(not(target_arch = "wasm32"))]
mod commands;
mod multi_precision;
mod newton;
mod orbit_skip;
mod precision;
mod special_function;
#[cfg(target_arch = "wasm32")]
mod web;

#[cfg(not(target_arch = "wasm32"))]
#[cfg_attr(mobile, tauri::mobile_entry_point)]
pub fn run() {
  calculate::initialize();

  tauri::Builder::default()
    .invoke_handler(tauri::generate_handler![
      commands::set_formula,
      commands::set_max_iter,
      commands::set_size,
      commands::initialize,
      commands::import_from_png,
      commands::save_png,
      commands::get_available_syntax,
      commands::get_default_formula,
      commands::get_default_size,
      commands::get_default_max_iter,
      commands::get_precision_str,
      commands::get_center_str,
      commands::get_scale_str,
      commands::get_size,
      commands::get_color_table,
      commands::get_palettes,
      commands::get_palette_stops,
      commands::get_default_palette,
      commands::set_palette,
      commands::move_view,
      commands::zoom_view,
      commands::render_tile,
    ])
    .setup(|app| {
      if cfg!(debug_assertions) {
        app.handle().plugin(
          tauri_plugin_log::Builder::default()
            .level(log::LevelFilter::Info)
            .build(),
        )?;
      }
      Ok(())
    })
    .plugin(tauri_plugin_dialog::init())
    .plugin(tauri_plugin_fs::init())
    .run(tauri::generate_context!())
    .expect("error while running tauri application");
}
