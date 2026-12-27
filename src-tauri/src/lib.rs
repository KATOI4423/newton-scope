mod calculate;
mod btm;
mod color;
mod multi_precision;
mod newton;
mod orbit_skip;
mod precision;
mod special_function;

#[cfg_attr(mobile, tauri::mobile_entry_point)]
pub fn run() {
  calculate::initialize();

  tauri::Builder::default()
    .invoke_handler(tauri::generate_handler![
      calculate::set_formula,
      calculate::set_max_iter,
      calculate::set_size,
      calculate::initialize,
      calculate::import_from_png,
      calculate::save_png,
      calculate::get_available_syntax,
      calculate::get_default_formula,
      calculate::get_default_size,
      calculate::get_default_max_iter,
      calculate::get_precision_str,
      calculate::get_center_str,
      calculate::get_scale_str,
      calculate::get_size,
      calculate::get_color_table,
      calculate::get_palettes,
      calculate::get_palette_stops,
      calculate::get_default_palette,
      calculate::set_palette,
      calculate::move_view,
      calculate::zoom_view,
      calculate::render_tile,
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
