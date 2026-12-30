fn main() {
  // Web 版 (wasm) は Tauri を使わない. build.rs では cfg!(target_arch) がビルドする側の値になるので、環境変数で判定する
  if std::env::var("CARGO_CFG_TARGET_ARCH").as_deref() != Ok("wasm32") {
    tauri_build::build()
  }
}
