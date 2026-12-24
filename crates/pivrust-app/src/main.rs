//! Particle image velocimetry with a graphical interface.
#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

mod app;
mod results;
mod session;
mod settings;
mod theme;
mod trial;
mod view;

/// The smallest size of the window, in points.
const SMALLEST: [f32; 2] = [980.0, 620.0];

fn main() -> eframe::Result {
    let icon = eframe::icon_data::from_png_bytes(include_bytes!("../assets/icon.png")).expect("the icon is a PNG");
    let window =
        eframe::egui::ViewportBuilder::default().with_inner_size([1360.0, 860.0]).with_min_inner_size(SMALLEST);
    let options =
        eframe::NativeOptions { viewport: window.with_title("PIVRust").with_icon(icon), ..Default::default() };
    // images and settings files can be given on the command line, as when they are opened with the program
    let paths: Vec<std::path::PathBuf> = std::env::args_os().skip(1).map(Into::into).collect();
    eframe::run_native(
        "PIVRust",
        options,
        Box::new(move |cc| {
            let mut app = app::App::new(&cc.egui_ctx);
            let (recipes, images): (Vec<_>, Vec<_>) =
                paths.into_iter().partition(|p| p.extension().is_some_and(|e| e.eq_ignore_ascii_case("toml")));
            recipes.iter().for_each(|r| app.session.read_recipe(r));
            if !images.is_empty() {
                app.session.open(images);
            }
            if let Some(picture) = std::env::var_os("PIVRUST_TRIAL") {
                return Ok(Box::new(trial::Trial::new(app, picture.into())));
            }
            Ok(Box::new(app))
        }),
    )
}
