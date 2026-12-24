//! The window: bars at the top and bottom, panels at the sides, the canvas between them.

use std::sync::Arc;

use eframe::egui::{
    self, vec2, Align, Button, CentralPanel, Context, Frame, Key, KeyboardShortcut, Layout, Margin, Modifiers, Panel,
    ProgressBar, RichText, Slider, Spinner, Theme, Ui,
};
use egui_phosphor::regular as icon;
use pivrust::config::Method;

use crate::results::Results;
use crate::session::Session;
use crate::settings;
use crate::theme::{self, PRIMARY};
use crate::view::{Tool, View};

const IMAGES: [&str; 11] = ["tif", "tiff", "png", "bmp", "jpg", "jpeg", "pgm", "pbm", "ppm", "pnm", "gif"];

pub struct App {
    pub session: Session,
    pub view: View,
    pub results: Results,
}

impl App {
    pub fn new(ctx: &Context) -> Self {
        theme::apply(ctx);
        let ctx = ctx.clone();
        let session = Session::new(Arc::new(move || ctx.request_repaint()));
        Self { session, view: View::default(), results: Results::default() }
    }

    pub fn show(&mut self, ui: &mut Ui) {
        self.session.poll();
        self.input(ui);
        let before = self.session.config.clone();
        let bar = Frame::side_top_panel(ui.style()).inner_margin(Margin::symmetric(10, 7));
        Panel::top("top").frame(bar).show(ui, |ui| self.top(ui));
        Panel::bottom("bottom").frame(bar).show(ui, |ui| self.bottom(ui));
        let side = Frame::side_top_panel(ui.style()).inner_margin(Margin { left: 10, right: 6, top: 4, bottom: 4 });
        Panel::left("settings")
            .frame(side)
            .default_size(332.0)
            .size_range(300.0..=460.0)
            .show(ui, |ui| settings::show(ui, &mut self.session, &mut self.view));
        self.results.update(&mut self.session);
        Panel::right("results")
            .frame(side)
            .default_size(318.0)
            .size_range(290.0..=560.0)
            .show(ui, |ui| self.results.show(ui, &mut self.session, &mut self.view));
        CentralPanel::no_frame().show(ui, |ui| {
            if self.session.has_images() {
                Panel::top("tools").frame(bar).show(ui, |ui| self.tools(ui));
                CentralPanel::no_frame().show(ui, |ui| self.view.show(ui, &mut self.session, self.results.shown()));
            } else {
                self.welcome(ui);
            }
        });
        if self.session.config != before {
            self.session.refresh();
            ui.ctx().request_repaint();
        }
    }

    /// Files that were dropped, and keys.
    fn input(&mut self, ui: &Ui) {
        let dropped: Vec<_> = ui.input(|i| i.raw.dropped_files.iter().map(|f| f.path().to_path_buf()).collect());
        if let [one] = &dropped[..] {
            if one.extension().is_some_and(|e| e.eq_ignore_ascii_case("toml")) {
                return self.session.read_recipe(one);
            }
        }
        if !dropped.is_empty() {
            self.session.open(dropped);
        }
        let pressed = |key| ui.input_mut(|i| i.consume_shortcut(&KeyboardShortcut::new(Modifiers::COMMAND, key)));
        if pressed(Key::O) {
            self.pick_images();
        }
        if pressed(Key::Enter) {
            self.session.analyze_pair();
        }
        if ui.ctx().memory(|m| m.focused().is_some()) || !self.session.has_images() {
            return;
        }
        let last = self.session.pair_count().saturating_sub(1);
        if ui.input(|i| i.key_pressed(Key::ArrowRight)) {
            self.session.current = (self.session.current + 1).min(last);
        }
        if ui.input(|i| i.key_pressed(Key::ArrowLeft)) {
            self.session.current = self.session.current.saturating_sub(1);
        }
        if ui.input(|i| i.key_pressed(Key::Space)) {
            self.session.second = !self.session.second;
        }
    }

    fn pick_images(&mut self) {
        if let Some(files) = rfd::FileDialog::new().add_filter("Images", &IMAGES).pick_files() {
            self.session.open(files);
        }
    }

    fn pick_folder(&mut self) {
        if let Some(folder) = rfd::FileDialog::new().set_title("Folder of images").pick_folder() {
            self.session.open(vec![folder]);
        }
    }

    fn top(&mut self, ui: &mut Ui) {
        ui.horizontal(|ui| {
            if ui.button(format!("{}  Open images…", icon::IMAGES)).on_hover_text("Ctrl+O").clicked() {
                self.pick_images();
            }
            if ui.button(format!("{}  Open folder…", icon::FOLDER_OPEN)).clicked() {
                self.pick_folder();
            }
            ui.menu_button(format!("{}  Settings file", icon::FILE_TEXT), |ui| {
                let dialog = || rfd::FileDialog::new().add_filter("Settings", &["toml"]);
                if ui.button("Read…").on_hover_text("Use the settings of an earlier analysis").clicked() {
                    ui.close();
                    if let Some(path) = dialog().pick_file() {
                        self.session.read_recipe(&path);
                    }
                }
                if ui.button("Save…").on_hover_text("For the pivrust command line and for next time").clicked() {
                    ui.close();
                    if let Some(path) = dialog().set_file_name("settings.toml").save_file() {
                        self.session.write_recipe(&path);
                    }
                }
            });
            ui.separator();
            if self.session.busy() {
                if ui.button(format!("{}  Stop", icon::STOP)).clicked() {
                    self.session.cancel();
                }
            } else {
                let ready = self.session.pair_count() > 0;
                let one = self.session.config.method != Method::Ensemble;
                let text = if one { "Analyse pair" } else { "Analyse ensemble" };
                let label = RichText::new(format!("{}  {text}", icon::PLAY)).color(egui::Color32::WHITE);
                let button = ui.add_enabled(ready, Button::new(label).fill(PRIMARY));
                if button.on_hover_text("Ctrl+Enter").clicked() {
                    self.session.analyze_pair();
                }
                let all = Button::new(format!("{}  Analyse all", icon::FAST_FORWARD));
                if one && ui.add_enabled(ready, all).clicked() {
                    self.session.analyze_all();
                }
            }
            let save = Button::new(format!("{}  Save results…", icon::FLOPPY_DISK));
            let ready = self.session.result_count() > 0 && !self.session.busy();
            let hint = "All fields and the settings that made them. Formats are chosen on the right.";
            if ui.add_enabled(ready, save).on_hover_text(hint).clicked() {
                self.results.pick_and_save(&mut self.session);
            }
            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                let dark = ui.visuals().dark_mode;
                let (symbol, name) = if dark { (icon::SUN, "Light theme") } else { (icon::MOON, "Dark theme") };
                if ui.button(symbol).on_hover_text(name).clicked() {
                    ui.ctx().set_theme(if dark { Theme::Light } else { Theme::Dark });
                }
            });
        });
    }

    fn tools(&mut self, ui: &mut Ui) {
        if ui.available_width() > 900.0 {
            ui.horizontal(|ui| {
                self.tool_buttons(ui);
                ui.separator();
                self.layers(ui);
            });
        } else {
            ui.horizontal_wrapped(|ui| self.tool_buttons(ui));
            ui.horizontal(|ui| self.layers(ui));
        }
    }

    fn tool_buttons(&mut self, ui: &mut Ui) {
        for (tool, symbol, name, hint) in Tool::ALL {
            let chosen = self.view.tool == tool;
            let button = Button::new(format!("{symbol}  {name}")).selected(chosen).frame_when_inactive(false);
            if ui.add(button).on_hover_text(hint).clicked() {
                self.view.choose(tool);
            }
        }
    }

    /// What is drawn.
    fn layers(&mut self, ui: &mut Ui) {
        ui.checkbox(&mut self.view.show_image, "Image");
        ui.checkbox(&mut self.view.show_map, "Colours");
        ui.checkbox(&mut self.view.show_arrows, "Arrows");
        if ui.button(format!("{}  Fit", icon::CORNERS_OUT)).on_hover_text("See the whole image").clicked() {
            self.view.fit();
        }
    }

    fn bottom(&mut self, ui: &mut Ui) {
        let pairs = self.session.pair_count();
        if pairs > 0 {
            ui.horizontal(|ui| {
                let last = pairs - 1;
                let current = &mut self.session.current;
                if ui.add_enabled(*current > 0, Button::new(icon::CARET_LEFT)).on_hover_text("Previous pair").clicked()
                {
                    *current -= 1;
                }
                let mut number = *current + 1;
                let slider = Slider::new(&mut number, 1..=pairs).custom_formatter(|n, _| format!("{n} of {pairs}"));
                if ui.add_enabled(pairs > 1, slider).changed() {
                    *current = number - 1;
                }
                if ui.add_enabled(*current < last, Button::new(icon::CARET_RIGHT)).on_hover_text("Next pair").clicked()
                {
                    *current += 1;
                }
                let names = self.session.pair_names().map(|(a, b)| (a.to_string(), b.to_string()));
                if let Some((a, b)) = names {
                    ui.selectable_value(&mut self.session.second, false, a).on_hover_text("First image (Space)");
                    ui.selectable_value(&mut self.session.second, true, b).on_hover_text("Second image (Space)");
                }
                let count = self.session.result_count();
                if count > 1 {
                    ui.checkbox(&mut self.session.show_mean, format!("Mean of {count} fields"));
                }
                ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                    ui.add(egui::Label::new(&self.view.readout).truncate());
                });
            });
        }
        ui.horizontal(|ui| {
            ui.set_min_height(20.0);
            if let Some((title, done, total)) = self.session.progress() {
                if total > 1 {
                    let share = done as f32 / total as f32;
                    ui.add(ProgressBar::new(share).desired_width(220.0).text(format!("{done} of {total}")));
                } else {
                    ui.add(Spinner::new().size(16.0));
                }
                ui.label(title);
            } else if self.results.question(ui, &mut self.session) {
            } else if let Some(message) = &self.session.message {
                let color = if message.error { ui.visuals().error_fg_color } else { ui.visuals().text_color() };
                let symbol = if message.error { icon::WARNING_CIRCLE } else { icon::INFO };
                ui.label(RichText::new(symbol).color(color));
                ui.add(egui::Label::new(RichText::new(&message.text).color(color)).wrap());
            } else if self.session.outdated() {
                ui.label(icon::INFO);
                ui.label("The settings have changed. Analyse again to see their effect.");
            } else {
                ui.weak(if pairs > 0 { "Ready" } else { "Open images to begin" });
            }
        });
    }

    fn welcome(&mut self, ui: &mut Ui) {
        ui.painter().rect_filled(ui.max_rect(), 0.0, ui.visuals().panel_fill);
        let height = ui.available_height();
        ui.vertical_centered(|ui| {
            ui.add_space((height * 0.32).max(20.0));
            ui.heading("Open the images of a recording");
            ui.add_space(4.0);
            ui.weak("Choose image files or a folder, or drop them here. TIFF, PNG, BMP and JPEG in 8 or 16 bits.");
            ui.add_space(14.0);
            let width = 380.0_f32.min(ui.available_width());
            ui.allocate_ui(vec2(width, 32.0), |ui| {
                ui.columns(3, |c| {
                    let label = RichText::new("Open images…").color(egui::Color32::WHITE);
                    let size = vec2(c[0].available_width(), 32.0);
                    if c[0].add_sized(size, Button::new(label).fill(PRIMARY)).clicked() {
                        self.pick_images();
                    }
                    if c[1].add_sized(size, Button::new("Open folder…")).clicked() {
                        self.pick_folder();
                    }
                    let hint = "Makes images of a vortex with known displacements";
                    if c[2].add_sized(size, Button::new("Try an example")).on_hover_text(hint).clicked() {
                        self.session.open_example();
                    }
                });
            });
        });
    }
}

impl eframe::App for App {
    fn ui(&mut self, ui: &mut Ui, _frame: &mut eframe::Frame) {
        self.show(ui);
    }
}

#[cfg(test)]
mod tests {
    use eframe::egui::{accesskit::Role, pos2, Pos2, Theme};
    use egui_kittest::{kittest::Queryable, Harness};
    use pivrust::piv::Pass;
    use pivrust::Status;

    use super::*;
    use crate::session::tests::{folder, images, settle};

    type Window = Harness<'static, Option<App>>;

    fn window(theme: Theme) -> Window {
        window_of(theme, vec2(1360.0, 860.0))
    }

    fn window_of(theme: Theme, size: egui::Vec2) -> Window {
        let mut window = Harness::builder().with_size(size).with_theme(theme).wgpu().build_ui_state(
            |ui, app: &mut Option<App>| {
                let ctx = ui.ctx().clone();
                app.get_or_insert_with(|| App::new(&ctx)).show(ui);
            },
            None,
        );
        window.run_ok();
        window
    }

    fn app(window: &mut Window) -> &mut App {
        window.state_mut().as_mut().unwrap()
    }

    /// Draw until the work in the background is done and shown.
    fn wait(window: &mut Window) {
        for _ in 0..3 {
            window.run_steps(3);
            settle(&mut app(window).session);
        }
        window.run_steps(3);
    }

    fn press(window: &mut Window, name: &str) {
        window.get_by_label_contains(name).click();
        wait(window);
    }

    fn opened(name: &str) -> Window {
        let mut window = window(Theme::Light);
        app(&mut window).session.open(vec![images(name)]);
        wait(&mut window);
        window
    }

    /// Where a pixel of the image is on screen.
    fn at(window: &mut Window, p: (f64, f64)) -> Pos2 {
        app(window).view.on_screen(p)
    }

    fn drag(window: &mut Window, from: (f64, f64), to: (f64, f64)) {
        let (from, to) = (at(window, from), at(window, to));
        window.hover_at(from);
        window.run_steps(2);
        window.drag_at(from);
        window.run_steps(2);
        window.hover_at(from.lerp(to, 0.5));
        window.run_steps(2);
        window.hover_at(to);
        window.run_steps(2);
        window.drop_at(to);
        window.run_steps(2);
    }

    fn click(window: &mut Window, p: (f64, f64)) {
        let p = at(window, p);
        window.hover_at(p);
        window.run_steps(2);
        window.drag_at(p);
        window.drop_at(p);
        // two clicks close together would count as a double click
        window.run_steps(30);
    }

    #[test]
    fn from_the_first_window_to_the_vectors_with_three_clicks() {
        let mut window = window(Theme::Light);
        press(&mut window, "Try an example");
        assert_eq!(app(&mut window).session.pair_count(), 3);
        press(&mut window, "Suggest settings");
        press(&mut window, "Analyse pair");
        let shown = app(&mut window).results.shown().unwrap();
        assert!(
            shown.typical > 2.0 && shown.field.valid_share() > 0.95,
            "{} {}",
            shown.typical,
            shown.field.valid_share()
        );
        assert!(window.query_by_label("Measured").is_some(), "the numbers are shown");
    }

    #[test]
    fn a_region_a_mask_and_a_scale_are_drawn_with_the_mouse() {
        let mut window = opened("draw");
        app(&mut window).view.choose(Tool::Region);
        drag(&mut window, (16.0, 8.0), (112.0, 88.0));
        let roi = app(&mut window).session.config.piv.roi.expect("a region was drawn");
        assert!(roi.x.abs_diff(16) < 2 && roi.width.abs_diff(96) < 3, "{roi:?}");
        assert_eq!(app(&mut window).view.tool, Tool::Move, "one region is enough");

        app(&mut window).view.choose(Tool::Mask);
        for p in [(20.0, 20.0), (60.0, 20.0), (60.0, 60.0)] {
            click(&mut window, p);
        }
        window.key_press(Key::Enter);
        window.run_steps(3);
        assert_eq!(app(&mut window).session.config.mask.polygons.iter().map(Vec::len).collect::<Vec<_>>(), [3]);

        app(&mut window).view.choose(Tool::Scale);
        drag(&mut window, (10.0, 40.0), (110.0, 40.0));
        let [a, b] = app(&mut window).view.scale_line.unwrap();
        assert!((b.0 - a.0 - 100.0).abs() < 1.5);
    }

    #[test]
    fn a_vector_is_thrown_out_with_a_click() {
        let mut window = opened("throw");
        press(&mut window, "Analyse pair");
        app(&mut window).view.choose(Tool::Reject);
        let (k, p) = {
            let field = &app(&mut window).results.shown().unwrap().pixels;
            (field.index(2, 1), (field.x[2], field.y[1]))
        };
        click(&mut window, p);
        let shown = app(&mut window).results.shown().unwrap();
        assert_eq!(shown.pixels.status[k], Status::Rejected);
        assert_eq!(shown.describe(k), "rejected: taken out by hand");
        assert!(
            window.query_by_label_contains("taken out by hand").is_some(),
            "the numbers say why vectors are missing"
        );
    }

    #[test]
    fn windows_can_be_flat() {
        let mut window = opened("flat");
        press(&mut window, "Width and height apart");
        window.run_steps(3);
        let height = |window: &mut Window| window.query_all_by_label("Height of the windows, pass 1").count();
        assert_eq!(height(&mut window), 1);
        app(&mut window).session.config.piv.passes = vec![Pass::new((64, 16), (16, 8))];
        press(&mut window, "Analyse pair");
        let shown = app(&mut window).results.shown().unwrap();
        assert!(shown.pixels.rows() > shown.pixels.columns() && shown.field.valid_share() > 0.9);
        // back to one number, that of the smaller side
        press(&mut window, "Width and height apart");
        window.run_steps(3);
        assert_eq!(app(&mut window).session.config.piv.passes, [Pass::new(16, 8)]);
        assert_eq!(height(&mut window), 0);
    }

    #[test]
    fn keys_step_through_pairs_and_images() {
        let mut window = opened("keys");
        click(&mut window, (30.0, 30.0));
        window.key_press(Key::ArrowRight);
        window.key_press(Key::Space);
        wait(&mut window);
        let session = &app(&mut window).session;
        assert_eq!((session.current, session.second), (1, true));
        window.key_press_modifiers(Modifiers::COMMAND, Key::Enter);
        wait(&mut window);
        assert_eq!(app(&mut window).session.result_count(), 1);
    }

    #[test]
    fn existing_files_are_replaced_only_after_a_question() {
        let mut window = opened("ask");
        press(&mut window, "Analyse all");
        let target = folder("asked");
        for _ in 0..2 {
            let app = app(&mut window);
            app.results.save_in(target.clone(), &mut app.session, false);
            wait(&mut window);
        }
        assert!(target.join("0002_p1_a.csv").exists());
        std::fs::write(target.join("mean.csv"), "mine").unwrap();
        press(&mut window, "Keep them");
        assert_eq!(std::fs::read_to_string(target.join("mean.csv")).unwrap(), "mine");
        let state = app(&mut window);
        state.results.save_in(target.clone(), &mut state.session, false);
        wait(&mut window);
        press(&mut window, "Replace them");
        assert_ne!(std::fs::read_to_string(target.join("mean.csv")).unwrap(), "mine");
    }

    #[test]
    fn every_tool_can_be_reached_in_the_smallest_window() {
        let mut window = window_of(Theme::Light, crate::SMALLEST.into());
        press(&mut window, "Try an example");
        press(&mut window, "Analyse all");
        let results = window.get_by_label("Display").rect().left();
        for (tool, _, name, _) in Tool::ALL {
            let button = window.get_by(|n| n.role() == Role::Button && n.label().is_some_and(|l| l.ends_with(name)));
            assert!(button.rect().right() < results, "{name} lies under the results");
            button.click();
            window.run_steps(3);
            assert!(app(&mut window).view.tool == tool, "{name} cannot be chosen");
        }
    }

    #[test]
    fn mistakes_are_shown_in_the_window() {
        let mut window = opened("mistake");
        app(&mut window).session.config.piv.passes[0].window = 500.into();
        press(&mut window, "Analyse pair");
        let message = app(&mut window).session.message.clone().unwrap();
        assert!(message.error);
        assert!(window.query_by_label_contains(&message.text).is_some());
        assert!(window.query_all_by_role(Role::Button).count() > 8);
    }

    /// Pictures for looking at: `cargo test -p pivrust-app -- --ignored pictures`.
    #[test]
    #[ignore = "writes pictures of the window into the target folder"]
    fn pictures() {
        let place = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../target/pictures");
        std::fs::create_dir_all(&place).unwrap();
        for (theme, name) in [(Theme::Light, "light"), (Theme::Dark, "dark")] {
            let mut window = window(theme);
            let take = |window: &mut Window, what: &str| {
                window.run_steps(3);
                window.render().unwrap().save(place.join(format!("{name}-{what}.png"))).unwrap();
            };
            take(&mut window, "welcome");
            press(&mut window, "Try an example");
            take(&mut window, "images");
            press(&mut window, "Analyse all");
            app(&mut window).view.profile_line = Some([(80.0, 256.0), (430.0, 256.0)]);
            app(&mut window).results.quantity = pivrust::derive::Quantity::Vorticity;
            window.run_steps(5);
            let over = at(&mut window, (300.0, 200.0));
            window.hover_at(pos2(over.x, over.y));
            window.run_steps(5);
            take(&mut window, "results");
            app(&mut window).view.show_map = false;
            for section in ["Prepare images", "Region and mask", "Check vectors", "Units"] {
                window.get_by_label(section).click();
                window.run_steps(5);
            }
            app(&mut window).session.config.mask.polygons = vec![vec![(60.0, 60.0), (160.0, 80.0), (90.0, 170.0)]];
            wait(&mut window);
            take(&mut window, "sections");
            for section in ["Images", "Prepare images", "Region and mask", "Display", "Numbers"] {
                window.get_by_label(section).click();
                window.run_steps(5);
            }
            window.get_by_label("More").click();
            app(&mut window).view.scale_line = Some([(80.0, 400.0), (280.0, 400.0)]);
            app(&mut window).session.config.calibration.length_per_px = 0.05;
            app(&mut window).session.config.calibration.length_unit = "mm".into();
            window.run_steps(20);
            take(&mut window, "more");
        }
    }
}
