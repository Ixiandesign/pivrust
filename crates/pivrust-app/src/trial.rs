//! A trial run without a user, to check an installed program: `PIVRUST_TRIAL=picture.png pivrust-app` analyses the
//! example, saves a picture of the window and quits.

use std::path::PathBuf;

use eframe::egui::{Ui, ViewportCommand};

use crate::app::App;

pub struct Trial {
    app: App,
    picture: PathBuf,
    frames: usize,
}

impl Trial {
    pub fn new(app: App, picture: PathBuf) -> Self {
        Self { app, picture, frames: 0 }
    }
}

impl eframe::App for Trial {
    fn ui(&mut self, ui: &mut Ui, _frame: &mut eframe::Frame) {
        self.app.show(ui);
        ui.ctx().request_repaint();
        let session = &mut self.app.session;
        if session.busy() {
            return;
        }
        if !session.has_images() {
            return session.open_example();
        }
        if session.result_count() == 0 {
            return session.analyze_all();
        }
        // the image is loaded in the background, and panels need a few frames to find their size
        self.frames += 1;
        if self.frames == 20 {
            let (picture, ctx) = (self.picture.clone(), ui.ctx().clone());
            ui.ctx().request_screenshot(move |taken| {
                let [width, height] = taken.resolution();
                let kind = image::ExtendedColorType::Rgba8;
                let saved = image::save_buffer(&picture, taken.as_raw(), width as u32, height as u32, kind);
                if let Err(error) = saved {
                    eprintln!("{}: {error}", picture.display());
                    std::process::exit(1);
                }
                ctx.send_viewport_cmd(ViewportCommand::Close);
            });
        }
    }
}
