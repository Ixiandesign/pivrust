//! The panel on the left: the recipe, in the order in which it is applied.

use eframe::egui::{
    collapsing_header::{paint_default_icon, CollapsingState},
    emath::Numeric,
    vec2, Align, Button, ComboBox, DragValue, Label, Layout, Response, RichText, ScrollArea, Sense, Ui,
};
use egui_phosphor::regular as icon;
use pivrust::batch::Pairing;
use pivrust::calibration::Calibration;
use pivrust::config::{Method, Smoothing};
use pivrust::piv::{Correlation, Interpolation, Pass, PhaseFilter, Settings, SubPixel, Weighting};
use pivrust::preprocess::{Background, Step};
use pivrust::validate::Limits;
use pivrust::{wofv, Roi, Size};

use crate::session::Session;
use crate::view::{Tool, View};

/// A part of the panel that folds. When folded, `summary` still tells what is set.
pub fn section(ui: &mut Ui, title: &str, summary: &str, open: bool, add: impl FnOnce(&mut Ui)) {
    let id = ui.make_persistent_id(title);
    let mut state = CollapsingState::load_with_default_open(ui.ctx(), id, open);
    let header = ui.horizontal(|ui| {
        ui.set_min_height(26.0);
        state.show_toggle_button(ui, paint_default_icon);
        let name = ui.add(Label::new(RichText::new(title).strong().size(14.5)).selectable(false).sense(Sense::click()));
        ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
            ui.add(Label::new(RichText::new(summary).weak()).truncate().selectable(false));
        });
        name.clicked()
    });
    if header.inner {
        state.toggle(ui);
    }
    state.show_body_unindented(ui, |ui| {
        add(ui);
        ui.add_space(6.0);
    });
    state.store(ui.ctx());
    ui.separator();
}

/// A setting: its name on the left, the control on the right.
pub fn row(ui: &mut Ui, name: &str, hint: &str, add: impl FnOnce(&mut Ui)) {
    ui.horizontal(|ui| {
        ui.allocate_ui_with_layout(vec2(118.0, 24.0), Layout::left_to_right(Align::Center), |ui| {
            ui.set_min_width(118.0);
            ui.add(Label::new(name).truncate()).on_hover_text(hint);
        });
        add(ui);
    });
}

/// Give a control the name that a screen reader says. What stands beside it is invisible to one.
pub fn named(response: Response, name: &str) -> Response {
    response.ctx.accesskit_node_builder(response.id, |node| node.set_label(name));
    response
}

/// One of several choices, each with an explanation.
pub fn choose<T: PartialEq + Clone>(ui: &mut Ui, name: &str, value: &mut T, options: &[(T, &str, &str)]) {
    let current = options.iter().find(|(v, ..)| v == value).map_or("", |(_, name, _)| *name);
    let combo = ComboBox::from_id_salt(name).selected_text(current).width(150.0).show_ui(ui, |ui| {
        for (option, name, hint) in options {
            ui.selectable_value(value, option.clone(), *name).on_hover_text(*hint);
        }
    });
    named(combo.response, name);
}

/// Lowest and highest value, change per point of dragging, and unit.
struct Range(f64, f64, f64, &'static str);

/// A setting that can be off.
fn optional<T: Numeric>(ui: &mut Ui, name: &str, hint: &str, value: &mut Option<T>, start: T, range: Range) {
    ui.horizontal(|ui| {
        ui.allocate_ui_with_layout(vec2(158.0, 24.0), Layout::left_to_right(Align::Center), |ui| {
            ui.set_min_width(158.0);
            let mut on = value.is_some();
            if ui.checkbox(&mut on, name).on_hover_text(hint).changed() {
                *value = on.then_some(start);
            }
        });
        if let Some(value) = value {
            let Range(low, high, speed, suffix) = range;
            let drag = DragValue::new(value).range(T::from_f64(low)..=T::from_f64(high)).speed(speed);
            named(ui.add(drag.max_decimals(3).suffix(suffix)), name);
        }
    });
}

pub fn show(ui: &mut Ui, session: &mut Session, view: &mut View) {
    ScrollArea::vertical().auto_shrink(false).show(ui, |ui| {
        // room for the scroll bar
        ui.set_width(ui.available_width() - 8.0);
        images(ui, session);
        prepare(ui, session, view);
        area(ui, session, view);
        analysis(ui, session);
        checks(ui, session);
        repair(ui, session);
        calibration(ui, session, view);
    });
}

fn images(ui: &mut Ui, session: &mut Session) {
    let summary = match (session.image_count(), session.pair_count()) {
        (0, _) => "none open".to_string(),
        (n, 1) => format!("{n} images, 1 pair"),
        (n, pairs) => format!("{n} images, {pairs} pairs"),
    };
    section(ui, "Images", &summary, true, |ui| {
        row(ui, "Compare", "Which images belong together", |ui| {
            let mut skip = match session.config.pairing {
                Pairing::Skip(n) => n.max(1),
                _ => 2,
            };
            let options = [
                (Pairing::Pairs, "1–2, 3–4", "Double exposures: every image belongs to one pair"),
                (Pairing::Successive, "1–2, 2–3", "A film: each image with the next one"),
                (Pairing::Reference, "1–2, 1–3", "Every image against the first"),
                (Pairing::Skip(skip), "1–(1+n), 2–(2+n)", "A film of a slow flow: skip images in between"),
            ];
            choose(ui, "Compare", &mut session.config.pairing, &options);
            if let Pairing::Skip(n) = &mut session.config.pairing {
                if ui.add(DragValue::new(&mut skip).range(1..=1000).prefix("n = ")).changed() {
                    *n = skip;
                }
            }
        });
    });
}

const BACKGROUNDS: [(Option<Background>, &str, &str); 4] = [
    (None, "Keep", "Do not subtract anything"),
    (Some(Background::Minimum), "Subtract minimum", "The darkest value of the series at each pixel; for steady light"),
    (Some(Background::Mean), "Subtract mean", "The mean of the series at each pixel"),
    (Some(Background::Median), "Subtract median", "The median of the series at each pixel; withstands flicker"),
];

fn steps() -> [(Step, &'static str); 9] {
    [
        (Step::Clahe { tile: 64, clip: 0.02 }, "Even out contrast (CLAHE)"),
        (Step::HighPass { sigma: 5.0 }, "Remove uneven light"),
        (Step::Cap { deviations: 2.0 }, "Cap bright particles"),
        (Step::Wiener { size: 3 }, "Reduce noise (Wiener)"),
        (Step::Blur { sigma: 0.6 }, "Blur"),
        (Step::Median { size: 3 }, "Remove bad pixels (median)"),
        (Step::Stretch { low: 0.01, high: 0.99 }, "Stretch brightness"),
        (Step::Normalize { size: 15 }, "Normalise locally"),
        (Step::Invert, "Swap dark and bright"),
    ]
}

fn step_name(step: &Step) -> &'static str {
    let same = |other: &Step| std::mem::discriminant(other) == std::mem::discriminant(step);
    steps().into_iter().find(|(s, _)| same(s)).map_or("Step", |(_, name)| name)
}

fn prepare(ui: &mut Ui, session: &mut Session, view: &mut View) {
    let count = session.config.preprocess.len()
        + usize::from(session.config.background.is_some())
        + usize::from(session.config.rectify.is_some());
    let summary = match count {
        0 => "as recorded".to_string(),
        1 => "1 step".into(),
        n => format!("{n} steps"),
    };
    section(ui, "Prepare images", &summary, false, |ui| {
        row(ui, "Background", "Removes whatever does not move during the whole series", |ui| {
            choose(ui, "Background", &mut session.config.background, &BACKGROUNDS);
        });
        let list = &mut session.config.preprocess;
        let (mut remove, mut raise) = (None, None);
        for (k, step) in list.iter_mut().enumerate() {
            ui.push_id(k, |ui| {
                ui.horizontal(|ui| {
                    ui.label(format!("{}. {}", k + 1, step_name(step)));
                    ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                        if ui.small_button(icon::X).on_hover_text("Remove this step").clicked() {
                            remove = Some(k);
                        }
                        let up = ui.add_enabled(k > 0, Button::new(icon::ARROW_UP).small());
                        if up.on_hover_text("Do this step earlier").clicked() {
                            raise = Some(k);
                        }
                    });
                });
                ui.horizontal(|ui| {
                    ui.add_space(16.0);
                    step_settings(ui, step);
                });
            });
        }
        if let Some(k) = raise {
            list.swap(k, k - 1);
        }
        if let Some(k) = remove {
            list.remove(k);
        }
        ui.menu_button(format!("{}  Add a step", icon::PLUS), |ui| {
            for (step, name) in steps() {
                if ui.button(name).clicked() {
                    list.push(step);
                    ui.close();
                }
            }
        });
        ui.add_space(4.0);
        if session.config.rectify.is_some() {
            ui.horizontal(|ui| {
                ui.label("The view is straightened.");
                if ui.button("Undo").clicked() {
                    session.config.rectify = None;
                }
            });
        } else if ui
            .add_enabled(session.has_images(), Button::new(format!("{}  Straighten a tilted view", icon::CROP)))
            .on_hover_text("Click the four corners of something rectangular in the image")
            .clicked()
        {
            view.choose(Tool::Corners);
        }
        ui.checkbox(&mut session.prepared, "Show images as the analysis sees them");
    });
}

fn step_settings(ui: &mut Ui, step: &mut Step) {
    match step {
        Step::Clahe { tile, clip } => {
            ui.add(DragValue::new(tile).range(8..=512).prefix("tile ").suffix(" px"));
            ui.add(DragValue::new(clip).range(0.001..=1.0).speed(0.001).max_decimals(3).prefix("limit "));
        }
        Step::HighPass { sigma } => {
            ui.add(DragValue::new(sigma).range(0.5..=100.0).speed(0.1).prefix("larger than ").suffix(" px"));
        }
        Step::Cap { deviations } => {
            ui.add(DragValue::new(deviations).range(0.1..=10.0).speed(0.05).prefix("at ").suffix(" deviations"));
        }
        Step::Blur { sigma } => {
            ui.add(DragValue::new(sigma).range(0.1..=10.0).speed(0.02).prefix("sigma ").suffix(" px"));
        }
        Step::Wiener { size } | Step::Median { size } | Step::Normalize { size } => {
            if ui.add(DragValue::new(size).range(3..=199).speed(0.2).prefix("over ").suffix(" px")).changed() {
                *size |= 1;
            }
        }
        Step::Stretch { low, high } => {
            ui.add(DragValue::new(low).range(0.0..=0.49).speed(0.002).max_decimals(3).prefix("from "));
            ui.add(DragValue::new(high).range(0.51..=1.0).speed(0.002).max_decimals(3).prefix("to "));
        }
        _ => {}
    }
}

fn area(ui: &mut Ui, session: &mut Session, view: &mut View) {
    let mask = &session.config.mask;
    let masks = mask.polygons.len() + usize::from(mask.image.is_some());
    let summary = match (session.config.piv.roi, masks) {
        (None, 0) => "whole image".to_string(),
        (Some(r), 0) => format!("{} × {} px", r.width, r.height),
        (None, n) => format!("{n} masked"),
        (Some(r), n) => format!("{} × {} px, {n} masked", r.width, r.height),
    };
    let ready = session.has_images();
    section(ui, "Region and mask", &summary, false, |ui| {
        let roi = &mut session.config.piv.roi;
        ui.horizontal(|ui| {
            let draw = Button::new(format!("{}  Draw region", icon::SELECTION));
            if ui.add_enabled(ready, draw).on_hover_text("Analyse only a part of the image").clicked() {
                view.choose(Tool::Region);
            }
            if roi.is_some() && ui.button("Whole image").clicked() {
                *roi = None;
            }
        });
        if let Some(Roi { x, y, width, height }) = roi {
            ui.horizontal(|ui| {
                ui.add(DragValue::new(x).prefix("x "));
                ui.add(DragValue::new(y).prefix("y "));
                ui.add(DragValue::new(width).range(16..=100_000).prefix("w "));
                ui.add(DragValue::new(height).range(16..=100_000).prefix("h "));
            });
        }
        let mask = &mut session.config.mask;
        ui.horizontal(|ui| {
            let draw = Button::new(format!("{}  Draw mask", icon::POLYGON));
            if ui.add_enabled(ready, draw).on_hover_text("Leave out walls, bodies and reflections").clicked() {
                view.choose(Tool::Mask);
            }
            if ui.button("Mask image…").on_hover_text("An image in which bright pixels are left out").clicked() {
                let kinds = ["png", "tif", "tiff", "bmp"];
                mask.image = rfd::FileDialog::new().add_filter("Images", &kinds).pick_file().or(mask.image.take());
            }
        });
        let mut remove = None;
        for (k, polygon) in mask.polygons.iter().enumerate() {
            ui.horizontal(|ui| {
                ui.label(format!("Mask {} with {} corners", k + 1, polygon.len()));
                if ui.small_button(icon::X).on_hover_text("Remove this mask").clicked() {
                    remove = Some(k);
                }
            });
        }
        if let Some(k) = remove {
            mask.polygons.remove(k);
        }
        if let Some(name) = mask.image.as_ref().and_then(|p| p.file_name()).map(|n| n.to_string_lossy().into_owned()) {
            ui.horizontal(|ui| {
                ui.label(name);
                if ui.small_button(icon::X).on_hover_text("Remove the mask image").clicked() {
                    mask.image = None;
                }
            });
        }
    });
}

/// A control for a size: one number, or two if width and height are set `apart`. Returns whether it changed.
fn extent(ui: &mut Ui, size: &mut Size, least: usize, speed: f64, apart: bool, pass: usize, what: &str) -> bool {
    let noun = what.split([',', ';']).next().unwrap_or(what);
    let control = |ui: &mut Ui, value: &mut usize, side: &str, suffix: &str| {
        let drag = ui.add(DragValue::new(value).range(least..=512).speed(speed).suffix(suffix));
        let name = format!("{side} of the {noun}, pass {}", pass + 1);
        named(drag.on_hover_text(format!("{side} of the {what}")), &name).changed()
    };
    if apart {
        // two numbers have to fit where otherwise one stands
        ui.spacing_mut().item_spacing.x = 3.0;
        ui.spacing_mut().interact_size.x = 34.0;
        let width = control(ui, &mut size.width, "Width", "");
        ui.weak("×");
        control(ui, &mut size.height, "Height", "") || width
    } else {
        let changed = control(ui, &mut size.width, "Side", " px");
        size.height = size.width;
        changed
    }
}

const METHODS: [(Method, &str, &str); 3] = [
    (Method::Correlation, "Correlation", "Cross-correlation of each pair; right for most recordings"),
    (Method::Ensemble, "Ensemble", "One field for all pairs of a steady flow with few particles, as in micro-PIV"),
    (Method::OpticalFlow, "Optical flow", "A vector at every pixel; needs clean images and small displacements"),
];

fn analysis(ui: &mut Ui, session: &mut Session) {
    let last = session.config.piv.passes.last().map_or(Size::from(0), |p| p.window);
    let summary = match session.config.method {
        Method::Correlation => format!("{last} px windows"),
        Method::Ensemble => format!("ensemble, {last} px windows"),
        Method::OpticalFlow => "optical flow".into(),
    };
    section(ui, "Analysis", &summary, true, |ui| {
        row(ui, "Method", "How vectors are found", |ui| choose(ui, "Method", &mut session.config.method, &METHODS));
        if session.config.method == Method::OpticalFlow {
            return flow(ui, &mut session.config.flow);
        }
        ui.horizontal(|ui| {
            let ready = session.has_images() && !session.busy();
            let button = Button::new(format!("{}  Suggest settings", icon::MAGIC_WAND));
            let hint = "Measures particles and displacements in the current pair and chooses windows to match";
            if ui.add_enabled(ready, button).on_hover_text(hint).clicked() {
                session.suggest();
            }
            ui.menu_button("Presets", |ui| {
                let presets = [
                    ("Quick look", Settings::fast()),
                    ("Standard", Settings::default()),
                    ("Most accurate", Settings::accurate()),
                ];
                for (name, preset) in presets {
                    if ui.button(name).clicked() {
                        // region and checks belong to the recording, not to the preset
                        let old = &session.config.piv;
                        session.config.piv = Settings { roi: old.roi, checks: old.checks, ..preset };
                        session.notes.clear();
                        ui.close();
                    }
                }
            });
        });
        for note in &session.notes {
            ui.label(RichText::new(note).small().weak());
        }
        passes(ui, &mut session.config.piv);
        ui.collapsing("More", |ui| more(ui, &mut session.config.piv));
    });
}

fn passes(ui: &mut Ui, piv: &mut Settings) {
    let mut remove = None;
    let count = piv.passes.len();
    let id = ui.make_persistent_id("apart");
    let square = |pass: &Pass| pass.window.is_square() && pass.step.is_square();
    let mut apart = ui.data(|data| data.get_temp(id).unwrap_or(false)) || !piv.passes.iter().all(square);
    for (k, pass) in piv.passes.iter_mut().enumerate() {
        ui.push_id(("pass", k), |ui| {
            row(ui, &format!("Pass {}", k + 1), "Windows of this size, this far apart", |ui| {
                let old = pass.window;
                let hint = "windows, an even number";
                if extent(ui, &mut pass.window, 8, 0.5, apart, k, hint) {
                    pass.window = pass.window.map(|side| side / 2 * 2);
                    let step = |window: usize, before: usize, step: usize| {
                        let share = step as f64 / window.max(1) as f64;
                        if window == before || (0.05..=1.0).contains(&share) {
                            step
                        } else {
                            window / 2
                        }
                    };
                    pass.step.width = step(pass.window.width, old.width, pass.step.width);
                    pass.step.height = step(pass.window.height, old.height, pass.step.height);
                }
                ui.weak("every");
                extent(ui, &mut pass.step, 1, 0.25, apart, k, "steps; half the window is a 50 % overlap");
                if count > 1 && ui.small_button(icon::X).on_hover_text("Remove this pass").clicked() {
                    remove = Some(k);
                }
            });
        });
    }
    if let Some(k) = remove {
        piv.passes.remove(k);
    }
    ui.horizontal(|ui| {
        if ui.button(format!("{}  Add a pass", icon::PLUS)).clicked() {
            let window = piv.passes.last().map_or(64.into(), |p| p.window.map(|side| (side / 4 * 2).max(8)));
            piv.passes.push(Pass::new(window, window.map(|side| side / 2)));
        }
        let hint = "Long, flat windows suit a flow that changes quickly in one direction only, as near a wall";
        if ui.checkbox(&mut apart, "Separate width and height").on_hover_text(hint).changed() && !apart {
            for pass in &mut piv.passes {
                let smaller = |size: Size| size.width.min(size.height).into();
                *pass = Pass { window: smaller(pass.window), step: smaller(pass.step) };
            }
        }
        ui.data_mut(|data| data.insert_temp(id, apart));
    });
    row(ui, "Repeat last pass", "Each repetition deforms the windows with the latest result", |ui| {
        named(
            ui.add(DragValue::new(&mut piv.refinements).range(0..=10).speed(0.05).suffix(" times")),
            "Repeat last pass",
        );
    });
}

const CORRELATIONS: [(Correlation, &str, &str); 2] = [
    (Correlation::Circular, "Circular", "Fast and robust; its bias disappears over the passes"),
    (Correlation::Linear, "Zero-padded", "Treats all displacements equally; about four times the work"),
];
const WEIGHTINGS: [(Weighting, &str, &str); 2] = [
    (Weighting::Uniform, "Uniform", "Least scatter"),
    (Weighting::Gaussian, "Gaussian", "Resolves smaller structures, with more scatter"),
];
const PEAKS: [(SubPixel, &str, &str); 4] = [
    (SubPixel::Gauss, "Gaussian, 3 points", "The usual choice"),
    (SubPixel::Gauss2d, "Gaussian, 9 points", "For stretched or slanted peaks"),
    (SubPixel::Parabola, "Parabola", "Biased towards whole pixels; for comparisons"),
    (SubPixel::Centroid, "Centre of mass", "Biased towards whole pixels; for comparisons"),
];
const KERNELS: [(Interpolation, &str, &str); 4] = [
    (Interpolation::Sinc, "Sinc, 8 × 8", "Smallest error"),
    (Interpolation::Cubic, "Cubic B-spline", "Slightly faster"),
    (Interpolation::Linear, "Linear", "Fastest, with the largest error"),
    (Interpolation::None, "No deformation", "Windows move by whole pixels only"),
];

fn more(ui: &mut Ui, piv: &mut Settings) {
    row(ui, "Correlation", "How windows are correlated", |ui| {
        choose(ui, "Correlation", &mut piv.correlation, &CORRELATIONS);
    });
    row(ui, "Window weight", "How much each pixel of a window counts", |ui| {
        choose(ui, "Window weight", &mut piv.weighting, &WEIGHTINGS);
    });
    row(ui, "Peak fit", "Finds the peak between whole pixels", |ui| {
        choose(ui, "Peak fit", &mut piv.subpixel, &PEAKS);
    });
    row(ui, "Interpolation", "Finds the brightness between pixels when windows are deformed", |ui| {
        choose(ui, "Interpolation", &mut piv.interpolation, &KERNELS);
    });
    let mut diameter = match piv.phase_filter {
        PhaseFilter::Robust { diameter } => Some(diameter),
        _ => None,
    };
    let hint = "Robust phase correlation, for reflections and uneven light. Give the particle image diameter.";
    optional(ui, "Phase filter", hint, &mut diameter, 2.5, Range(0.5, 20.0, 0.05, " px"));
    piv.phase_filter = diameter.map_or(PhaseFilter::Off, |diameter| PhaseFilter::Robust { diameter });
    let hint = "Largest displacement per axis that the first pass looks for. Half the window if off.";
    optional(ui, "Limit the search", hint, &mut piv.max_displacement, 16, Range(1.0, 256.0, 0.25, " px"));
    let hint = "Multiplies the correlation by that of four shifted windows. Fewer outliers, five times the work.";
    ui.checkbox(&mut piv.repeated_correlation, "Repeated correlation").on_hover_text(hint);
    let hint = "Skips the correlation peak of dirt and reflections that do not move. Do not use it for flows that are nearly at rest.";
    ui.checkbox(&mut piv.ignore_stationary, "Ignore stationary objects").on_hover_text(hint);
    let hint = "Standard uncertainty of each vector from the correlation statistics";
    ui.checkbox(&mut piv.uncertainty, "Estimate uncertainty").on_hover_text(hint);
    row(ui, "Masked up to", "Windows with this share of masked pixels or more stay empty", |ui| {
        let mut percent = piv.max_masked * 100.0;
        if ui.add(DragValue::new(&mut percent).range(1.0..=100.0).suffix(" %").max_decimals(0)).changed() {
            piv.max_masked = percent / 100.0;
        }
    });
}

fn flow(ui: &mut Ui, flow: &mut wofv::Settings) {
    row(ui, "Smoothness", "10 more is ten times the weight on a smooth flow", |ui| {
        named(ui.add(DragValue::new(&mut flow.smoothness).range(0.0..=100.0).speed(0.2)), "Smoothness");
    });
    row(ui, "Patches", "Solved one by one and blended", |ui| {
        let sizes = [64, 128, 256].map(|n| (n, format!("{n} px")));
        let options: Vec<(usize, &str, &str)> = sizes.iter().map(|(n, name)| (*n, name.as_str(), "")).collect();
        choose(ui, "Patches", &mut flow.patch, &options);
    });
    row(ui, "Vector every", "Distance between the vectors that are kept", |ui| {
        named(ui.add(DragValue::new(&mut flow.step).range(1..=64).speed(0.1).suffix(" px")), "Vector every");
    });
    let hint = "Let the solution continue under the mask, which steadies it beside walls";
    ui.checkbox(&mut flow.fill, "Continue under masks").on_hover_text(hint);
}

fn checks(ui: &mut Ui, session: &mut Session) {
    let checks = &mut session.config.piv.checks;
    let on = [checks.median_threshold.is_some(), checks.deviation.is_some(), checks.limits.is_some()];
    let count = on.iter().filter(|c| **c).count()
        + usize::from(checks.min_correlation.is_some())
        + usize::from(checks.min_peak_ratio.is_some());
    let summary = match count {
        0 => "none".to_string(),
        1 if on[0] => "median test".into(),
        1 => "1 check".into(),
        n => format!("{n} checks"),
    };
    section(ui, "Check vectors", &summary, false, |ui| {
        if session.config.method == Method::OpticalFlow {
            ui.weak("Median test, deviations and velocity limits also apply to optical flow.");
        }
        let hint = "Normalised median test: how many times the usual scatter a vector may differ from its neighbours. \
                    2 to 3 is usual.";
        optional(ui, "Median test", hint, &mut checks.median_threshold, 2.5, Range(0.1, 20.0, 0.02, ""));
        if checks.median_threshold.is_some() {
            row(ui, "    Always allowed", "Scatter that never counts as wrong", |ui| {
                let drag = DragValue::new(&mut checks.median_noise).range(0.0..=10.0).speed(0.005);
                named(ui.add(drag.max_decimals(3).suffix(" px")), "Always allowed");
            });
            row(ui, "    Neighbours", "Up to this many grid points away", |ui| {
                named(ui.add(DragValue::new(&mut checks.median_radius).range(1..=5).speed(0.05)), "Neighbours");
            });
        }
        let hint = "Most standard deviations from the mean of the field";
        optional(ui, "Deviation", hint, &mut checks.deviation, 7.0, Range(0.5, 50.0, 0.05, ""));
        let hint = "Lowest correlation coefficient, 0 to 1";
        optional(ui, "Correlation", hint, &mut checks.min_correlation, 0.3, Range(0.0, 1.0, 0.005, ""));
        let hint = "Lowest ratio of the highest to the second correlation peak";
        optional(ui, "Peak ratio", hint, &mut checks.min_peak_ratio, 1.2, Range(1.0, 20.0, 0.01, ""));
        let mut on = checks.limits.is_some();
        let hint = "Allowed range of u and v in px, shown as a box in the plot of v over u";
        if ui.checkbox(&mut on, "Velocity limits").on_hover_text(hint).changed() {
            checks.limits = on.then_some(Limits { u: [-20.0, 20.0], v: [-20.0, 20.0] });
        }
        if let Some(limits) = &mut checks.limits {
            for (name, [low, high]) in [("    u", &mut limits.u), ("    v", &mut limits.v)] {
                row(ui, name, "Displacement between the images of a pair", |ui| {
                    ui.add(DragValue::new(low).speed(0.1).max_decimals(2));
                    ui.weak("to");
                    ui.add(DragValue::new(high).speed(0.1).max_decimals(2).suffix(" px"));
                });
            }
        }
    });
}

fn repair(ui: &mut Ui, session: &mut Session) {
    let repair = &mut session.config.repair;
    let summary = match (repair.fill_gaps, repair.smoothing) {
        (false, None) => "leave as measured",
        (true, None) => "fill gaps",
        (false, _) => "smooth",
        (true, _) => "fill gaps, smooth",
    };
    section(ui, "Repair vectors", summary, false, |ui| {
        let hint = "Rejected vectors are filled in from their neighbours and marked as replaced";
        ui.checkbox(&mut repair.fill_gaps, "Fill gaps").on_hover_text(hint);
        row(ui, "Smoothing", "Reduces scatter, and fine structures with it", |ui| {
            let mut kind = match repair.smoothing {
                None => 0,
                Some(Smoothing::Automatic) => 1,
                Some(Smoothing::Strength(_)) => 2,
            };
            let before = kind;
            let options = [
                (0, "Off", "Keep what was measured"),
                (1, "Automatic", "As much as cross-validation finds best"),
                (2, "By hand", "1 removes scatter between neighbours, 100 leaves broad features only"),
            ];
            choose(ui, "Smoothing", &mut kind, &options);
            if kind != before {
                repair.smoothing = [None, Some(Smoothing::Automatic), Some(Smoothing::Strength(1.0))][kind];
            }
            if let Some(Smoothing::Strength(s)) = &mut repair.smoothing {
                ui.add(DragValue::new(s).range(0.0..=1000.0).speed(0.02));
            }
        });
    });
}

fn calibration(ui: &mut Ui, session: &mut Session, view: &mut View) {
    let c = &session.config.calibration;
    let summary = if *c == Calibration::default() {
        "px per pair".to_string()
    } else {
        format!("{}/{}", c.length_unit, c.time_unit)
    };
    let ready = session.has_images();
    section(ui, "Units", &summary, false, |ui| {
        ui.weak("Units can be changed at any time; nothing is analysed again.");
        let c = &mut session.config.calibration;
        let draw = Button::new(format!("{}  Draw scale", icon::RULER));
        if ui.add_enabled(ready, draw).on_hover_text("Drag along something of known length").clicked() {
            view.choose(Tool::Scale);
        }
        if let Some([a, b]) = view.scale_line {
            let px = (b.0 - a.0).hypot(b.1 - a.1);
            let mut length = px * c.length_per_px;
            row(ui, "Line is", "The true length of the line", |ui| {
                let drag = DragValue::new(&mut length).range(1e-9..=1e12).speed(px * c.length_per_px * 0.005);
                if ui.add(drag.max_decimals(6)).changed() && length > 0.0 {
                    c.length_per_px = length / px;
                    if c.length_unit == "px" {
                        c.length_unit = "mm".into();
                    }
                }
                ui.weak(format!("{} long ({px:.1} px)", c.length_unit));
            });
        }
        row(ui, "1 px is", "Size of a pixel in the flow", |ui| {
            let speed = c.length_per_px * 0.005;
            ui.add(DragValue::new(&mut c.length_per_px).range(1e-12..=1e12).speed(speed).max_decimals(8));
            ui.text_edit_singleline(&mut c.length_unit).on_hover_text("Unit of length, such as mm");
        });
        row(ui, "Interval", "Time between the two images of a pair", |ui| {
            let speed = c.interval * 0.005;
            ui.add(DragValue::new(&mut c.interval).range(1e-12..=1e12).speed(speed).max_decimals(8));
            ui.text_edit_singleline(&mut c.time_unit).on_hover_text("Unit of time, such as s");
        });
        row(ui, "Origin at", "The pixel where x and y are zero", |ui| {
            ui.add(DragValue::new(&mut c.origin.0).max_decimals(1).prefix("x "));
            ui.add(DragValue::new(&mut c.origin.1).max_decimals(1).prefix("y "));
        });
        row(ui, "Subtract", "A velocity that is subtracted, for example that of a moving frame", |ui| {
            ui.add(DragValue::new(&mut c.offset.0).speed(0.01).prefix("u "));
            ui.add(DragValue::new(&mut c.offset.1).speed(0.01).prefix("v "));
        });
        ui.checkbox(&mut c.y_up, "y points up").on_hover_text("In images y points down");
        if ui.button("Back to px").clicked() {
            *c = Calibration::default();
            view.scale_line = None;
        }
    });
}
