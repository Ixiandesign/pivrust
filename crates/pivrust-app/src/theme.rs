//! Colours and sizes, for a light and a dark room.

use eframe::egui::style::{Visuals, WidgetVisuals};
use eframe::egui::{Color32, Context, CornerRadius, FontFamily, FontId, Stroke, TextStyle, Theme, Vec2};

/// Fill of the one button that matters most. White text on it has a contrast of 5.2.
pub const PRIMARY: Color32 = Color32::from_rgb(0x1f, 0x6c, 0xc4);
/// Replaced and rejected vectors.
pub const REPLACED: Color32 = Color32::from_rgb(0xf4, 0x72, 0x30);
/// Arrows on a camera image.
pub const ON_IMAGE: Color32 = Color32::from_rgb(0xff, 0xd8, 0x4d);
/// Arrows on a colour map.
pub const ON_MAP: Color32 = Color32::from_rgb(0x19, 0x19, 0x19);
/// Drawings of the user: region, scale, profile, unfinished polygons.
pub const DRAWN: Color32 = Color32::from_rgb(0x33, 0x8c, 0xed);

/// Colours that differ between the themes.
pub struct Palette {
    pub ink: Color32,
    pub soft: Color32,
    pub canvas: Color32,
    pub mark: Color32,
    pub error: Color32,
    pub line: Color32,
}

pub fn palette(dark: bool) -> Palette {
    let grey = Color32::from_gray;
    if dark {
        Palette {
            ink: grey(0xef),
            soft: grey(0xa8),
            canvas: grey(0x0b),
            mark: Color32::from_rgb(0x33, 0x8c, 0xed),
            error: Color32::from_rgb(0xff, 0x8a, 0x7a),
            line: grey(0x38),
        }
    } else {
        Palette {
            ink: grey(0x19),
            soft: grey(0x5c),
            canvas: grey(0xe4),
            mark: Color32::from_rgb(0x25, 0x7d, 0xe0),
            error: Color32::from_rgb(0xb3, 0x26, 0x1e),
            line: grey(0xd6),
        }
    }
}

fn visuals(dark: bool) -> Visuals {
    let p = palette(dark);
    let grey = Color32::from_gray;
    let mut v = if dark { Visuals::dark() } else { Visuals::light() };
    v.panel_fill = if dark { grey(0x1c) } else { grey(0xf7) };
    v.window_fill = if dark { grey(0x24) } else { Color32::WHITE };
    v.extreme_bg_color = if dark { grey(0x12) } else { Color32::WHITE };
    v.weak_text_color = Some(p.soft);
    v.error_fg_color = p.error;
    v.hyperlink_color = p.mark;
    v.selection.bg_fill = if dark { Color32::from_rgb(0x1d, 0x4c, 0x86) } else { Color32::from_rgb(0xcc, 0xe3, 0xfd) };
    v.selection.stroke = Stroke::new(1.0, p.ink);
    let radius = CornerRadius::same(4);
    let set = |w: &mut WidgetVisuals, fill: Color32, edge: Color32| {
        (w.bg_fill, w.weak_bg_fill, w.bg_stroke) = (fill, fill, Stroke::new(1.0, edge));
        (w.fg_stroke.color, w.corner_radius, w.expansion) = (p.ink, radius, 0.0);
    };
    let (fill, hover, press) = if dark { (0x2b, 0x36, 0x42) } else { (0xff, 0xef, 0xe2) };
    set(&mut v.widgets.noninteractive, v.panel_fill, p.line);
    set(&mut v.widgets.inactive, grey(fill), if dark { grey(0x44) } else { grey(0xc8) });
    set(&mut v.widgets.hovered, grey(hover), grey(0x8c));
    set(&mut v.widgets.active, grey(press), p.mark);
    set(&mut v.widgets.open, grey(hover), grey(0x8c));
    v
}

/// Set fonts, sizes and colours. The theme follows the system until the user picks one.
pub fn apply(ctx: &Context) {
    let mut fonts = eframe::egui::FontDefinitions::default();
    egui_phosphor::add_to_fonts(&mut fonts, egui_phosphor::Variant::Regular);
    ctx.set_fonts(fonts);
    ctx.set_visuals_of(Theme::Dark, visuals(true));
    ctx.set_visuals_of(Theme::Light, visuals(false));
    ctx.all_styles_mut(|style| {
        let font = |size| FontId::new(size, FontFamily::Proportional);
        style.text_styles.insert(TextStyle::Body, font(13.5));
        style.text_styles.insert(TextStyle::Button, font(13.5));
        style.text_styles.insert(TextStyle::Small, font(12.0));
        style.text_styles.insert(TextStyle::Heading, font(19.0));
        style.spacing.item_spacing = Vec2::new(8.0, 6.0);
        style.spacing.button_padding = Vec2::new(8.0, 3.0);
        style.spacing.interact_size.y = 24.0;
        style.spacing.slider_width = 150.0;
    });
}
