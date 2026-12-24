//! The canvas: image, colour map, arrows and the tools that work on them.

use eframe::egui::{
    self, pos2, vec2, Align2, Color32, ColorImage, FontId, Key, Painter, PointerButton, Pos2, Rect, Response, Sense,
    Shape, Stroke, StrokeKind, TextureHandle, TextureOptions, Ui, Vec2,
};
use pivrust::calibration::Model;
use pivrust::config::{MaskSource, Rectify};
use pivrust::{Image, Roi, Status};

use crate::results::Shown;
use crate::session::Session;
use crate::theme::{self, palette};

type Point = (f64, f64);

/// Which part of the image is on screen. One px of the image is `zoom` points wide.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Camera {
    pub centre: Point,
    pub zoom: f64,
}

impl Camera {
    /// Show the whole image. Pixel centres have whole coordinates, so the image starts at -0.5.
    pub fn fit(size: (usize, usize), rect: Rect) -> Self {
        let (w, h) = (size.0.max(1) as f64, size.1.max(1) as f64);
        let zoom = (rect.width() as f64 / w).min(rect.height() as f64 / h) * 0.97;
        Self { centre: (w / 2.0 - 0.5, h / 2.0 - 0.5), zoom: zoom.max(1e-3) }
    }

    pub fn to_screen(self, rect: Rect, p: Point) -> Pos2 {
        let c = rect.center();
        pos2(c.x + ((p.0 - self.centre.0) * self.zoom) as f32, c.y + ((p.1 - self.centre.1) * self.zoom) as f32)
    }

    pub fn to_image(self, rect: Rect, p: Pos2) -> Point {
        let d = p - rect.center();
        (self.centre.0 + d.x as f64 / self.zoom, self.centre.1 + d.y as f64 / self.zoom)
    }

    pub fn pan(&mut self, by: Vec2) {
        self.centre.0 -= by.x as f64 / self.zoom;
        self.centre.1 -= by.y as f64 / self.zoom;
    }

    /// Zoom while the point under the pointer stays where it is.
    pub fn zoom_at(&mut self, rect: Rect, pointer: Pos2, factor: f64) {
        let before = self.to_image(rect, pointer);
        self.zoom = (self.zoom * factor).clamp(0.01, 200.0);
        let after = self.to_image(rect, pointer);
        self.centre.0 += before.0 - after.0;
        self.centre.1 += before.1 - after.1;
    }
}

/// What the primary mouse button does.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Tool {
    #[default]
    Move,
    Region,
    Mask,
    Corners,
    Scale,
    Profile,
    Reject,
}

impl Tool {
    pub const ALL: [(Self, &'static str, &'static str, &'static str); 7] = {
        use egui_phosphor::regular as icon;
        [
            (Self::Move, icon::HAND, "Move", "Drag to move the view, scroll to zoom, double-click to see everything"),
            (Self::Region, icon::SELECTION, "Region", "Drag a rectangle: only this part is analysed"),
            (Self::Mask, icon::POLYGON, "Mask", "Click the corners of an area to leave out; Enter closes it"),
            (Self::Corners, icon::CROP, "Straighten", "Click the four corners of a rectangle that is seen at an angle"),
            (Self::Scale, icon::RULER, "Scale", "Drag along something of known length to set the scale"),
            (Self::Profile, icon::CHART_LINE, "Profile", "Drag a line to plot the values along it"),
            (Self::Reject, icon::ERASER, "Reject", "Click a vector to throw it out"),
        ]
    };
}

pub struct View {
    camera: Option<Camera>,
    size: (usize, usize),
    pub tool: Tool,
    /// Points of an unfinished drawing.
    draft: Vec<Point>,
    pub show_image: bool,
    pub show_map: bool,
    pub show_arrows: bool,
    pub arrow_scale: f64,
    pub scale_line: Option<[Point; 2]>,
    pub profile_line: Option<[Point; 2]>,
    /// What is under the pointer.
    pub readout: String,
    /// Where the canvas is on screen.
    #[cfg(test)]
    place: Rect,
    image: Option<(u64, TextureHandle)>,
    map: Option<(u64, TextureHandle)>,
    mask: Option<(MaskSource, (usize, usize), Option<TextureHandle>)>,
}

impl Default for View {
    fn default() -> Self {
        Self {
            camera: None,
            size: (0, 0),
            tool: Tool::Move,
            draft: Vec::new(),
            show_image: true,
            show_map: true,
            show_arrows: true,
            arrow_scale: 1.0,
            scale_line: None,
            profile_line: None,
            readout: String::new(),
            #[cfg(test)]
            place: Rect::ZERO,
            image: None,
            map: None,
            mask: None,
        }
    }
}

impl View {
    /// See everything again.
    pub fn fit(&mut self) {
        self.camera = None;
    }

    /// Where a pixel of the image is on screen.
    #[cfg(test)]
    pub fn on_screen(&self, p: Point) -> Pos2 {
        self.camera.map_or(Pos2::ZERO, |camera| camera.to_screen(self.place, p))
    }

    pub fn choose(&mut self, tool: Tool) {
        self.tool = tool;
        self.draft.clear();
    }

    pub fn show(&mut self, ui: &mut Ui, session: &mut Session, shown: Option<&Shown>) {
        let rect = ui.available_rect_before_wrap();
        let response = ui.allocate_rect(rect, Sense::click_and_drag());
        if response.has_focus() {
            // keys belong to the whole window, not to the canvas that was clicked
            response.surrender_focus();
        }
        let painter = ui.painter_at(rect);
        let colors = palette(ui.visuals().dark_mode);
        painter.rect_filled(rect, 0.0, colors.canvas);

        self.load_image(ui, session);
        #[cfg(test)]
        {
            self.place = rect;
        }
        let camera = *self.camera.get_or_insert_with(|| Camera::fit(self.size, rect));
        let whole = Rect::from_two_pos(
            camera.to_screen(rect, (-0.5, -0.5)),
            camera.to_screen(rect, (self.size.0 as f64 - 0.5, self.size.1 as f64 - 0.5)),
        );
        let uv = Rect::from_min_max(Pos2::ZERO, pos2(1.0, 1.0));
        if let (true, Some((_, texture))) = (self.show_image, &self.image) {
            painter.image(texture.id(), whole, uv, Color32::WHITE);
        }
        if let Some(shown) = shown {
            if self.show_map {
                let texture = self.map_texture(ui, shown);
                let tint = if self.show_image { Color32::WHITE.gamma_multiply(0.72) } else { Color32::WHITE };
                painter.image(texture, cells(shown, camera, rect), uv, tint);
            }
        }
        if let Some(texture) = self.mask_texture(ui, session) {
            painter.image(texture, whole, uv, Color32::WHITE);
        }
        if let (true, Some(shown)) = (self.show_arrows, shown) {
            let color = match (self.show_map, self.show_image) {
                (true, _) => theme::ON_MAP,
                (false, true) => theme::ON_IMAGE,
                (false, false) => colors.ink,
            };
            arrows(&painter, rect, camera, shown, self.arrow_scale, color);
        }
        self.drawings(&painter, rect, camera, session, &response);
        self.act(ui, rect, &response, session, shown);
    }

    fn load_image(&mut self, ui: &Ui, session: &mut Session) {
        let limit = ui.ctx().input(|i| i.max_texture_side).max(256);
        let old = self.image.as_ref().map(|(version, _)| *version);
        let Some(size) = session.image().map(|image| (image.width(), image.height())) else { return };
        if size != self.size {
            (self.size, self.camera) = (size, None);
            (self.scale_line, self.profile_line) = (None, None);
        }
        let version = session.image_version();
        if old != Some(version) {
            let Some(picture) = session.image().map(|image| grey(image, limit)) else { return };
            // whole pixels stay visible when zoomed in
            let options = TextureOptions { magnification: egui::TextureFilter::Nearest, ..TextureOptions::LINEAR };
            self.image = Some((version, ui.ctx().load_texture("image", picture, options)));
        }
    }

    fn map_texture(&mut self, ui: &Ui, shown: &Shown) -> egui::TextureId {
        if self.map.as_ref().is_none_or(|(version, _)| *version != shown.version) {
            let picture = shown.picture();
            self.map = Some((shown.version, ui.ctx().load_texture("map", picture, TextureOptions::NEAREST)));
        }
        self.map.as_ref().expect("just made").1.id()
    }

    fn mask_texture(&mut self, ui: &Ui, session: &Session) -> Option<egui::TextureId> {
        let source = &session.config.mask;
        if self.mask.as_ref().is_none_or(|(from, size, _)| from != source || *size != self.size) {
            // a mask image that does not fit is reported by the analysis
            let mask = source.build(self.size.0, self.size.1).ok().flatten();
            let limit = ui.ctx().input(|i| i.max_texture_side).max(256);
            let texture = mask.map(|mask| {
                let step = self.size.0.max(self.size.1).div_ceil(limit).max(1);
                let (w, h) = (self.size.0.div_ceil(step), self.size.1.div_ceil(step));
                // hatched, so that it is not mistaken for part of the image
                let color = |k: usize| {
                    let (x, y) = (k % w * step, k / w * step);
                    match (mask.is_excluded(x, y), (x + y) % 16 < 3) {
                        (false, _) => Color32::TRANSPARENT,
                        (true, false) => Color32::from_rgba_unmultiplied(0x33, 0x8c, 0xed, 70),
                        (true, true) => Color32::from_rgba_unmultiplied(0x33, 0x8c, 0xed, 190),
                    }
                };
                let picture = ColorImage::new([w, h], (0..w * h).map(color).collect());
                ui.ctx().load_texture("mask", picture, TextureOptions::LINEAR)
            });
            self.mask = Some((source.clone(), self.size, texture));
        }
        self.mask.as_ref().and_then(|(_, _, texture)| texture.as_ref()).map(TextureHandle::id)
    }

    fn drawings(&self, painter: &Painter, rect: Rect, camera: Camera, session: &Session, response: &Response) {
        let at = |p: Point| camera.to_screen(rect, p);
        let line = |points: Vec<Pos2>| {
            painter.add(Shape::line(points.clone(), Stroke::new(4.0, Color32::from_black_alpha(140))));
            painter.add(Shape::line(points, Stroke::new(2.0, theme::DRAWN)));
        };
        let dot = |p: Pos2| {
            painter.circle(p, 4.0, theme::DRAWN, Stroke::new(1.5, Color32::WHITE));
        };
        let name = |p: Pos2, text: &str| {
            let font = FontId::proportional(12.0);
            let galley = painter.layout_no_wrap(text.into(), font, Color32::WHITE);
            let space = Align2::LEFT_BOTTOM.anchor_size(p + vec2(4.0, -6.0), galley.size());
            painter.rect_filled(space.expand2(vec2(4.0, 2.0)), 3.0, Color32::from_black_alpha(170));
            painter.galley(space.min, galley, Color32::WHITE);
        };
        if let Some(roi) = session.config.piv.roi {
            let from = at((roi.x as f64 - 0.5, roi.y as f64 - 0.5));
            let to = at(((roi.x + roi.width) as f64 - 0.5, (roi.y + roi.height) as f64 - 0.5));
            let area = Rect::from_two_pos(from, to);
            painter.rect_stroke(area, 0.0, Stroke::new(4.0, Color32::from_black_alpha(140)), StrokeKind::Middle);
            painter.rect_stroke(area, 0.0, Stroke::new(2.0, theme::DRAWN), StrokeKind::Middle);
            name(area.left_top(), "Region");
        }
        for (ends, text) in [(self.scale_line, "Scale"), (self.profile_line, "Profile")] {
            if let Some([a, b]) = ends {
                line(vec![at(a), at(b)]);
                dot(at(a));
                dot(at(b));
                name(at(a), text);
            }
        }
        let pointer = response.hover_pos();
        let points: Vec<Pos2> = self.draft.iter().map(|p| at(*p)).collect();
        match (self.tool, points.first(), pointer) {
            (Tool::Region, Some(first), Some(now)) => {
                let area = Rect::from_two_pos(*first, now);
                painter.rect_stroke(area, 0.0, Stroke::new(2.0, theme::DRAWN), StrokeKind::Middle);
            }
            (_, Some(_), _) => {
                line(points.iter().copied().chain(pointer).collect());
                points.iter().for_each(|p| dot(*p));
            }
            _ => {}
        }
    }

    /// React to the mouse and to keys.
    fn act(&mut self, ui: &Ui, rect: Rect, response: &Response, session: &mut Session, shown: Option<&Shown>) {
        let Some(mut camera) = self.camera else { return };
        let middle = response.dragged_by(PointerButton::Middle) || response.dragged_by(PointerButton::Secondary);
        if middle || (self.tool == Tool::Move && response.dragged_by(PointerButton::Primary)) {
            camera.pan(response.drag_delta());
        }
        if let Some(pointer) = response.hover_pos() {
            let (scroll, pinch) = ui.input(|i| (i.smooth_scroll_delta().y, i.zoom_delta()));
            let factor = (scroll as f64 * 0.004).exp() * pinch as f64;
            if factor != 1.0 {
                camera.zoom_at(rect, pointer, factor);
            }
        }
        self.camera = Some(camera);

        let pointer = response.interact_pointer_pos().or(response.hover_pos()).map(|p| camera.to_image(rect, p));
        let readout = pointer.filter(|_| response.hovered()).map(|p| self.read(p, shown)).unwrap_or_default();
        if readout != self.readout {
            // the text is drawn elsewhere, in the next frame
            self.readout = readout;
            ui.ctx().request_repaint();
        }
        let cursor = match self.tool {
            Tool::Move if response.dragged() => egui::CursorIcon::Grabbing,
            Tool::Move => egui::CursorIcon::Grab,
            _ => egui::CursorIcon::Crosshair,
        };
        let typing = ui.ctx().memory(|m| m.focused().is_some());
        if !typing && ui.input(|i| i.key_pressed(Key::Escape)) {
            if self.draft.is_empty() {
                self.tool = Tool::Move;
            }
            self.draft.clear();
        }
        response.clone().on_hover_cursor(cursor);
        // wherever the pointer is
        if self.tool == Tool::Mask && !typing && ui.input(|i| i.key_pressed(Key::Enter)) {
            self.close_mask(session);
        }
        let Some(p) = pointer.map(|p| self.inside(p)) else { return };
        match self.tool {
            Tool::Move => {
                if response.double_clicked() {
                    self.camera = None;
                }
            }
            Tool::Region | Tool::Scale | Tool::Profile => {
                if response.drag_started_by(PointerButton::Primary) {
                    let start = ui.input(|i| i.pointer.press_origin()).map(|o| camera.to_image(rect, o));
                    self.draft = vec![self.inside(start.unwrap_or(p))];
                }
                if response.drag_stopped_by(PointerButton::Primary) {
                    if let Some(from) = self.draft.pop() {
                        self.finish(from, p, session);
                    }
                }
            }
            Tool::Mask => {
                let near = self.draft.first().is_some_and(|f| distance(*f, p) * camera.zoom < 9.0);
                if (near && self.draft.len() > 2 && response.clicked()) || response.double_clicked() {
                    self.close_mask(session);
                } else if response.clicked() && !response.double_clicked() {
                    self.draft.push(p);
                }
            }
            Tool::Corners => {
                if response.clicked() {
                    self.draft.push(p);
                }
                if let [a, b, c, d] = self.draft[..] {
                    session.config.rectify = Some(straighten([a, b, c, d], self.size));
                    self.choose(Tool::Move);
                }
            }
            Tool::Reject => {
                if let (true, Some(k)) = (response.clicked(), shown.and_then(|s| s.nearest(p))) {
                    session.reject(k);
                }
            }
        }
    }

    fn close_mask(&mut self, session: &mut Session) {
        if self.draft.len() > 2 {
            session.config.mask.polygons.push(std::mem::take(&mut self.draft));
        }
    }

    fn inside(&self, p: Point) -> Point {
        (p.0.clamp(-0.5, self.size.0 as f64 - 0.5), p.1.clamp(-0.5, self.size.1 as f64 - 0.5))
    }

    fn finish(&mut self, from: Point, to: Point, session: &mut Session) {
        // a slip of the mouse is no line
        if distance(from, to) < 4.0 {
            return;
        }
        match self.tool {
            Tool::Region => {
                session.config.piv.roi = region(from, to);
                self.choose(Tool::Move);
            }
            Tool::Scale => self.scale_line = Some([from, to]),
            Tool::Profile => self.profile_line = Some([from, to]),
            _ => {}
        }
    }

    fn read(&self, p: Point, shown: Option<&Shown>) -> String {
        if p.0 < -0.5 || p.1 < -0.5 || p.0 > self.size.0 as f64 - 0.5 || p.1 > self.size.1 as f64 - 0.5 {
            return String::new();
        }
        let place = format!("{:.0}, {:.0} px", p.0, p.1);
        shown.and_then(|s| Some(s.describe(s.nearest(p)?))).map_or(place.clone(), |text| format!("{place}    {text}"))
    }
}

fn distance(a: Point, b: Point) -> f64 {
    (a.0 - b.0).hypot(a.1 - b.1)
}

/// The rectangle between two corners, in whole pixels.
fn region(a: Point, b: Point) -> Option<Roi> {
    let low = |p: f64, q: f64| (p.min(q) + 0.5).round().max(0.0) as usize;
    let high = |p: f64, q: f64| (p.max(q) + 0.5).round().max(0.0) as usize;
    let (x, y) = (low(a.0, b.0), low(a.1, b.1));
    let (width, height) = (high(a.0, b.0) - x, high(a.1, b.1) - y);
    (width > 0 && height > 0).then_some(Roi { x, y, width, height })
}

/// The view in which these corners, given in any order, form an upright rectangle of about the same size and place.
fn straighten(corners: [Point; 4], size: (usize, usize)) -> Rectify {
    let centre = corners.iter().fold((0.0, 0.0), |c, p| (c.0 + p.0 / 4.0, c.1 + p.1 / 4.0));
    let mut round = corners;
    round.sort_by(|p, q| (p.1 - centre.1).atan2(p.0 - centre.0).total_cmp(&(q.1 - centre.1).atan2(q.0 - centre.0)));
    // clockwise on screen; start at the top left
    let first = (0..4).min_by(|i, j| (round[*i].0 + round[*i].1).total_cmp(&(round[*j].0 + round[*j].1)));
    round.rotate_left(first.unwrap_or(0));
    let [a, b, c, d] = round;
    let (w, h) = ((distance(a, b) + distance(d, c)) / 4.0, (distance(b, c) + distance(a, d)) / 4.0);
    let flat = [(-w, -h), (w, -h), (w, h), (-w, h)];
    let points = round.iter().zip(flat).map(|(p, q)| [p.0, p.1, centre.0 + q.0, centre.1 + q.1]).collect();
    Rectify { points, model: Model::Projective, width: size.0, height: size.1 }
}

/// The image in grey, stretched so that dim recordings can be seen, and made smaller if a texture cannot hold it.
fn grey(image: &Image, limit: usize) -> ColorImage {
    let (w, h) = (image.width(), image.height());
    let step = w.max(h).div_ceil(limit).max(1);
    let (columns, rows) = (w.div_ceil(step), h.div_ceil(step));
    let every = (w * h / 50_000).max(1);
    let mut some: Vec<f32> = image.data().iter().copied().step_by(every).collect();
    some.sort_by(f32::total_cmp);
    let at = |share: f64| some[((some.len() - 1) as f64 * share) as usize];
    let (low, high) = (at(0.01), at(0.998));
    let gain = 255.0 / (high - low).max(1e-4);
    let mut pixels = Vec::with_capacity(columns * rows);
    for row in 0..rows {
        for column in 0..columns {
            let (mut sum, mut count) = (0.0, 0.0);
            for y in (row * step)..((row + 1) * step).min(h) {
                for x in (column * step)..((column + 1) * step).min(w) {
                    sum += image.get(x, y);
                    count += 1.0;
                }
            }
            pixels.push((((sum / count) - low) * gain).clamp(0.0, 255.0) as u8);
        }
    }
    ColorImage::from_gray([columns, rows], &pixels)
}

/// Where the cells of the grid lie on screen.
fn cells(shown: &Shown, camera: Camera, rect: Rect) -> Rect {
    let field = &shown.pixels;
    let (dx, dy) = field.spacing();
    let last = |axis: &[f64]| axis.last().copied().unwrap_or(0.0);
    let from = (field.x[0] - dx / 2.0, field.y[0] - dy / 2.0);
    let to = (last(&field.x) + dx / 2.0, last(&field.y) + dy / 2.0);
    Rect::from_two_pos(camera.to_screen(rect, from), camera.to_screen(rect, to))
}

/// Draw every n-th arrow, so that they stay apart when zoomed out.
fn arrows(painter: &Painter, rect: Rect, camera: Camera, shown: &Shown, scale: f64, color: Color32) {
    let field = &shown.pixels;
    let spacing = field.spacing().0.min(field.spacing().1).max(1e-9);
    let every = thinning(spacing * camera.zoom);
    if !(shown.typical > 0.0) {
        return;
    }
    let factor = scale * spacing * every as f64 * camera.zoom / shown.typical;
    let room = rect.expand(80.0);
    let mut shapes = Vec::new();
    for row in (every / 2..field.rows()).step_by(every) {
        for column in (every / 2..field.columns()).step_by(every) {
            let k = field.index(column, row);
            let from = camera.to_screen(rect, (field.x[column], field.y[row]));
            if !room.contains(from) || field.status[k] == Status::Masked {
                continue;
            }
            let (u, v) = (field.u[k], field.v[k]);
            if !(u.is_finite() && v.is_finite()) {
                let stroke = Stroke::new(1.5, theme::REPLACED);
                for d in [vec2(3.0, 3.0), vec2(3.0, -3.0)] {
                    shapes.push(Shape::line_segment([from - d, from + d], stroke));
                }
                continue;
            }
            let ink = if field.status[k] == Status::Replaced { theme::REPLACED } else { color };
            let along = vec2((u * factor) as f32, (v * factor) as f32);
            let length = along.length();
            if length < 1.5 {
                shapes.push(Shape::circle_filled(from, 1.0, ink));
                continue;
            }
            let to = from + along;
            let stroke = Stroke::new(1.3, ink);
            shapes.push(Shape::line_segment([from, to], stroke));
            let back = along / length * (length * 0.35).min(6.0);
            for side in [0.45, -0.45] {
                shapes.push(Shape::line_segment([to, to - back + back.rot90() * side], stroke));
            }
        }
    }
    painter.extend(shapes);
}

/// Every how many vectors to draw if their distance on screen is this many points.
fn thinning(distance: f64) -> usize {
    (15.0 / distance).ceil().clamp(1.0, 1000.0) as usize
}

#[cfg(test)]
mod tests {
    use super::*;

    const RECT: Rect = Rect { min: Pos2::new(100.0, 50.0), max: Pos2::new(500.0, 350.0) };

    #[test]
    fn the_whole_image_fits_and_the_pointer_holds_its_place() {
        let mut camera = Camera::fit((800, 300), RECT);
        let corner = camera.to_screen(RECT, (-0.5, -0.5));
        assert!(RECT.contains(corner) && corner.x - RECT.left() < 10.0);
        let pointer = pos2(180.0, 120.0);
        let before = camera.to_image(RECT, pointer);
        camera.zoom_at(RECT, pointer, 3.0);
        let after = camera.to_image(RECT, pointer);
        assert!(distance(before, after) < 1e-9);
        camera.pan(vec2(30.0, -10.0));
        let moved = camera.to_screen(RECT, before);
        assert!((moved - pointer - vec2(30.0, -10.0)).length() < 1e-3);
    }

    #[test]
    fn a_region_covers_whole_pixels_from_either_corner() {
        let roi = Some(Roi { x: 10, y: 20, width: 30, height: 5 });
        assert_eq!((region((9.6, 19.7), (39.4, 24.4)), region((39.4, 24.4), (9.6, 19.7))), (roi, roi));
        assert_eq!(region((3.0, 3.0), (3.0, 30.0)), None);
    }

    #[test]
    fn four_corners_in_any_order_become_an_upright_rectangle() {
        let tilted = [(300.0, 260.0), (100.0, 100.0), (280.0, 120.0), (90.0, 240.0)];
        let rectify = straighten(tilted, (400, 300));
        let flat: Vec<Point> = rectify.points.iter().map(|p| (p[2], p[3])).collect();
        assert_eq!((rectify.points[0][0], rectify.points[1][0]), (100.0, 280.0), "top left, then top right");
        assert_eq!((flat[0].1, flat[1].0, flat[2].1, flat[3].0), (flat[1].1, flat[2].0, flat[3].1, flat[0].0));
        let map = rectify.build().unwrap();
        let back = map.to_image(flat[2].0, flat[2].1);
        assert!(distance(back, (300.0, 260.0)) < 1e-6);
    }

    #[test]
    fn dim_and_large_images_can_be_seen() {
        let image = Image::from_fn(1000, 10, |x, _| if x % 2 == 0 { 0.02 } else { 0.03 });
        let picture = grey(&image, 1000);
        assert_eq!((picture.resolution(), picture.pixels()[0].r(), picture.pixels()[1].r()), ([1000, 10], 0, 255));
        assert_eq!(grey(&image, 300).resolution(), [250, 3]);
    }

    #[test]
    fn arrows_are_thinned_when_they_would_touch() {
        assert_eq!([thinning(40.0), thinning(15.0), thinning(8.0), thinning(1.0)], [1, 1, 2, 15]);
    }
}
