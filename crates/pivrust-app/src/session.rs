//! What the program knows and does, without any interface: images, recipe, results and work in the background.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{channel, Receiver, Sender};
use std::sync::Arc;

use pivrust::batch::{self, Frames, Shared};
use pivrust::calibration::Calibration;
use pivrust::config::{Config, Method};
use pivrust::export::{names, write_averages, Export};
use pivrust::io::{write_image, Depth};
use pivrust::piv::Settings;
use pivrust::statistics::{Averages, Statistics};
use pivrust::suggest::{suggest, Suggestion};
use pivrust::synthetic::{flow, Scene};
use pivrust::{validate, Error, Image, Reason, Result, Status, VectorField};

/// A message for the user.
#[derive(Clone, Debug, PartialEq)]
pub struct Message {
    pub text: String,
    pub error: bool,
}

/// What a background job reports.
enum Event {
    Opened(Frames),
    Field(usize, Box<VectorField>),
    Suggested(Box<Suggestion>),
    Progress(usize),
    Finished(String),
    Failed(Error),
}

/// Work in the background.
struct Job {
    title: &'static str,
    total: usize,
    done: usize,
    cancel: Arc<AtomicBool>,
    events: Receiver<Event>,
}

/// Which image is on screen.
#[derive(Clone, Debug, PartialEq)]
struct Key {
    frame: usize,
    second: bool,
    /// The recipe, if the image is shown as the analysis sees it.
    prepared: Option<Box<Config>>,
}

type Loading = (Key, Receiver<Result<Image>>);

/// Wakes the interface up when there is news.
pub type Wake = Arc<dyn Fn() + Send + Sync>;

pub struct Session {
    pub config: Config,
    pub message: Option<Message>,
    pub notes: Vec<String>,
    /// Which pair is on screen.
    pub current: usize,
    /// Whether its second image is shown.
    pub second: bool,
    /// Show images as the analysis sees them.
    pub prepared: bool,
    /// Show the mean of all results instead of the current one.
    pub show_mean: bool,
    frames: Option<Arc<Frames>>,
    names: Vec<String>,
    pairs: Vec<(usize, usize)>,
    /// In px, whatever the calibration: units may be changed after the analysis.
    results: BTreeMap<usize, VectorField>,
    mean: Option<Averages>,
    /// The recipe that belongs to the results.
    used: Option<Config>,
    /// Counts changes of the results, for whoever keeps something derived from them.
    version: u64,
    job: Option<Job>,
    image: Option<(Key, Image)>,
    loading: Option<Loading>,
    image_version: u64,
    wake: Wake,
}

impl Session {
    pub fn new(wake: Wake) -> Self {
        Self {
            config: Config::default(),
            message: None,
            notes: Vec::new(),
            current: 0,
            second: false,
            prepared: false,
            show_mean: false,
            frames: None,
            names: Vec::new(),
            pairs: Vec::new(),
            results: BTreeMap::new(),
            mean: None,
            used: None,
            version: 0,
            job: None,
            image: None,
            loading: None,
            image_version: 0,
            wake,
        }
    }

    pub fn has_images(&self) -> bool {
        self.frames.is_some()
    }

    pub fn image_count(&self) -> usize {
        self.frames.as_ref().map_or(0, |f| f.len())
    }

    pub fn pair_count(&self) -> usize {
        self.pairs.len()
    }

    pub fn result_count(&self) -> usize {
        self.results.len()
    }

    pub fn version(&self) -> u64 {
        self.version
    }

    pub fn image_version(&self) -> u64 {
        self.image_version
    }

    /// Whether the recipe was changed after the results were found. Units and pictures do not count.
    pub fn outdated(&self) -> bool {
        self.used.as_ref().is_some_and(|used| *used != in_pixels(&self.config)) && !self.results.is_empty()
    }

    /// Title, steps done and steps in total of the work in progress.
    pub fn progress(&self) -> Option<(&'static str, usize, usize)> {
        self.job.as_ref().map(|j| (j.title, j.done, j.total))
    }

    pub fn busy(&self) -> bool {
        self.job.is_some()
    }

    pub fn cancel(&mut self) {
        if let Some(job) = &self.job {
            job.cancel.store(true, Ordering::Relaxed);
        }
    }

    pub fn fail(&mut self, text: impl Into<String>) {
        self.message = Some(Message { text: text.into(), error: true });
    }

    fn tell(&mut self, text: impl Into<String>) {
        self.message = Some(Message { text: text.into(), error: false });
    }

    /// Tell how writing a file went.
    pub fn report<E: std::fmt::Display>(&mut self, written: std::result::Result<(), E>, path: &Path) {
        match written {
            Ok(()) => self.tell(format!("Saved {}", path.display())),
            Err(error) => self.fail(format!("{}: {error}", path.display())),
        }
    }

    /// Start a job unless there is one already.
    fn start(
        &mut self,
        title: &'static str,
        total: usize,
        work: impl FnOnce(&AtomicBool, &dyn Fn(Event)) -> Result<String> + Send + 'static,
    ) {
        if self.job.is_some() {
            return;
        }
        self.message = None;
        let (sender, events): (Sender<Event>, _) = channel();
        let cancel = Arc::new(AtomicBool::new(false));
        let (stop, wake) = (cancel.clone(), self.wake.clone());
        std::thread::spawn(move || {
            let send = |event| {
                // nobody listens any more once the program closes
                let _ = sender.send(event);
                wake();
            };
            send(match work(&stop, &send) {
                Ok(text) => Event::Finished(text),
                Err(error) => Event::Failed(error),
            });
        });
        self.job = Some(Job { title, total, done: 0, cancel, events });
    }

    /// Take in what the background work has produced.
    pub fn poll(&mut self) {
        let events: Vec<Event> = self.job.iter().flat_map(|j| j.events.try_iter()).collect();
        for event in events {
            let step = |job: &mut Option<Job>, done: usize| job.iter_mut().for_each(|j| j.done = done);
            match event {
                Event::Opened(frames) => {
                    self.frames = Some(Arc::new(frames));
                    (self.current, self.second, self.image) = (0, false, None);
                    self.forget();
                    self.refresh();
                }
                Event::Field(k, field) => {
                    self.results.insert(k, *field);
                    self.changed();
                    let done = self.job.as_ref().map_or(0, |j| j.done + 1);
                    step(&mut self.job, done);
                }
                Event::Suggested(found) => {
                    // region and checks belong to the recording, not to the suggestion
                    let old = &self.config.piv;
                    self.config.piv = Settings { roi: old.roi, checks: old.checks, ..found.settings };
                    self.notes = found.notes;
                    self.config.method = if self.config.method == Method::OpticalFlow {
                        Method::Correlation
                    } else {
                        self.config.method
                    };
                    self.refresh();
                }
                Event::Progress(done) => step(&mut self.job, done),
                Event::Finished(text) => {
                    self.job = None;
                    if !text.is_empty() {
                        self.tell(text);
                    }
                }
                Event::Failed(error) => {
                    self.job = None;
                    match error {
                        Error::Cancelled => self.tell("Stopped. The results so far are kept."),
                        error => self.fail(error.to_string()),
                    }
                }
            }
        }
        if let Some((key, receiver)) = &self.loading {
            if let Ok(image) = receiver.try_recv() {
                match image {
                    Ok(image) => {
                        self.image = Some((key.clone(), image));
                        self.image_version += 1;
                    }
                    Err(error) => self.message = Some(Message { text: error.to_string(), error: true }),
                }
                self.loading = None;
            }
        }
    }

    fn changed(&mut self) {
        self.version += 1;
        self.mean = None;
    }

    fn forget(&mut self) {
        self.results.clear();
        self.used = None;
        self.show_mean = false;
        self.changed();
    }

    /// Open images and folders.
    pub fn open(&mut self, paths: Vec<PathBuf>) {
        self.start("Reading images", 0, move |_, send| {
            send(Event::Opened(Frames::open(&paths)?));
            Ok(String::new())
        });
    }

    /// Make images of a vortex and open them.
    pub fn open_example(&mut self) {
        self.start("Making example images", 0, |_, send| {
            let folder = std::env::temp_dir().join("pivrust-example");
            let mut files = Vec::new();
            for k in 0..3 {
                let scene = Scene { noise: 0.02, lost: 0.03, seed: k, ..Scene::default() };
                let (a, b) = scene.render(flow::lamb_oseen(255.5, 255.5, 1500.0, 45.0));
                for (side, image) in [("a", a), ("b", b)] {
                    let path = folder.join(format!("vortex_{}_{side}.png", k + 1));
                    write_image(&path, &image, Depth::Eight)?;
                    files.push(path);
                }
            }
            send(Event::Opened(Frames::open(&files)?));
            Ok("Example: a vortex with a core of 45 px. Press “Analyse pair”.".into())
        });
    }

    /// Follow a change of the recipe that decides which images belong together.
    pub fn refresh(&mut self) {
        let Some(frames) = self.frames.clone() else { return };
        let pairs = self.config.pairing.pairs(frames.len());
        let list = names(&self.config, &frames);
        if pairs != self.pairs || list != self.names {
            (self.pairs, self.names) = (pairs, list);
            self.current = self.current.min(self.pairs.len().saturating_sub(1));
            self.forget();
        }
    }

    /// Names of the two images on screen.
    pub fn pair_names(&self) -> Option<(&str, &str)> {
        let (frames, (a, b)) = (self.frames.as_ref()?, *self.pairs.get(self.current)?);
        Some((frames.name(a), frames.name(b)))
    }

    /// Look at the current pair and take over the suggested settings.
    pub fn suggest(&mut self) {
        let (Some(frames), Some(pair)) = (self.frames.clone(), self.pairs.get(self.current).copied()) else { return };
        let (config, pairs) = (in_pixels(&self.config), self.pairs.clone());
        self.start("Examining the images", 0, move |_, send| {
            let (a, b) = Shared::new(&config, &frames, &pairs)?.load(&config, &frames, pair)?;
            let found = suggest(&a, &b)?;
            let text = format!(
                "about {:.0} particles per window in the last pass, displacements up to {:.1} px.",
                found.density * found.settings.passes.last().map_or(0.0, |p| p.window.area() as f64),
                found.largest_displacement
            );
            send(Event::Suggested(Box::new(found)));
            Ok(format!("Settings suggested: {text}"))
        });
    }

    fn accept_recipe(&mut self) -> Config {
        let config = in_pixels(&self.config);
        if self.used.as_ref() != Some(&config) {
            self.forget();
        }
        self.used = Some(config.clone());
        config
    }

    /// Analyse the pair on screen. An ensemble needs all pairs.
    pub fn analyze_pair(&mut self) {
        if self.config.method == Method::Ensemble {
            return self.analyze_all();
        }
        let (Some(frames), Some(pair)) = (self.frames.clone(), self.pairs.get(self.current).copied()) else { return };
        if self.busy() {
            return;
        }
        let (config, pairs, number) = (self.accept_recipe(), self.pairs.clone(), self.current);
        self.start("Analysing", 1, move |_, send| {
            let shared = Shared::new(&config, &frames, &pairs)?;
            let (a, b) = shared.load(&config, &frames, pair)?;
            send(Event::Field(number, Box::new(shared.analyze(&config, &a, &b)?)));
            Ok(String::new())
        });
    }

    /// Analyse all pairs.
    pub fn analyze_all(&mut self) {
        let Some(frames) = self.frames.clone() else { return };
        if self.busy() {
            return;
        }
        let config = self.accept_recipe();
        self.start("Analysing", self.names.len(), move |stop, send| {
            let start = std::time::Instant::now();
            batch::run(&config, &frames, stop, |output| {
                send(Event::Field(output.number, Box::new(output.field)));
                Ok(())
            })?;
            Ok(format!("Finished after {:.1} s.", start.elapsed().as_secs_f64()))
        });
    }

    /// The number of the result on screen.
    fn place(&self) -> usize {
        if self.config.method == Method::Ensemble {
            0
        } else {
            self.current
        }
    }

    /// The field on screen, in px.
    pub fn field(&mut self) -> Option<&VectorField> {
        if self.show_mean && self.results.len() > 1 {
            if self.mean.is_none() {
                self.mean = average(self.results.values()).ok();
            }
            return self.mean.as_ref().map(|m| &m.mean);
        }
        self.results.get(&self.place())
    }

    /// Throw out vector `k` of the field on screen. It is filled again if the recipe says so.
    pub fn reject(&mut self, k: usize) {
        let place = self.place();
        let fill = self.config.repair.fill_gaps;
        let Some(field) = self.results.get_mut(&place).filter(|_| !self.show_mean) else { return };
        if field.status.get(k).is_none_or(|s| *s == Status::Masked) {
            return;
        }
        field.reject(k, Reason::ByHand);
        if fill {
            // nothing left to fill from leaves the gap open
            let _ = validate::fill_gaps(field);
        }
        self.changed();
    }

    /// The image to show, as soon as it is there. The previous one stays until then.
    pub fn image(&mut self) -> Option<&Image> {
        let frames = self.frames.clone()?;
        let pair = *self.pairs.get(self.current)?;
        let frame = if self.second { pair.1 } else { pair.0 };
        // a rectified view has other pixels than the recorded image, and only those fit the vectors
        let prepared = self.prepared || self.config.rectify.is_some();
        let recipe = || Config { piv: Default::default(), flow: Default::default(), ..in_pixels(&self.config) };
        let key = Key { frame, second: self.second, prepared: prepared.then(|| Box::new(recipe())) };
        let there = self.image.as_ref().is_some_and(|(k, _)| *k == key);
        if !there && self.loading.is_none() {
            let (sender, receiver) = channel();
            let (wake, pairs, wanted) = (self.wake.clone(), self.pairs.clone(), key.clone());
            std::thread::spawn(move || {
                let load = || match &wanted.prepared {
                    None => frames.load(frame),
                    Some(config) => {
                        let shared = Shared::new(config, &frames, &pairs)?;
                        let (a, b) = shared.load(config, &frames, pair)?;
                        Ok(if wanted.second { b } else { a })
                    }
                };
                let _ = sender.send(load());
                wake();
            });
            self.loading = Some((key, receiver));
        }
        self.image.as_ref().map(|(_, image)| image)
    }

    /// The files that saving would write.
    fn targets(&self, folder: &Path, export: &Export, mean: bool) -> Vec<PathBuf> {
        let mut files: Vec<PathBuf> = self.results.keys().flat_map(|k| export.files(folder, &self.names[*k])).collect();
        files.push(folder.join("settings.toml"));
        if mean {
            files.push(folder.join(mean_name(export)));
        }
        files
    }

    /// Whether saving would replace existing files.
    pub fn would_replace(&self, folder: &Path, export: &Export, mean: bool) -> bool {
        self.targets(folder, export, mean).iter().any(|p| p.exists())
    }

    /// Save all results and the recipe.
    pub fn save(&mut self, folder: PathBuf, export: Export, mean: bool) {
        let list: Vec<(String, VectorField)> =
            self.results.iter().map(|(k, f)| (self.names[*k].clone(), f.clone())).collect();
        // the recipe that made the results, with the units they are saved in
        let calibration = self.config.calibration.clone();
        let recipe = Config { calibration: calibration.clone(), ..self.used.clone().unwrap_or_default() };
        self.start("Saving", list.len(), move |stop, send| {
            recipe.write(&folder.join("settings.toml"))?;
            for (k, (name, field)) in list.iter().enumerate() {
                if stop.load(Ordering::Relaxed) {
                    return Err(Error::Cancelled);
                }
                export.write(&export.files(&folder, name), &calibration.apply(field))?;
                send(Event::Progress(k + 1));
            }
            if mean {
                let fields: Vec<VectorField> = list.iter().map(|(_, f)| calibration.apply(f)).collect();
                write_averages(&folder.join(mean_name(&export)), &average(fields.iter())?)?;
            }
            Ok(format!("Saved {} field(s) and settings.toml in {}", list.len(), folder.display()))
        });
    }

    /// Read a recipe.
    pub fn read_recipe(&mut self, path: &Path) {
        match Config::read(path) {
            Ok(config) => {
                self.config = config;
                self.refresh();
                self.tell(format!("Settings read from {}", path.display()));
            }
            Err(error) => self.fail(error.to_string()),
        }
    }

    /// Write the recipe.
    pub fn write_recipe(&mut self, path: &Path) {
        match self.config.write(path) {
            Ok(()) => self.tell(format!("Settings saved in {}", path.display())),
            Err(error) => self.fail(error.to_string()),
        }
    }
}

fn mean_name(export: &Export) -> String {
    let table = export.formats.iter().find(|f| !["svg", "png"].contains(&f.as_str()));
    format!("mean.{}", table.map_or("csv", String::as_str))
}

fn average<'a>(fields: impl Iterator<Item = &'a VectorField>) -> Result<Averages> {
    let mut statistics = Statistics::default();
    for field in fields {
        statistics.add(field)?;
    }
    statistics.finish(1)
}

/// The recipe without units: results are kept in px.
fn in_pixels(config: &Config) -> Config {
    Config { calibration: Calibration::default(), ..config.clone() }
}

#[cfg(test)]
pub mod tests {
    use std::time::{Duration, Instant};

    use pivrust::batch::Pairing;
    use pivrust::derive::Quantity;
    use pivrust::io::read_field;

    use super::*;

    /// Wait until the background work is done.
    pub fn settle(session: &mut Session) {
        let start = Instant::now();
        session.poll();
        while session.busy() || session.loading.is_some() {
            assert!(start.elapsed() < Duration::from_secs(60), "the work does not finish");
            std::thread::sleep(Duration::from_millis(2));
            session.poll();
        }
    }

    pub fn folder(name: &str) -> PathBuf {
        let path = std::env::temp_dir().join("pivrust-app-tests").join(name);
        let _ = std::fs::remove_dir_all(&path);
        std::fs::create_dir_all(&path).unwrap();
        path
    }

    /// Two pairs of a uniform flow of (2, 1) px.
    pub fn images(name: &str) -> PathBuf {
        let folder = folder(name);
        for k in 0..2 {
            let scene = Scene { width: 128, height: 96, seed: k, ..Scene::default() };
            let (a, b) = scene.render(flow::uniform(2.0, 1.0));
            write_image(&folder.join(format!("p{k}_a.png")), &a, Depth::Eight).unwrap();
            write_image(&folder.join(format!("p{k}_b.png")), &b, Depth::Eight).unwrap();
        }
        folder
    }

    fn opened(name: &str) -> Session {
        let mut s = Session::new(Arc::new(|| ()));
        s.open(vec![images(name)]);
        settle(&mut s);
        s
    }

    #[test]
    fn images_are_opened_and_shown() {
        let mut s = opened("open");
        assert_eq!((s.image_count(), s.pair_count(), s.pair_names()), (4, 2, Some(("p0_a", "p0_b"))));
        assert!(s.image().is_none());
        settle(&mut s);
        let first = s.image().unwrap().clone();
        s.second = true;
        let _ = s.image();
        settle(&mut s);
        assert_ne!(s.image().unwrap(), &first);
        s.open(vec![PathBuf::from("nowhere.png")]);
        settle(&mut s);
        assert!(s.message.as_ref().is_some_and(|m| m.error && m.text.contains("nowhere.png")));
        assert_eq!(s.pair_count(), 2, "the images from before are still there");
    }

    #[test]
    fn a_pair_and_then_all_are_analysed() {
        let mut s = opened("analyse");
        s.current = 1;
        s.analyze_pair();
        settle(&mut s);
        assert_eq!(s.result_count(), 1);
        let u = &s.field().unwrap().u;
        assert!((u[u.len() / 2] - 2.0).abs() < 0.05);
        s.analyze_all();
        settle(&mut s);
        assert_eq!(s.result_count(), 2);
        s.show_mean = true;
        assert!(s.field().is_some());
    }

    #[test]
    fn units_can_change_after_the_analysis_but_other_settings_make_it_outdated() {
        let mut s = opened("outdated");
        s.analyze_pair();
        settle(&mut s);
        s.config.calibration.length_per_px = 0.1;
        assert!(!s.outdated());
        s.config.piv.refinements += 1;
        assert!(s.outdated());
        s.config.pairing = Pairing::Successive;
        s.refresh();
        assert_eq!((s.pair_count(), s.result_count()), (3, 0));
    }

    #[test]
    fn a_vector_can_be_thrown_out_and_is_filled_if_wanted() {
        let mut s = opened("reject");
        s.analyze_pair();
        settle(&mut s);
        s.reject(3);
        let field = s.field().unwrap();
        assert_eq!((field.status[3], field.reason[3]), (Status::Rejected, Some(Reason::ByHand)));
        s.config.repair.fill_gaps = true;
        s.reject(4);
        let field = s.field().unwrap();
        assert_eq!(field.status[4], Status::Replaced);
        assert!((field.u[4] - 2.0).abs() < 0.1);
    }

    #[test]
    fn suggested_settings_keep_the_region_and_the_checks() {
        let mut s = opened("suggest");
        let roi = Some(pivrust::Roi { x: 0, y: 0, width: 96, height: 96 });
        s.config.piv.roi = roi;
        s.config.piv.checks.deviation = Some(6.0);
        let checks = s.config.piv.checks;
        s.suggest();
        settle(&mut s);
        assert_eq!((s.config.piv.roi, s.config.piv.checks), (roi, checks));
        assert!(s.message.as_ref().is_some_and(|m| !m.error), "{:?}", s.message);
    }

    #[test]
    fn everything_is_saved_in_the_chosen_units() {
        let mut s = opened("save");
        s.analyze_all();
        settle(&mut s);
        s.config.calibration = Calibration { length_per_px: 0.5, length_unit: "mm".into(), ..Calibration::default() };
        let target = folder("saved");
        let export = Export {
            formats: vec!["csv".into(), "svg".into()],
            quantities: vec![Quantity::Speed],
            ..Export::default()
        };
        assert!(!s.would_replace(&target, &export, true));
        s.save(target.clone(), export.clone(), true);
        settle(&mut s);
        assert!(s.would_replace(&target, &export, true));
        let field = read_field(&target.join("0002_p1_a.csv")).unwrap();
        assert_eq!(field.units.length, "mm");
        assert!((field.u[field.len() / 2] - 1.0).abs() < 0.03);
        assert_eq!(Config::read(&target.join("settings.toml")).unwrap(), s.config);
        assert!(target.join("mean.csv").exists() && target.join("0001_p0_a.svg").exists());
    }

    #[test]
    fn work_can_be_stopped() {
        let mut s = opened("stop");
        s.analyze_all();
        s.cancel();
        settle(&mut s);
        assert!(!s.message.as_ref().unwrap().error);
        assert!(!s.busy());
    }

    #[test]
    fn the_example_opens_and_an_ensemble_gives_one_field() {
        let mut s = Session::new(Arc::new(|| ()));
        s.open_example();
        settle(&mut s);
        assert_eq!(s.pair_count(), 3);
        s.config.method = Method::Ensemble;
        s.refresh();
        s.current = 2;
        s.analyze_pair();
        settle(&mut s);
        assert_eq!(s.result_count(), 1);
        assert!(s.field().is_some());
    }
}
