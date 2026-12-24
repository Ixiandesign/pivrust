//! Image files.

use std::fs::File;
use std::io::{BufReader, Cursor, Read, Seek};
use std::path::Path;

use image::{DynamicImage, ImageBuffer, ImageFormat, Luma};
use tiff::decoder::{Decoder, DecodingResult, Limits};
use tiff::tags::Tag;
use tiff::ColorType;

use super::{format, io};
use crate::{Image, Result};

/// Bits per pixel to write.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Depth {
    /// 8 bit.
    #[default]
    Eight,
    /// 16 bit; PNG and TIFF only.
    Sixteen,
}

fn is_tiff(path: &Path) -> bool {
    path.extension().is_some_and(|e| e.eq_ignore_ascii_case("tif") || e.eq_ignore_ascii_case("tiff"))
}

/// Read an image, the first one if the file holds several. Colours become brightness; full scale becomes 1.
///
/// # Errors
/// If the file cannot be read or is no image.
pub fn read_image(path: &Path) -> Result<Image> {
    read_frame(path, 0)
}

/// Number of images in a file: the pages of a TIFF, 1 for all others.
///
/// # Errors
/// If the file cannot be read or is no image.
pub fn frame_count(path: &Path) -> Result<usize> {
    let file = File::open(path).map_err(|e| io(path, e))?;
    if !is_tiff(path) {
        return Ok(1);
    }
    let mut pages =
        Decoder::new(without_tables(file).map_err(|e| io(path, e))?).map_err(|e| format(path, e.to_string()))?;
    let mut count = 1;
    while pages.more_images() {
        pages.next_image().map_err(|e| format(path, e.to_string()))?;
        count += 1;
    }
    Ok(count)
}

/// Read image number `index`, from 0, of a file.
///
/// # Errors
/// If the file cannot be read, is no image or holds fewer images.
pub fn read_frame(path: &Path, index: usize) -> Result<Image> {
    let file = File::open(path).map_err(|e| io(path, e))?;
    let absent = || format(path, format!("there is no image number {}", index + 1));
    if is_tiff(path) {
        return page(without_tables(file).map_err(|e| io(path, e))?, index).map_err(|e| match e {
            Some(reason) => format(path, reason),
            None => absent(),
        });
    }
    if index > 0 {
        return Err(absent());
    }
    let reader = image::ImageReader::new(BufReader::new(file)).with_guessed_format().map_err(|e| io(path, e))?;
    let picture = reader.decode().map_err(|e| format(path, e.to_string()))?;
    match picture {
        DynamicImage::ImageLuma8(p) => Image::from_u8(p.width() as usize, p.height() as usize, p.as_raw()),
        other => {
            let p = other.into_luma16();
            Image::from_u16(p.width() as usize, p.height() as usize, p.as_raw())
        }
    }
}

/// The content of a TIFF in which pages with a colour table declare themselves to be gray. The `tiff` crate refuses such
/// pages otherwise; `page` applies the table afterwards.
fn without_tables(mut file: File) -> std::io::Result<Cursor<Vec<u8>>> {
    let mut bytes = Vec::new();
    file.read_to_end(&mut bytes)?;
    let little = bytes.starts_with(b"II");
    let number = |bytes: &[u8], at: usize, size: usize| -> usize {
        let part = bytes.get(at..at + size).unwrap_or_default();
        let add = |sum: usize, byte: &u8| sum << 8 | usize::from(*byte);
        if little {
            part.iter().rev().fold(0, add)
        } else {
            part.iter().fold(0, add)
        }
    };
    // BigTIFF, version 43, has another layout and is left as it is
    let mut directory = if number(&bytes, 2, 2) == 42 { number(&bytes, 4, 4) } else { 0 };
    let mut seen = std::collections::HashSet::new();
    while directory != 0 && seen.insert(directory) {
        let entries = number(&bytes, directory, 2);
        for at in (0..entries).map(|k| directory + 2 + 12 * k) {
            if number(&bytes, at, 2) == 262 && number(&bytes, at + 8, 2) == 3 {
                let value = at + 8 + usize::from(!little);
                bytes[value] = 1;
            }
        }
        directory = number(&bytes, directory + 2 + 12 * entries, 4);
    }
    Ok(Cursor::new(bytes))
}

/// One page of a TIFF; `None` as the error if there are fewer pages.
fn page(file: impl Read + Seek, index: usize) -> std::result::Result<Image, Option<String>> {
    let text = |e: tiff::TiffError| Some(e.to_string());
    let mut pages = Decoder::new(file).map_err(text)?.with_limits(Limits::unlimited());
    for _ in 0..index {
        if !pages.more_images() {
            return Err(None);
        }
        pages.next_image().map_err(text)?;
    }
    let (width, height) = pages.dimensions().map_err(text)?;
    let kind = pages.colortype().map_err(text)?;
    let channels = match kind {
        ColorType::Gray(_) => 1,
        ColorType::GrayA(_) => 2,
        ColorType::RGB(_) => 3,
        ColorType::RGBA(_) => 4,
        other => return Err(Some(format!("images of type {other:?} are not supported"))),
    };
    let values: Vec<f32> = match pages.read_image().map_err(text)? {
        DecodingResult::U8(v) => v.into_iter().map(|p| f32::from(p) / 255.0).collect(),
        DecodingResult::U16(v) => v.into_iter().map(|p| f32::from(p) / 65535.0).collect(),
        DecodingResult::U32(v) => v.into_iter().map(|p| (f64::from(p) / f64::from(u32::MAX)) as f32).collect(),
        DecodingResult::F32(v) => v,
        DecodingResult::F64(v) => v.into_iter().map(|p| p as f32).collect(),
        _ => return Err(Some("this number format is not supported".into())),
    };
    let mix = |r: f32, g: f32, b: f32| 0.2126 * r + 0.7152 * g + 0.0722 * b;
    let brightness = |p: &[f32]| if channels < 3 { p[0] } else { mix(p[0], p[1], p[2]) };
    let mut gray: Vec<f32> = values.chunks_exact(channels).map(brightness).collect();
    // all reds, then all greens, then all blues
    if let Some(table) = pages.find_tag(Tag::ColorMap).map_err(text)? {
        let table = table.into_u16_vec().map_err(text)?;
        let colours = table.len() / 3;
        if colours > 0 {
            for value in &mut gray {
                let k = (*value * (colours - 1) as f32).round() as usize;
                let part = |c: usize| f32::from(table[c * colours + k.min(colours - 1)]) / 65535.0;
                *value = mix(part(0), part(1), part(2));
            }
        }
    }
    Image::new(width as usize, height as usize, gray).map_err(|e| Some(e.to_string()))
}

/// Write an image in the format given by the extension: PNG, TIFF, BMP or JPEG. Values outside 0..1 are cut off.
///
/// # Errors
/// If the format is unknown, does not have that depth, or the file cannot be written.
pub fn write_image(path: &Path, image: &Image, depth: Depth) -> Result<()> {
    let kind = ImageFormat::from_path(path).map_err(|e| format(path, e.to_string()))?;
    if depth == Depth::Sixteen && !matches!(kind, ImageFormat::Png | ImageFormat::Tiff) {
        return Err(format(path, "only PNG and TIFF hold 16 bits"));
    }
    if let Some(folder) = path.parent().filter(|p| !p.as_os_str().is_empty()) {
        std::fs::create_dir_all(folder).map_err(|e| io(folder, e))?;
    }
    let (width, height) = (image.width() as u32, image.height() as u32);
    let picture = match depth {
        Depth::Eight => {
            DynamicImage::ImageLuma8(ImageBuffer::from_raw(width, height, image.to_u8()).expect("the sizes agree"))
        }
        Depth::Sixteen => {
            let pixels = image.data().iter().map(|v| (v.clamp(0.0, 1.0) * 65535.0).round() as u16).collect();
            DynamicImage::ImageLuma16(
                ImageBuffer::<Luma<u16>, _>::from_raw(width, height, pixels).expect("the sizes agree"),
            )
        }
    };
    picture.save_with_format(path, kind).map_err(|e| match e {
        image::ImageError::IoError(e) => io(path, e),
        other => format(path, other.to_string()),
    })
}
