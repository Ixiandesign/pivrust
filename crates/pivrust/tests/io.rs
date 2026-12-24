use std::path::PathBuf;

use pivrust::io::{
    frame_count, read_field, read_frame, read_image, write_field, write_image, Column, Depth, FieldFormat,
};
use pivrust::{Error, Image, Reason, Status, VectorField};

fn place(name: &str) -> PathBuf {
    let folder = std::env::temp_dir().join(format!("pivrust-io-{}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    folder.join(name)
}

fn field() -> VectorField {
    let mut f = VectorField::from_fn(vec![15.5, 31.5, 47.5], vec![15.5, 31.5], |x, y| (x / 3.0, (y * x).sqrt()));
    (f.u[1], f.v[1], f.status[1]) = (f64::NAN, f64::NAN, Status::Masked);
    (f.status[4], f.reason[4]) = (Status::SecondPeak, Some(Reason::Neighbours));
    (f.u[5], f.v[5], f.status[5], f.reason[5]) = (f64::NAN, f64::NAN, Status::Rejected, Some(Reason::NoPeak));
    f.correlation = vec![0.1, 0.2, 0.3, f32::NAN, 0.5, 0.6];
    f.uncertainty_u = vec![0.01; 6];
    f.uncertainty_v = vec![0.02; 6];
    f
}

/// Equality in which `NaN` equals `NaN`.
fn same(a: &VectorField, b: &VectorField) -> bool {
    let wide =
        |v: &[f64], w: &[f64]| v.len() == w.len() && v.iter().zip(w).all(|(p, q)| p == q || p.is_nan() && q.is_nan());
    let slim =
        |v: &[f32], w: &[f32]| v.len() == w.len() && v.iter().zip(w).all(|(p, q)| p == q || p.is_nan() && q.is_nan());
    a.x == b.x
        && a.y == b.y
        && a.status == b.status
        && a.reason == b.reason
        && a.units == b.units
        && wide(&a.u, &b.u)
        && wide(&a.v, &b.v)
        && slim(&a.correlation, &b.correlation)
        && slim(&a.peak_ratio, &b.peak_ratio)
        && slim(&a.uncertainty_u, &b.uncertainty_u)
        && slim(&a.uncertainty_v, &b.uncertainty_v)
}

#[test]
fn images_survive_a_round_trip_at_their_depth() {
    let image = Image::from_fn(37, 21, |x, y| (x * 40 + y * 7) as f32 / 2000.0);
    for (name, depth, step) in [
        ("a.png", Depth::Eight, 255.0),
        ("a16.png", Depth::Sixteen, 65535.0),
        ("a.tif", Depth::Sixteen, 65535.0),
        ("a.bmp", Depth::Eight, 255.0),
    ] {
        write_image(&place(name), &image, depth).unwrap();
        let back = read_image(&place(name)).unwrap();
        assert_eq!((back.width(), back.height()), (37, 21));
        assert!(back.data().iter().zip(image.data()).all(|(a, b)| (a - b).abs() <= 0.51 / step), "{name}");
    }
}

#[test]
fn colour_images_are_read_as_their_brightness() {
    let path = place("colour.png");
    image::RgbImage::from_fn(4, 3, |_, _| image::Rgb([255, 0, 0])).save(&path).unwrap();
    assert!((read_image(&path).unwrap().get(2, 1) - 0.2126).abs() < 0.01);
}

#[test]
fn every_page_of_a_tiff_is_a_frame() {
    let path = place("pages.tif");
    let mut file = tiff::encoder::TiffEncoder::new(std::fs::File::create(&path).unwrap()).unwrap();
    for page in 0..3u16 {
        file.write_image::<tiff::encoder::colortype::Gray16>(5, 4, &[page * 1000; 20]).unwrap();
    }
    drop(file);
    assert_eq!(frame_count(&path).unwrap(), 3);
    assert!((read_frame(&path, 2).unwrap().get(0, 0) - 2000.0 / 65535.0).abs() < 1e-6);
    assert!(matches!(read_frame(&path, 3), Err(Error::Format { .. })));
}

#[test]
fn a_missing_or_foreign_file_is_named_in_the_error() {
    let missing = read_image(&place("nothing.png")).unwrap_err();
    assert!(matches!(missing, Error::Io { .. }) && missing.to_string().contains("nothing.png"));
    std::fs::write(place("text.png"), "not an image").unwrap();
    assert!(matches!(read_image(&place("text.png")).unwrap_err(), Error::Format { .. }));
}

#[test]
fn csv_keeps_every_digit_and_status() {
    let path = place("field.csv");
    write_field(&path, &field(), &[]).unwrap();
    assert!(same(&read_field(&path).unwrap(), &field()));
    let mut bare = field();
    (bare.uncertainty_u, bare.uncertainty_v) = (vec![], vec![]);
    write_field(&path, &bare, &[]).unwrap();
    assert!(same(&read_field(&path).unwrap(), &bare));
}

#[test]
fn json_keeps_everything_and_files_without_reasons_are_still_read() {
    let path = place("field.json");
    write_field(&path, &field(), &[]).unwrap();
    assert!(same(&read_field(&path).unwrap(), &field()));
    let mut old: serde_json::Value = serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
    old.as_object_mut().unwrap().remove("reason").unwrap();
    std::fs::write(&path, old.to_string()).unwrap();
    assert_eq!(read_field(&path).unwrap().reason, vec![None; 6]);
}

#[test]
fn text_files_of_other_tools_are_read() {
    let path = place("other.txt");
    // PIVlab
    std::fs::write(&path, "PIVlab by W.Th. & E.J.S., ASCII chart output - 2020\nFRAME: 1\nx [px],y [px],u [px/frame],v [px/frame],Vector type [-]\n8,8,1.5,-2,1\n24,8,NaN,NaN,0\n8,24,1.25,0,1\n24,24,1e-1,3,2\n").unwrap();
    let f = read_field(&path).unwrap();
    assert_eq!((f.columns(), f.rows(), f.u[2], f.v[3]), (2, 2, 1.25, 3.0));
    assert_eq!(f.status[1], Status::Rejected);
    // OpenPIV writes tabs and the top row last; a point may be missing
    std::fs::write(
        &path,
        "# x y u v flags mask\n1.0\t24.0\t0.5\t0.25\t0\t0\n1.0\t8.0\t0.75\t0.5\t0\t0\n3.0\t8.0\t1\t2\t0\t0\n",
    )
    .unwrap();
    let f = read_field(&path).unwrap();
    assert_eq!((f.y.clone(), f.x.clone()), (vec![24.0, 8.0], vec![1.0, 3.0]));
    assert!(f.u[1].is_nan() && f.u[3] == 1.0);
}

#[test]
fn text_that_is_not_a_field_is_refused() {
    for text in ["", "only words\n", "1,2\n3,4\n"] {
        std::fs::write(place("bad.csv"), text).unwrap();
        assert!(matches!(read_field(&place("bad.csv")), Err(Error::Format { .. })), "{text:?}");
    }
}

#[test]
fn every_format_is_chosen_by_its_extension_and_written() {
    let speed = field().magnitude();
    let extra = [Column { name: "speed", unit: "px/pair", values: &speed }];
    let starts: [(&str, &[u8]); 7] = [
        ("csv", b"# pivrust"),
        ("dat", b"TITLE"),
        ("vtk", b"# vtk DataFile"),
        ("mat", b"MATLAB 5.0 MAT-file"),
        ("npz", b"PK\x03\x04"),
        ("nc", b"CDF\x01"),
        ("json", b"{"),
    ];
    for (extension, start) in starts {
        let path = place(&format!("all.{extension}"));
        assert!(FieldFormat::of(&path).is_ok());
        write_field(&path, &field(), &extra).unwrap();
        let bytes = std::fs::read(&path).unwrap();
        assert!(bytes.starts_with(start), "{extension}");
        assert!(bytes.windows(5).any(|w| w == b"speed"), "{extension} lacks the extra column");
    }
    assert!(matches!(write_field(&place("a.xyz"), &field(), &[]), Err(Error::Format { .. })));
}

/// A TIFF whose pixels are positions in a colour table, here one that inverts them. PIV Challenge images are such files.
#[test]
fn a_tiff_with_a_colour_table_is_read_through_the_table() {
    let entry = |tag: u16, kind: u16, count: u32, value: u32| {
        [&tag.to_le_bytes()[..], &kind.to_le_bytes(), &count.to_le_bytes(), &value.to_le_bytes()].concat()
    };
    let (width, height) = (3u32, 2u32);
    let entries = [
        (256, 4, 1, width),
        (257, 4, 1, height),
        (258, 3, 1, 8),
        (259, 3, 1, 1),
        (262, 3, 1, 3),
        (273, 4, 1, 200),
        (277, 3, 1, 1),
        (278, 4, 1, height),
        (279, 4, 1, 6),
        (320, 3, 768, 300),
    ];
    let mut file = b"II\x2a\0\x08\0\0\0".to_vec();
    file.extend((entries.len() as u16).to_le_bytes());
    entries.iter().for_each(|(tag, kind, count, value)| file.extend(entry(*tag, *kind, *count, *value)));
    file.extend([0; 4]);
    file.resize(200, 0);
    file.extend([0u8, 51, 102, 153, 204, 255]);
    file.resize(300, 0);
    (0..768u32).for_each(|k| file.extend(((255 - k % 256) as u16 * 257).to_le_bytes()));
    let path = place("palette.tif");
    std::fs::write(&path, file).unwrap();
    let image = read_image(&path).unwrap();
    let want = [1.0, 0.8, 0.6, 0.4, 0.2, 0.0];
    assert!(image.data().iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-3), "{:?}", image.data());
}
