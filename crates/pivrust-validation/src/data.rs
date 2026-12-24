//! Open datasets: where they are, who made them, and that they are what they were when the report was written.
//!
//! None of them is part of this repository. They are downloaded once into a folder that git ignores.

use pivrust::io::{write_image, Depth};
use pivrust::Image;
use sha2::{Digest, Sha256};
use std::error::Error;
use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};

/// A file on the web that never changes.
#[derive(Clone, Copy, Debug)]
pub struct Source {
    /// Path below the data folder.
    pub name: &'static str,
    pub address: &'static str,
    pub sha256: &'static str,
}

/// PIV Challenge 2014, case F: photographs of a rotating disc with particles (Kaehler et al. 2016).
pub const CASE_F: Source = Source {
    name: "challenge/4th_PIV-Challenge_Case_F.zip",
    address: "http://www.pivchallenge.org/pub14/4th_PIV-Challenge_Case_F.zip",
    sha256: "6e5e31d2aa3d44b8a356a9ba43540a6d5fad86d43bb1f97b583b04638f27f3ec",
};

/// PIV Challenge 2005, case A4: waves of many lengths in one synthetic image (Stanislas et al. 2008).
pub const CASE_A4: Source = Source {
    name: "challenge/A4.zip",
    address: "http://www.pivchallenge.org/pub05/A/A4.zip",
    sha256: "b61edde5aa3661ab04c1016881587660659da82314705ad90cc0c52be905d55e",
};

/// Images of a jet taken together with a more exact reference system (Neal et al. 2015; Sciacchitano et al. 2015).
pub const JET: Source = Source {
    name: "jet/Unsteady_Inviscid_core.zip",
    address: "https://data.4tu.nl/file/309145fd-dcd3-47c4-8b88-8349d9e70cdb/426acdf9-5762-4fad-8d99-f8604bc69c86",
    sha256: "be86ad84c1900890da73107bd0a81977447f9a052e75879cf6db7df967db80eb",
};

/// Standard images of the Visualization Society of Japan (Okamoto et al. 2000): the true velocities.
pub const VSJ_TRUTH: Source = Source {
    name: "vsj/vel.dat",
    address: "http://www.vsj.jp/~pivstd/java/tmp/vel.dat",
    sha256: "2c58a0c09456cfc671dcc85bfd760fb2a613c7e8aa7fa0c35fd219a3514e746f",
};

macro_rules! vsj {
    ($case:literal, $first:literal, $second:literal) => {
        [
            Source {
                name: concat!("vsj/piv", $case, "_1.bmp"),
                address: concat!("http://www.vsj.jp/~pivstd/data/", $case, "/piv", $case, "_1.bmp"),
                sha256: $first,
            },
            Source {
                name: concat!("vsj/piv", $case, "_2.bmp"),
                address: concat!("http://www.vsj.jp/~pivstd/data/", $case, "/piv", $case, "_2.bmp"),
                sha256: $second,
            },
        ]
    };
}

/// The first two images of the standard cases 01 to 08.
pub const VSJ_IMAGES: [[Source; 2]; 8] = [
    vsj!(
        "01",
        "2d5f8c97a10b919e651686592a1f609a23e4821169634c789665053a82a0d47e",
        "8e065a5c279650d826f45ccd583004f87174dfb5666cb2d2d84b2a1107a06aa4"
    ),
    vsj!(
        "02",
        "2d5f8c97a10b919e651686592a1f609a23e4821169634c789665053a82a0d47e",
        "b2a4442e4de0d06fa40924f53045a1d716818ca87570ef73b65e8e71452f02f6"
    ),
    vsj!(
        "03",
        "2d5f8c97a10b919e651686592a1f609a23e4821169634c789665053a82a0d47e",
        "c315581ab9475972ea332639b5379eb98ddb9f52df8e7a3aa5e468f1db10ca3f"
    ),
    vsj!(
        "04",
        "6a29e0a509d73199e70d46961bcf43e2d161f9adb0a19370f2fb60d4ad177bc6",
        "57c75628b6242f38bdc675127c5c93dcd2020ab9605dfe12b0d68246fdde112e"
    ),
    vsj!(
        "05",
        "aa2cf5bca66fc3de2f1e8c069caee37deb455862df46731b459c8db38201b193",
        "e1ff6cd8ce3fd5276e6b3a3cb477c0acc1cbe626c7016236941bbcb98cdb4eb0"
    ),
    vsj!(
        "06",
        "f5495a374412f04d96213bc2b8a12d8af18ca4c069ea4e1917a28cd84c74b3c6",
        "a650ebef6ecdc0ca9402c37896c74ac281570fceae6e2e06127df7b29301a10b"
    ),
    vsj!(
        "07",
        "20d98f98cb65b971641d52498f1a01e65c5e2beba4582dbea8d61cbd90655d64",
        "4914758aabb11c81e300183c1a4436542e2621706beb2f41b8b5ec8837fa7cd1"
    ),
    vsj!(
        "08",
        "01b56f22e489fb0a059bccbd986b60474776575db02366e751d2a081321a83c1",
        "62f0e190c62cce3ff7094feafbbb8f509580b1733f4d55bfd186f5c36ef6db2f"
    ),
];

/// The folder with the downloads.
#[derive(Clone, Debug)]
pub struct Store {
    pub folder: PathBuf,
}

impl Store {
    /// The path of a file, downloaded if it is not there yet, and checked.
    pub fn get(&self, source: &Source) -> Result<PathBuf, Box<dyn Error>> {
        let path = self.folder.join(source.name);
        if !path.exists() {
            eprintln!("downloading {}", source.address);
            let mut bytes = Vec::new();
            ureq::get(source.address)
                .call()
                .map_err(|e| format!("{}: {e}", source.address))?
                .into_body()
                .into_with_config()
                .limit(4 << 30)
                .reader()
                .read_to_end(&mut bytes)?;
            check(&bytes, source)?;
            fs::create_dir_all(path.parent().ok_or("a file needs a folder")?)?;
            fs::write(&path, bytes)?;
        } else {
            check(&fs::read(&path)?, source).map_err(|e| format!("{}: {e}", path.display()))?;
        }
        Ok(path)
    }

    /// Keep a pair of images for other programs as `NAME_a.png` and `NAME_b.png` with 256 grey levels.
    pub fn save(&self, name: &str, pair: &(Image, Image)) -> pivrust::Result<()> {
        for (end, image) in [("a", &pair.0), ("b", &pair.1)] {
            write_image(&self.folder.join(format!("{name}_{end}.png")), image, Depth::Eight)?;
        }
        Ok(())
    }

    /// The path of a file from a zip archive, unpacked if it is not there yet. `entries` go from the archive through
    /// archives inside it to the file.
    pub fn unpack(&self, archive: &Path, entries: &[&str]) -> Result<PathBuf, Box<dyn Error>> {
        let file = entries.last().ok_or("name a file in the archive")?;
        let inner = entries.iter().rev().skip(1).map(|e| Path::new(e).file_stem()).next().flatten();
        let folder = archive.with_extension("");
        let folder = inner.map_or(folder.clone(), |i| folder.join(i));
        let path = folder.join(Path::new(file).file_name().ok_or("a folder is not a file")?);
        if !path.exists() {
            let mut bytes = fs::read(archive)?;
            for entry in entries {
                let mut zip = zip::ZipArchive::new(std::io::Cursor::new(&bytes))?;
                let mut content = Vec::new();
                zip.by_name(entry).map_err(|e| format!("{entry}: {e}"))?.read_to_end(&mut content)?;
                bytes = content;
            }
            fs::create_dir_all(&folder)?;
            fs::write(&path, bytes)?;
        }
        Ok(path)
    }
}

fn check(bytes: &[u8], source: &Source) -> Result<(), Box<dyn Error>> {
    let sum: String = Sha256::digest(bytes).iter().map(|b| format!("{b:02x}")).collect();
    if sum == source.sha256 {
        Ok(())
    } else {
        Err(format!("this is not the file the report was made with (SHA-256 {sum}, not {})", source.sha256).into())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn folder(name: &str) -> Store {
        let folder = std::env::temp_dir().join("pivrust-validation-tests").join(name);
        let _ = fs::remove_dir_all(&folder);
        fs::create_dir_all(&folder).unwrap();
        Store { folder }
    }

    #[test]
    fn a_file_that_is_there_is_checked_and_not_downloaded() {
        let store = folder("present");
        let abc = Source {
            name: "abc.txt",
            address: "http://invalid.invalid/",
            sha256: "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
        };
        fs::write(store.folder.join("abc.txt"), "abc").unwrap();
        assert_eq!(fs::read(store.get(&abc).unwrap()).unwrap(), b"abc");
        fs::write(store.folder.join("abc.txt"), "abd").unwrap();
        let error = store.get(&abc).unwrap_err().to_string();
        assert!(error.contains("abc.txt") && error.contains("not the file"), "{error}");
    }

    #[test]
    fn saved_images_have_the_same_grey_levels() {
        let store = folder("saved");
        let image = Image::from_fn(16, 9, |x, y| (x * y) as f32 / 255.0);
        store.save("made/one", &(image.clone(), image.clone())).unwrap();
        for end in ["a", "b"] {
            let back = pivrust::io::read_image(&store.folder.join(format!("made/one_{end}.png"))).unwrap();
            assert_eq!(back.data(), image.data());
        }
    }

    #[test]
    fn files_come_out_of_archives_inside_archives() {
        let store = folder("nested");
        let zip = |entries: &[(&str, &[u8])]| {
            let mut writer = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
            for (name, bytes) in entries {
                writer.start_file(*name, zip::write::SimpleFileOptions::default()).unwrap();
                writer.write_all(bytes).unwrap();
            }
            writer.finish().unwrap().into_inner()
        };
        let inner = zip(&[("deep.txt", b"found")]);
        let archive = store.folder.join("outer.zip");
        fs::write(&archive, zip(&[("a/inner.zip", &inner), ("a/flat.txt", b"flat")])).unwrap();
        let deep = store.unpack(&archive, &["a/inner.zip", "deep.txt"]).unwrap();
        assert!(deep.ends_with("outer/inner/deep.txt"), "{}", deep.display());
        assert_eq!(fs::read(deep).unwrap(), b"found");
        assert_eq!(fs::read(store.unpack(&archive, &["a/flat.txt"]).unwrap()).unwrap(), b"flat");
        assert!(store.unpack(&archive, &["a/none.txt"]).unwrap_err().to_string().contains("a/none.txt"));
    }
}
