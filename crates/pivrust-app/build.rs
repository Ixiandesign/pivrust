//! Gives the program its icon and version in Windows.

fn main() {
    println!("cargo:rerun-if-changed=assets/icon.ico");
    #[cfg(windows)]
    if let Err(error) = winresource::WindowsResource::new().set_icon("assets/icon.ico").compile() {
        // the program works without
        println!("cargo:warning=no icon: {error}");
    }
}
