// Only Windows needs this: ZLIB_LIB_DIR names the folder with the static zlib .lib (e.g. vcpkg's
// installed\x64-windows-static\lib). Other platforms link the system libz from src/io.rs.
fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-env-changed=ZLIB_LIB_DIR");
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() != Ok("windows") {
        return;
    }
    let dir = std::path::PathBuf::from(std::env::var("ZLIB_LIB_DIR").expect("set ZLIB_LIB_DIR to the folder with the static zlib .lib"));
    let name = ["libzs", "zs", "zlibstatic", "zlib", "z"]
        .into_iter()
        .find(|n| dir.join(format!("{n}.lib")).exists())
        .expect("no static zlib .lib in ZLIB_LIB_DIR");
    println!("cargo:rustc-link-search=native={}", dir.display());
    println!("cargo:rustc-link-lib=static={name}");
    println!("cargo:rustc-link-arg-bins=/STACK:8388608");
}
