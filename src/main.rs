//! path_tracer --scene cornell --spp 1024 --size 512 --out cornell.png [--naive] [--exposure 1.0] [--seed 1]

use path_tracer::{png, render, scenes};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let get = |flag: &str, default: &str| -> String {
        args.iter().position(|a| a == flag).and_then(|i| args.get(i + 1)).cloned().unwrap_or_else(|| default.to_string())
    };
    if args.iter().any(|a| a == "--help" || a == "-h") {
        println!("usage: path_tracer --scene cornell|cornell-spheres|materials --spp N --size W [--height H] --out FILE.png [--naive] [--exposure X] [--seed S]");
        return;
    }
    let name = get("--scene", "cornell");
    let spp: usize = get("--spp", "256").parse().expect("--spp");
    let width: usize = get("--size", "512").parse().expect("--size");
    let height: usize = get("--height", &width.to_string()).parse().expect("--height");
    let out = get("--out", &format!("{name}.png"));
    let exposure: f64 = get("--exposure", "1.0").parse().expect("--exposure");
    let seed: u64 = get("--seed", "1").parse().expect("--seed");
    let mode = if args.iter().any(|a| a == "--naive") { render::Mode::Naive } else { render::Mode::Mis };
    let scene = scenes::by_name(&name, width as f64 / height as f64).unwrap_or_else(|| panic!("unknown scene {name}"));
    let (img, stats) = render::render(&scene, width, height, spp, mode, seed);
    png::save(&img, exposure, &out).expect("write image");
    println!(
        "{name}: {width}x{height}, {spp} spp, {:?}: {:.1} s, {:.2} M samples/s -> {out}",
        mode,
        stats.seconds,
        stats.samples as f64 / stats.seconds / 1e6
    );
}
