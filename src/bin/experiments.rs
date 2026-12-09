//! Reproduces every number and image in the README. Run with:
//!
//!     cargo run --release --bin experiments
//!
//! Writes results/results.json, results/*.png and results/convergence.svg. Takes about ten minutes on 8 cores.

use path_tracer::geometry::{Bvh, Shape};
use path_tracer::material::Material;
use path_tracer::math::*;
use path_tracer::render::{self, Image, Mode};
use path_tracer::{png, scenes};
use std::fmt::Write as _;
use std::time::Instant;

fn mean_and_se(values: &[f64]) -> (f64, f64) {
    let n = values.len() as f64;
    let m = values.iter().sum::<f64>() / n;
    let var = values.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / (n - 1.0);
    (m, (var / n).sqrt())
}

fn furnace(json: &mut String) {
    println!("\n== White furnace: a sphere in a uniform environment of radiance 1 ==");
    let cases: Vec<(&str, Material, Option<f64>)> = vec![
        ("diffuse, albedo 1", Material::Diffuse { albedo: Vec3::ONE }, Some(1.0)),
        ("diffuse, albedo 0.5", Material::Diffuse { albedo: Vec3::splat(0.5) }, Some(0.5)),
        ("glass, n = 1.5", Material::Dielectric { ior: 1.5 }, Some(1.0)),
        ("mirror, F0 = 1", Material::Conductor { f0: Vec3::ONE, roughness: 0.0 }, Some(1.0)),
        ("rough metal F0 = 1, roughness 0.2", Material::Conductor { f0: Vec3::ONE, roughness: 0.2 }, None),
        ("rough metal F0 = 1, roughness 0.5", Material::Conductor { f0: Vec3::ONE, roughness: 0.5 }, None),
        ("rough metal F0 = 1, roughness 0.8", Material::Conductor { f0: Vec3::ONE, roughness: 0.8 }, None),
        ("rough metal F0 = 1, roughness 1.0", Material::Conductor { f0: Vec3::ONE, roughness: 1.0 }, None),
    ];
    json.push_str("\"furnace\": [");
    for (k, (name, m, expect)) in cases.into_iter().enumerate() {
        let scene = scenes::furnace(m);
        let (img, _) = render::render(&scene, 64, 64, 256, Mode::Mis, 7);
        let vals: Vec<f64> = img.pixels.iter().map(|p| p.mean()).collect();
        let (mean, se) = mean_and_se(&vals);
        let e = expect.map_or("energy is lost".to_string(), |e| format!("exact {e}"));
        println!("  {name:36} {mean:.5} +- {se:.5}   ({e})");
        let _ = write!(json, "{}{{\"case\": \"{name}\", \"mean\": {mean}, \"se\": {se}, \"exact\": {}}}", if k > 0 { ", " } else { "" },
                       expect.map_or("null".into(), |e| e.to_string()));
    }
    json.push_str("],\n");
}

fn analytic(json: &mut String) {
    println!("\n== Diffuse floor under a spherical light ==");
    let (albedo, le, r, d) = (0.8, 10.0, 0.5, 2.0);
    let exact = albedo * le * (r / d) * (r / d);
    let scene = scenes::sphere_light_over_plane(albedo, le, r, d);
    let ray = scene.camera.ray(0.5, 0.5);
    let n = 2_000_000;
    json.push_str(&format!("\"analytic\": {{\"exact\": {exact}, \"samples\": {n}"));
    for mode in [Mode::Naive, Mode::Mis] {
        let mut rng = Rng::new(3, 1);
        let vals: Vec<f64> = (0..n).map(|_| render::radiance(&scene, ray, &mut rng, mode).mean()).collect();
        let (m, se) = mean_and_se(&vals);
        let sd = se * (n as f64).sqrt();
        println!("  {mode:?}: {m:.5} +- {se:.5} (exact {exact}), {:.1} standard errors off; per-sample sd {sd:.3}", (m - exact) / se);
        let _ = write!(json, ", \"{mode:?}\": {{\"mean\": {m}, \"se\": {se}, \"sample_sd\": {sd}}}");
    }
    json.push_str("},\n");
}

fn convergence(json: &mut String) -> (Vec<(usize, f64, f64)>, Vec<(usize, f64, f64)>) {
    println!("\n== Cornell box: error against a reference ==");
    let (w, h) = (256, 256);
    let scene = scenes::cornell(1.0);
    let ref_spp = 16384;
    let (reference, st) = render::render(&scene, w, h, ref_spp, Mode::Mis, 1000);
    println!("  reference: {ref_spp} spp in {:.0} s ({:.2} M samples/s)", st.seconds, st.samples as f64 / st.seconds / 1e6);
    let mut rows = [vec![], vec![]];
    let spps = [1, 4, 16, 64, 256, 1024];
    json.push_str(&format!("\"convergence\": {{\"reference_spp\": {ref_spp}, \"size\": {w}"));
    let mut means = [Vec3::ZERO; 2];
    for (mi, mode) in [Mode::Naive, Mode::Mis].into_iter().enumerate() {
        let _ = write!(json, ", \"{mode:?}\": [");
        for (k, &spp) in spps.iter().enumerate() {
            let (img, st) = render::render(&scene, w, h, spp, mode, 1 + spp as u64);
            let rmse = img.rmse(&reference);
            rows[mi].push((spp, rmse, st.seconds));
            if spp == 1024 {
                means[mi] = img.mean();
            }
            println!("  {mode:?} {spp:5} spp: RMSE {rmse:.5}  ({:.2} s)", st.seconds);
            let _ = write!(json, "{}{{\"spp\": {spp}, \"rmse\": {rmse}, \"seconds\": {}}}", if k > 0 { ", " } else { "" }, st.seconds);
        }
        json.push(']');
    }
    // slope of log RMSE against log spp, and the efficiency ratio
    let slope = |r: &Vec<(usize, f64, f64)>| {
        let xs: Vec<f64> = r.iter().map(|x| (x.0 as f64).ln()).collect();
        let ys: Vec<f64> = r.iter().map(|x| x.1.ln()).collect();
        let (mx, my) = (xs.iter().sum::<f64>() / xs.len() as f64, ys.iter().sum::<f64>() / ys.len() as f64);
        xs.iter().zip(&ys).map(|(x, y)| (x - mx) * (y - my)).sum::<f64>() / xs.iter().map(|x| (x - mx) * (x - mx)).sum::<f64>()
    };
    let (sn, sm) = (slope(&rows[0]), slope(&rows[1]));
    let eff = |r: &(usize, f64, f64)| 1.0 / (r.1 * r.1 * r.2);
    let gain_time = eff(&rows[1][4]) / eff(&rows[0][4]);
    let gain_spp = (rows[0][4].1 / rows[1][4].1).powi(2);
    let ref_mean = reference.mean();
    let bias = (means[0].mean() - ref_mean.mean()) / ref_mean.mean();
    println!("  slopes of log(RMSE) vs log(spp): naive {sn:.3}, MIS {sm:.3} (Monte Carlo: -0.5)");
    println!("  at 256 spp MIS needs {gain_spp:.1}x fewer samples and {gain_time:.1}x less time for the same error");
    println!("  mean image brightness, naive 1024 spp vs reference: {:+.3}%", 100.0 * bias);
    let _ = write!(json, ", \"slope_naive\": {sn}, \"slope_mis\": {sm}, \"gain_samples\": {gain_spp}, \"gain_time\": {gain_time}, \"naive_mean_bias\": {bias}}},\n");
    png::save(&reference, 1.0, "results/cornell_reference_256.png").unwrap();
    (rows[0].clone(), rows[1].clone())
}

fn side_by_side(json: &mut String) {
    let scene = scenes::cornell(1.0);
    let (a, _) = render::render(&scene, 320, 320, 16, Mode::Naive, 5);
    let (b, _) = render::render(&scene, 320, 320, 16, Mode::Mis, 5);
    let gap = 8;
    let w = 2 * 320 + gap;
    let mut px = vec![Vec3::ONE; w * 320];
    for y in 0..320 {
        for x in 0..320 {
            px[y * w + x] = a.pixels[y * 320 + x];
            px[y * w + 320 + gap + x] = b.pixels[y * 320 + x];
        }
    }
    png::save(&Image { width: w, height: 320, pixels: px }, 1.0, "results/naive_vs_mis.png").unwrap();
    let _ = json;
}

fn bvh(json: &mut String) {
    println!("\n== BVH: closest-hit queries on random triangle soups ==");
    json.push_str("\"bvh\": [");
    for (k, &n) in [1_000usize, 10_000, 100_000, 1_000_000].iter().enumerate() {
        let mut rng = Rng::new(n as u64, 9);
        let shapes: Vec<Shape> = (0..n)
            .map(|_| {
                let c = v3(rng.f64(), rng.f64(), rng.f64()) * 100.0;
                let s = 100.0 / (n as f64).cbrt();
                let mut p = || c + v3(rng.f64() - 0.5, rng.f64() - 0.5, rng.f64() - 0.5) * s;
                Shape::Triangle { v0: p(), v1: p(), v2: p() }
            })
            .collect();
        let t = Instant::now();
        let bvh = Bvh::build(&shapes);
        let build = t.elapsed().as_secs_f64();
        let rays: Vec<Ray> = (0..200_000)
            .map(|_| Ray::new(v3(rng.f64(), rng.f64(), rng.f64()) * 100.0, uniform_sphere(rng.f64(), rng.f64())))
            .collect();
        let t = Instant::now();
        let hits = rays.iter().filter(|r| bvh.traverse(&shapes, r, 1e-9, f64::INFINITY, false).is_some()).count();
        let rate = rays.len() as f64 / t.elapsed().as_secs_f64();
        let brute = if n <= 10_000 {
            let few = &rays[..2000];
            let t = Instant::now();
            let mut c = 0;
            for r in few {
                let mut best = f64::INFINITY;
                for s in &shapes {
                    if let Some((tt, _)) = s.intersect(r, 1e-9, best) {
                        best = tt;
                    }
                }
                c += best.is_finite() as usize;
            }
            std::hint::black_box(c);
            Some(few.len() as f64 / t.elapsed().as_secs_f64())
        } else {
            None
        };
        println!(
            "  {n:>9} triangles: build {build:.3} s, {} nodes, {:.2} M rays/s on one core{} ({:.0}% hit)",
            bvh.node_count(),
            rate / 1e6,
            brute.map_or(String::new(), |b| format!(", brute force {:.4} M rays/s ({:.0}x slower)", b / 1e6, rate / b)),
            100.0 * hits as f64 / rays.len() as f64
        );
        let _ = write!(json, "{}{{\"triangles\": {n}, \"build_seconds\": {build}, \"nodes\": {}, \"rays_per_second\": {rate}, \"brute_rays_per_second\": {}}}",
                       if k > 0 { ", " } else { "" }, bvh.node_count(), brute.map_or("null".into(), |b| b.to_string()));
    }
    json.push_str("],\n");
}

fn svg(naive: &[(usize, f64, f64)], mis: &[(usize, f64, f64)]) -> String {
    let (w, h, l, r, t, b) = (560.0, 380.0, 70.0, 20.0, 30.0, 50.0);
    let all: Vec<f64> = naive.iter().chain(mis).map(|x| x.1).collect();
    let (ymin, ymax) = (all.iter().cloned().fold(f64::INFINITY, f64::min).log10().floor(), all.iter().cloned().fold(0.0, f64::max).log10().ceil());
    let (xmin, xmax) = (0.0, (1024f64).log10());
    let px = |s: f64| l + (s.log10() - xmin) / (xmax - xmin) * (w - l - r);
    let py = |e: f64| t + (ymax - e.log10()) / (ymax - ymin) * (h - t - b);
    let mut s = format!("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" font-family=\"sans-serif\" font-size=\"12\">\n<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n");
    for k in (ymin as i32)..=(ymax as i32) {
        let y = py(10f64.powi(k));
        let _ = writeln!(s, "<line x1=\"{l}\" x2=\"{}\" y1=\"{y}\" y2=\"{y}\" stroke=\"#ddd\"/><text x=\"{}\" y=\"{}\" text-anchor=\"end\">1e{k}</text>", w - r, l - 6.0, y + 4.0);
    }
    for spp in [1, 4, 16, 64, 256, 1024] {
        let x = px(spp as f64);
        let _ = writeln!(s, "<line x1=\"{x}\" x2=\"{x}\" y1=\"{t}\" y2=\"{}\" stroke=\"#ddd\"/><text x=\"{x}\" y=\"{}\" text-anchor=\"middle\">{spp}</text>", h - b, h - b + 16.0);
    }
    let line = |pts: &[(usize, f64, f64)], color: &str, dash: &str| {
        let d: Vec<String> = pts.iter().map(|p| format!("{:.1},{:.1}", px(p.0 as f64), py(p.1))).collect();
        let mut o = format!("<polyline fill=\"none\" stroke=\"{color}\" stroke-width=\"2\" {dash} points=\"{}\"/>\n", d.join(" "));
        for p in pts {
            let _ = writeln!(o, "<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"3\" fill=\"{color}\"/>", px(p.0 as f64), py(p.1));
        }
        o
    };
    s += &line(naive, "#d1495b", "");
    s += &line(mis, "#2e86ab", "");
    let ideal: Vec<(usize, f64, f64)> = [1usize, 1024].iter().map(|&n| (n, mis[0].1 / (n as f64).sqrt(), 0.0)).collect();
    s += &line(&ideal, "#999", "stroke-dasharray=\"5,4\"");
    let _ = writeln!(s, "<text x=\"{}\" y=\"{}\" text-anchor=\"middle\">samples per pixel</text>", (l + w - r) / 2.0, h - 12.0);
    let _ = writeln!(s, "<text transform=\"translate(18,{}) rotate(-90)\" text-anchor=\"middle\">RMS error vs reference</text>", (t + h - b) / 2.0);
    let _ = writeln!(s, "<text x=\"{}\" y=\"20\" text-anchor=\"middle\" font-size=\"13\">Cornell box, 256x256</text>", (l + w - r) / 2.0);
    let lx = w - r - 190.0;
    for (i, (c, name)) in [("#d1495b", "BSDF sampling only"), ("#2e86ab", "light sampling + MIS"), ("#999", "1/sqrt(spp)")].iter().enumerate() {
        let y = t + 14.0 + 18.0 * i as f64;
        let _ = writeln!(s, "<line x1=\"{lx}\" x2=\"{}\" y1=\"{y}\" y2=\"{y}\" stroke=\"{c}\" stroke-width=\"2\"/><text x=\"{}\" y=\"{}\">{name}</text>", lx + 24.0, lx + 30.0, y + 4.0);
    }
    s + "</svg>\n"
}

fn hero_images(json: &mut String) {
    println!("\n== Final images ==");
    json.push_str("\"images\": [");
    let jobs: [(&str, usize, usize, usize, f64); 3] =
        [("cornell", 512, 512, 4096, 1.0), ("cornell-spheres", 512, 512, 4096, 1.0), ("materials", 960, 540, 2048, 1.0)];
    for (k, (name, w, h, spp, exposure)) in jobs.into_iter().enumerate() {
        let scene = scenes::by_name(name, w as f64 / h as f64).unwrap();
        let (img, st) = render::render(&scene, w, h, spp, Mode::Mis, 42);
        png::save(&img, exposure, &format!("results/{name}.png")).unwrap();
        let rate = st.samples as f64 / st.seconds / 1e6;
        println!("  {name}: {w}x{h}, {spp} spp, {} primitives, {:.0} s ({rate:.2} M samples/s)", scene.shapes.len(), st.seconds);
        let _ = write!(json, "{}{{\"scene\": \"{name}\", \"width\": {w}, \"height\": {h}, \"spp\": {spp}, \"seconds\": {}, \"msamples_per_second\": {rate}}}",
                       if k > 0 { ", " } else { "" }, st.seconds);
    }
    json.push_str("]\n");
}

fn main() {
    std::fs::create_dir_all("results").unwrap();
    let start = Instant::now();
    let mut json = String::from("{\n");
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    let _ = writeln!(json, "\"threads\": {threads},");
    furnace(&mut json);
    analytic(&mut json);
    let (naive, mis) = convergence(&mut json);
    std::fs::write("results/convergence.svg", svg(&naive, &mis)).unwrap();
    side_by_side(&mut json);
    bvh(&mut json);
    hero_images(&mut json);
    json.push_str("}\n");
    std::fs::write("results/results.json", json).unwrap();
    println!("\ndone in {:.0} s on {threads} threads", start.elapsed().as_secs_f64());
}
