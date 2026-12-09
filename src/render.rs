//! The integrator: estimating the light arriving along a camera ray by following random paths.

use crate::material::Material;
use crate::math::*;
use crate::scene::Scene;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    /// Follow the BSDF only; light is found when a path happens to hit it.
    Naive,
    /// Also aim a shadow ray at a light at every bounce, and combine the two strategies with
    /// multiple importance sampling (Veach 1997, power heuristic).
    Mis,
}

pub const MAX_DEPTH: usize = 256;

/// Radiance arriving along `ray` (one sample).
pub fn radiance(scene: &Scene, mut ray: Ray, rng: &mut Rng, mode: Mode) -> Vec3 {
    let mut l = Vec3::ZERO;
    let mut beta = Vec3::ONE;
    let mut prev_pdf = 0.0;
    let mut prev_delta = true;
    let mut prev_p = ray.origin;
    for depth in 0..MAX_DEPTH {
        let Some(hit) = scene.intersect(&ray) else {
            l += beta * scene.environment;
            break;
        };
        let mat = *scene.material(hit.prim);
        if let Material::Emissive { radiance: le } = mat {
            if hit.front {
                let w = if depth == 0 || prev_delta || mode == Mode::Naive {
                    1.0
                } else {
                    power_heuristic(prev_pdf, scene.light_pdf(hit.prim, prev_p, &hit))
                };
                l += beta * le * w;
            }
            break;
        }
        let frame = Frame::new(hit.n);
        let wo = frame.to_local(-ray.dir);

        if mode == Mode::Mis && !mat.is_delta() {
            if let Some(ls) = scene.sample_light(hit.p, rng) {
                let wi = frame.to_local(ls.wi);
                if wi.z > 0.0 {
                    let f = mat.eval(wo, wi);
                    if !f.is_black() && !scene.occluded(hit.p, ls.wi, ls.dist) {
                        let w = power_heuristic(ls.pdf, mat.pdf(wo, wi));
                        l += beta * f * ls.radiance * (wi.z * w / ls.pdf);
                    }
                }
            }
        }

        let Some(s) = mat.sample(wo, hit.front, rng) else { break };
        beta *= s.weight;
        if beta.is_black() {
            break;
        }
        prev_pdf = s.pdf;
        prev_delta = s.delta;
        prev_p = hit.p;
        ray = Ray::new(hit.p, frame.to_world(s.wi));

        // Russian roulette: end dim paths at random, boosting the survivors so the estimate stays unbiased
        if depth >= 3 {
            let q = (1.0 - beta.max_component()).max(0.05);
            if rng.f64() < q {
                break;
            }
            beta = beta / (1.0 - q);
        }
    }
    l
}

pub struct Image {
    pub width: usize,
    pub height: usize,
    /// Linear radiance, row-major from the top-left.
    pub pixels: Vec<Vec3>,
}

pub struct RenderStats {
    pub seconds: f64,
    pub samples: u64,
}

/// Render with `spp` samples per pixel on all cores. Each pixel has its own random stream, so the result does not
/// depend on the number of threads.
pub fn render(scene: &Scene, width: usize, height: usize, spp: usize, mode: Mode, seed: u64) -> (Image, RenderStats) {
    let start = Instant::now();
    let mut pixels = vec![Vec3::ZERO; width * height];
    let next_row = AtomicUsize::new(0);
    let threads = std::thread::available_parallelism().map_or(4, |n| n.get());
    let rows: Vec<std::sync::Mutex<Option<Vec<Vec3>>>> = (0..height).map(|_| std::sync::Mutex::new(None)).collect();
    std::thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| {
                loop {
                    let y = next_row.fetch_add(1, Ordering::Relaxed);
                    if y >= height {
                        break;
                    }
                    let mut row = vec![Vec3::ZERO; width];
                    for (x, px) in row.iter_mut().enumerate() {
                        let mut rng = Rng::new(seed, (y * width + x) as u64);
                        let mut sum = Vec3::ZERO;
                        for _ in 0..spp {
                            let s = (x as f64 + rng.f64()) / width as f64;
                            let t = 1.0 - (y as f64 + rng.f64()) / height as f64;
                            let c = radiance(scene, scene.camera.ray(s, t), &mut rng, mode);
                            if c.is_finite() {
                                sum += c;
                            }
                        }
                        *px = sum / spp as f64;
                    }
                    *rows[y].lock().unwrap() = Some(row);
                }
            });
        }
    });
    for (y, r) in rows.into_iter().enumerate() {
        let row = r.into_inner().unwrap().unwrap();
        pixels[y * width..(y + 1) * width].copy_from_slice(&row);
    }
    let stats = RenderStats { seconds: start.elapsed().as_secs_f64(), samples: (width * height * spp) as u64 };
    (Image { width, height, pixels }, stats)
}

impl Image {
    pub fn mean(&self) -> Vec3 {
        self.pixels.iter().fold(Vec3::ZERO, |a, &p| a + p) / self.pixels.len() as f64
    }

    /// Root-mean-square difference from another image (averaged over channels).
    pub fn rmse(&self, other: &Image) -> f64 {
        let s: f64 = self.pixels.iter().zip(&other.pixels).map(|(a, b)| (*a - *b).length_squared() / 3.0).sum();
        (s / self.pixels.len() as f64).sqrt()
    }
}
