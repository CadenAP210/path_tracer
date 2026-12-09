//! A scene: shapes with materials, a BVH over them, the list of lights, an environment and a camera.

use crate::geometry::*;
use crate::material::Material;
use crate::math::*;
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug)]
pub struct Camera {
    pub origin: Vec3,
    lower_left: Vec3,
    horizontal: Vec3,
    vertical: Vec3,
}

impl Camera {
    /// Pinhole camera. vfov in degrees.
    pub fn look_at(origin: Vec3, target: Vec3, up: Vec3, vfov: f64, aspect: f64) -> Camera {
        let h = (vfov.to_radians() / 2.0).tan();
        let w = (origin - target).normalize();
        let u = up.cross(w).normalize();
        let v = w.cross(u);
        let horizontal = u * (2.0 * h * aspect);
        let vertical = v * (2.0 * h);
        Camera { origin, lower_left: origin - horizontal / 2.0 - vertical / 2.0 - w, horizontal, vertical }
    }

    /// Ray through image coordinates (s, t) in [0, 1]^2, t = 0 at the bottom.
    pub fn ray(&self, s: f64, t: f64) -> Ray {
        Ray::new(self.origin, (self.lower_left + self.horizontal * s + self.vertical * t - self.origin).normalize())
    }
}

pub struct LightSample {
    pub wi: Vec3,
    pub dist: f64,
    pub radiance: Vec3,
    /// Solid-angle pdf, including the probability of having picked this light.
    pub pdf: f64,
}

pub struct Scene {
    pub shapes: Vec<Shape>,
    pub materials: Vec<Material>,
    pub prim_material: Vec<usize>,
    /// Background radiance seen by rays that escape (uniform in all directions).
    pub environment: Vec3,
    pub camera: Camera,
    bvh: Bvh,
    lights: Vec<usize>,
    light_cdf: Vec<f64>,
    light_prob: Vec<f64>, // per primitive (0 if not a light)
}

impl Scene {
    pub fn new(shapes: Vec<Shape>, prim_material: Vec<usize>, materials: Vec<Material>, environment: Vec3, camera: Camera) -> Scene {
        let bvh = Bvh::build(&shapes);
        // lights are picked in proportion to their power (area x luminance)
        let mut lights = vec![];
        let mut power = vec![];
        for (i, s) in shapes.iter().enumerate() {
            if let Material::Emissive { radiance } = materials[prim_material[i]] {
                if !radiance.is_black() {
                    lights.push(i);
                    power.push(s.area() * radiance.luminance().max(1e-12));
                }
            }
        }
        let total: f64 = power.iter().sum();
        let mut light_cdf = vec![];
        let mut acc = 0.0;
        let mut light_prob = vec![0.0; shapes.len()];
        for (k, &i) in lights.iter().enumerate() {
            acc += power[k] / total;
            light_cdf.push(acc);
            light_prob[i] = power[k] / total;
        }
        Scene { shapes, materials, prim_material, environment, camera, bvh, lights, light_cdf, light_prob }
    }

    pub fn intersect(&self, ray: &Ray) -> Option<Hit> {
        let (prim, t, n) = self.bvh.traverse(&self.shapes, ray, 1e-7, f64::INFINITY, false)?;
        let front = n.dot(ray.dir) < 0.0;
        Some(Hit { t, p: ray.at(t), n: if front { n } else { -n }, front, prim })
    }

    pub fn occluded(&self, origin: Vec3, dir: Vec3, dist: f64) -> bool {
        self.bvh.traverse(&self.shapes, &Ray::new(origin, dir), 1e-7, dist * (1.0 - 1e-7), true).is_some()
    }

    pub fn material(&self, prim: usize) -> &Material {
        &self.materials[self.prim_material[prim]]
    }

    pub fn has_lights(&self) -> bool {
        !self.lights.is_empty()
    }

    pub fn light_count(&self) -> usize {
        self.lights.len()
    }

    pub fn bvh_nodes(&self) -> usize {
        self.bvh.node_count()
    }

    /// Pick a point on a light as seen from `p`.
    pub fn sample_light(&self, p: Vec3, rng: &mut Rng) -> Option<LightSample> {
        if self.lights.is_empty() {
            return None;
        }
        let u = rng.f64();
        let k = self.light_cdf.partition_point(|&c| c < u).min(self.lights.len() - 1);
        let prim = self.lights[k];
        let sel = self.light_prob[prim];
        let radiance = match self.material(prim) {
            Material::Emissive { radiance } => *radiance,
            _ => unreachable!(),
        };
        match self.shapes[prim] {
            Shape::Sphere { center, radius } => {
                let to_c = center - p;
                let d2 = to_c.length_squared();
                if d2 <= radius * radius {
                    return None; // inside the light: nothing sensible to sample
                }
                let sin2 = radius * radius / d2;
                let cos_max = (1.0 - sin2).max(0.0).sqrt();
                let frame = Frame::new(to_c / d2.sqrt());
                let wi = frame.to_world(uniform_cone(rng.f64(), rng.f64(), cos_max));
                let (t, _) = self.shapes[prim].intersect(&Ray::new(p, wi), 1e-9, f64::INFINITY)?;
                Some(LightSample { wi, dist: t, radiance, pdf: sel / (2.0 * PI * (1.0 - cos_max)) })
            }
            Shape::Triangle { v0, v1, v2 } => {
                let (b1, b2) = uniform_triangle(rng.f64(), rng.f64());
                let q = v0 * (1.0 - b1 - b2) + v1 * b1 + v2 * b2;
                let n = (v1 - v0).cross(v2 - v0);
                let area = 0.5 * n.length();
                let n = n.normalize();
                let d = q - p;
                let dist2 = d.length_squared();
                let dist = dist2.sqrt();
                let wi = d / dist;
                let cos_l = -wi.dot(n);
                if cos_l <= 0.0 {
                    return None; // we are behind this one-sided light
                }
                Some(LightSample { wi, dist, radiance, pdf: sel * dist2 / (cos_l * area) })
            }
        }
    }

    /// The pdf sample_light would have used to pick the direction from `p` that hit light `prim` at `hit`.
    pub fn light_pdf(&self, prim: usize, p: Vec3, hit: &Hit) -> f64 {
        let sel = self.light_prob[prim];
        if sel == 0.0 {
            return 0.0;
        }
        match self.shapes[prim] {
            Shape::Sphere { center, radius } => {
                let d2 = (center - p).length_squared();
                if d2 <= radius * radius {
                    return 0.0;
                }
                let cos_max = (1.0 - radius * radius / d2).max(0.0).sqrt();
                sel / (2.0 * PI * (1.0 - cos_max))
            }
            Shape::Triangle { .. } => {
                let d = hit.p - p;
                let dist2 = d.length_squared();
                let cos_l = (d / dist2.sqrt()).dot(hit.n).abs();
                if cos_l <= 0.0 { 0.0 } else { sel * dist2 / (cos_l * self.shapes[prim].area()) }
            }
        }
    }
}

/// Build scenes conveniently.
#[derive(Default)]
pub struct SceneBuilder {
    pub shapes: Vec<Shape>,
    pub prim_material: Vec<usize>,
    pub materials: Vec<Material>,
}

impl SceneBuilder {
    pub fn material(&mut self, m: Material) -> usize {
        self.materials.push(m);
        self.materials.len() - 1
    }
    pub fn add(&mut self, s: Shape, m: usize) {
        self.shapes.push(s);
        self.prim_material.push(m);
    }
    pub fn sphere(&mut self, center: Vec3, radius: f64, m: usize) {
        self.add(Shape::Sphere { center, radius }, m);
    }
    pub fn triangle(&mut self, v0: Vec3, v1: Vec3, v2: Vec3, m: usize) {
        self.add(Shape::Triangle { v0, v1, v2 }, m);
    }
    /// Quad a-b-c-d (counter-clockwise when seen from the front).
    pub fn quad(&mut self, a: Vec3, b: Vec3, c: Vec3, d: Vec3, m: usize) {
        self.triangle(a, b, c, m);
        self.triangle(a, c, d, m);
    }
    pub fn build(self, environment: Vec3, camera: Camera) -> Scene {
        Scene::new(self.shapes, self.prim_material, self.materials, environment, camera)
    }
}
