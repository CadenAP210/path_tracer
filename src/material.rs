//! Materials: how light scatters at a surface (BSDFs), evaluated in a local frame where +z is the normal.

use crate::math::*;
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug)]
pub enum Material {
    /// Lambertian: scatters equally in all directions. f = albedo / pi.
    Diffuse { albedo: Vec3 },
    /// Metal with GGX microfacets and Schlick's Fresnel. roughness = 0 is a perfect mirror.
    Conductor { f0: Vec3, roughness: f64 },
    /// Smooth glass (or water...) with exact Fresnel reflection and refraction.
    Dielectric { ior: f64 },
    /// A light: emits `radiance` from its front side and absorbs everything.
    Emissive { radiance: Vec3 },
}

pub struct Sample {
    pub wi: Vec3,
    /// f * |cos(theta_i)| / pdf: what the path throughput is multiplied by.
    pub weight: Vec3,
    pub pdf: f64,
    pub delta: bool,
}

/// Unpolarized Fresnel reflectance for a dielectric interface. eta = n_transmitted / n_incident.
pub fn fresnel_dielectric(cos_i: f64, eta: f64) -> f64 {
    let sin2_t = (1.0 - cos_i * cos_i) / (eta * eta);
    if sin2_t >= 1.0 {
        return 1.0; // total internal reflection
    }
    let cos_t = (1.0 - sin2_t).sqrt();
    let rs = (cos_i - eta * cos_t) / (cos_i + eta * cos_t);
    let rp = (eta * cos_i - cos_t) / (eta * cos_i + cos_t);
    0.5 * (rs * rs + rp * rp)
}

fn schlick(f0: Vec3, cos: f64) -> Vec3 {
    let m = (1.0 - cos).clamp(0.0, 1.0).powi(5);
    f0 + (Vec3::ONE - f0) * m
}

// ---------------------------------------------------------------------- GGX (Trowbridge-Reitz)

fn ggx_d(m: Vec3, a: f64) -> f64 {
    let a2 = a * a;
    let c2 = m.z * m.z;
    let t = c2 * (a2 - 1.0) + 1.0;
    a2 / (PI * t * t)
}

fn ggx_lambda(w: Vec3, a: f64) -> f64 {
    let c2 = w.z * w.z;
    let t2 = (1.0 - c2).max(0.0) / c2;
    0.5 * (-1.0 + (1.0 + a * a * t2).sqrt())
}

fn ggx_g1(w: Vec3, a: f64) -> f64 {
    1.0 / (1.0 + ggx_lambda(w, a))
}

fn ggx_g2(wo: Vec3, wi: Vec3, a: f64) -> f64 {
    1.0 / (1.0 + ggx_lambda(wo, a) + ggx_lambda(wi, a))
}

/// Sample a microfacet normal from the distribution of normals visible from wo (Heitz 2018).
fn ggx_sample_visible(wo: Vec3, a: f64, u1: f64, u2: f64) -> Vec3 {
    let vh = v3(a * wo.x, a * wo.y, wo.z).normalize();
    let lensq = vh.x * vh.x + vh.y * vh.y;
    let t1 = if lensq > 0.0 { v3(-vh.y, vh.x, 0.0) / lensq.sqrt() } else { v3(1.0, 0.0, 0.0) };
    let t2 = vh.cross(t1);
    let r = u1.sqrt();
    let phi = 2.0 * PI * u2;
    let p1 = r * phi.cos();
    let s = 0.5 * (1.0 + vh.z);
    let p2 = (1.0 - s) * (1.0 - p1 * p1).max(0.0).sqrt() + s * r * phi.sin();
    let nh = t1 * p1 + t2 * p2 + vh * (1.0 - p1 * p1 - p2 * p2).max(0.0).sqrt();
    v3(a * nh.x, a * nh.y, nh.z.max(1e-9)).normalize()
}

fn ggx_pdf(wo: Vec3, wi: Vec3, a: f64) -> f64 {
    let m = (wo + wi).normalize();
    // visible-normal pdf D_v(m) = G1(wo) max(0, wo.m) D(m) / cos(wo), times the reflection Jacobian 1 / (4 wo.m)
    ggx_g1(wo, a) * ggx_d(m, a) / (4.0 * wo.z)
}

impl Material {
    pub fn is_emissive(&self) -> bool {
        matches!(self, Material::Emissive { .. })
    }

    /// True when scattering is a delta function (no light sampling possible).
    pub fn is_delta(&self) -> bool {
        match *self {
            Material::Dielectric { .. } => true,
            Material::Conductor { roughness, .. } => roughness < 1e-3,
            _ => false,
        }
    }

    fn alpha(roughness: f64) -> f64 {
        (roughness * roughness).max(1e-4)
    }

    /// BSDF value f(wo, wi) for non-delta materials. wo and wi in the local frame (wo.z > 0).
    pub fn eval(&self, wo: Vec3, wi: Vec3) -> Vec3 {
        if wi.z <= 0.0 || wo.z <= 0.0 {
            return Vec3::ZERO;
        }
        match *self {
            Material::Diffuse { albedo } => albedo / PI,
            Material::Conductor { f0, roughness } => {
                let a = Self::alpha(roughness);
                let m = (wo + wi).normalize();
                schlick(f0, wi.dot(m)) * (ggx_d(m, a) * ggx_g2(wo, wi, a) / (4.0 * wo.z * wi.z))
            }
            _ => Vec3::ZERO,
        }
    }

    /// Solid-angle pdf with which `sample` picks wi. Zero for delta materials.
    pub fn pdf(&self, wo: Vec3, wi: Vec3) -> f64 {
        if wi.z <= 0.0 || wo.z <= 0.0 || self.is_delta() {
            return 0.0;
        }
        match *self {
            Material::Diffuse { .. } => wi.z / PI,
            Material::Conductor { roughness, .. } => ggx_pdf(wo, wi, Self::alpha(roughness)),
            _ => 0.0,
        }
    }

    /// Sample an incoming direction. `front` says whether wo is on the outside of the surface (for glass).
    pub fn sample(&self, wo: Vec3, front: bool, rng: &mut Rng) -> Option<Sample> {
        match *self {
            Material::Diffuse { albedo } => {
                let wi = cosine_hemisphere(rng.f64(), rng.f64());
                Some(Sample { wi, weight: albedo, pdf: wi.z / PI, delta: false })
            }
            Material::Conductor { f0, roughness } => {
                if roughness < 1e-3 {
                    let wi = v3(-wo.x, -wo.y, wo.z);
                    return Some(Sample { wi, weight: schlick(f0, wo.z), pdf: 0.0, delta: true });
                }
                let a = Self::alpha(roughness);
                let m = ggx_sample_visible(wo, a, rng.f64(), rng.f64());
                let wi = wo.reflect(m);
                if wi.z <= 0.0 {
                    return None;
                }
                // f cos / pdf simplifies to F G2 / G1(wo)
                let weight = schlick(f0, wi.dot(m)) * (ggx_g2(wo, wi, a) / ggx_g1(wo, a));
                Some(Sample { wi, weight, pdf: ggx_pdf(wo, wi, a), delta: false })
            }
            Material::Dielectric { ior } => {
                let eta = if front { ior } else { 1.0 / ior }; // n_transmitted / n_incident
                let cos_i = wo.z;
                let f = fresnel_dielectric(cos_i, eta);
                if rng.f64() < f {
                    Some(Sample { wi: v3(-wo.x, -wo.y, wo.z), weight: Vec3::ONE, pdf: 0.0, delta: true })
                } else {
                    let sin2_t = (1.0 - cos_i * cos_i) / (eta * eta);
                    let cos_t = (1.0 - sin2_t).sqrt();
                    let wi = v3(-wo.x / eta, -wo.y / eta, -cos_t);
                    // radiance is compressed into a smaller solid angle when it enters a denser medium
                    Some(Sample { wi, weight: Vec3::splat(1.0 / (eta * eta)), pdf: 0.0, delta: true })
                }
            }
            Material::Emissive { .. } => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fresnel_known_values() {
        // normal incidence: ((n - 1) / (n + 1))^2 = 0.04 for n = 1.5
        assert!((fresnel_dielectric(1.0, 1.5) - 0.04).abs() < 1e-12);
        // Brewster angle: p-polarized reflection vanishes, so R = rs^2 / 2
        let tb = 1.5f64.atan();
        let ci = tb.cos();
        let ct = (1.0 - (1.0 - ci * ci) / 2.25).sqrt();
        let rs = (ci - 1.5 * ct) / (ci + 1.5 * ct);
        assert!((fresnel_dielectric(ci, 1.5) - 0.5 * rs * rs).abs() < 1e-12);
        // total internal reflection from inside glass past the critical angle (41.8 degrees)
        assert_eq!(fresnel_dielectric(40f64.to_radians().cos(), 1.0 / 1.5) < 1.0, true);
        assert_eq!(fresnel_dielectric(43f64.to_radians().cos(), 1.0 / 1.5), 1.0);
    }

    #[test]
    fn ggx_distribution_is_normalized() {
        // integral of D(m) cos(theta_m) over the hemisphere is 1
        for &a in &[0.05, 0.3, 0.8] {
            let n = 400_000;
            let mut rng = Rng::new(5, 1);
            let mut sum = 0.0;
            for _ in 0..n {
                let m = uniform_sphere(rng.f64(), rng.f64());
                if m.z > 0.0 {
                    sum += ggx_d(m, a) * m.z * 4.0 * PI;
                }
            }
            let est = sum / n as f64;
            assert!((est - 1.0).abs() < if a < 0.1 { 0.08 } else { 0.01 }, "alpha {a}: {est}");
        }
    }

    #[test]
    fn sampling_weights_match_eval_over_pdf() {
        let mut rng = Rng::new(9, 2);
        let mats = [
            Material::Diffuse { albedo: v3(0.8, 0.5, 0.2) },
            Material::Conductor { f0: v3(0.9, 0.6, 0.3), roughness: 0.4 },
            Material::Conductor { f0: v3(0.9, 0.6, 0.3), roughness: 0.9 },
        ];
        for m in mats {
            for _ in 0..2000 {
                let wo = cosine_hemisphere(rng.f64(), rng.f64());
                if let Some(s) = m.sample(wo, true, &mut rng) {
                    let expect = m.eval(wo, s.wi) * (s.wi.z / s.pdf);
                    assert!((expect - s.weight).length() < 1e-9 * (1.0 + s.weight.length()), "{expect:?} {:?}", s.weight);
                    assert!((m.pdf(wo, s.wi) - s.pdf).abs() < 1e-9 * (1.0 + s.pdf));
                }
            }
        }
    }

    #[test]
    fn pdfs_integrate_to_one() {
        let wo = v3(0.6, 0.0, 0.8);
        for m in [Material::Diffuse { albedo: Vec3::ONE }, Material::Conductor { f0: Vec3::ONE, roughness: 0.5 }] {
            let mut rng = Rng::new(4, 4);
            let n = 400_000;
            let mut sum = 0.0;
            for _ in 0..n {
                let wi = uniform_sphere(rng.f64(), rng.f64());
                sum += m.pdf(wo, wi) * 4.0 * PI;
            }
            // visible-normal sampling can produce wi below the horizon, so the conductor pdf integrates to <= 1
            let est = sum / n as f64;
            assert!(est <= 1.01 && est > 0.9, "{est}");
        }
    }
}

#[cfg(test)]
mod albedo_check {
    use super::*;

    /// Directional albedo two ways: the sampling estimator, and brute-force quadrature of eval * cos.
    fn both(m: &Material, mu: f64, n: usize) -> (f64, f64) {
        let wo = v3((1.0 - mu * mu).sqrt(), 0.0, mu);
        let mut rng = Rng::new(17, 3);
        let mut est = 0.0;
        for _ in 0..n {
            if let Some(s) = m.sample(wo, true, &mut rng) {
                est += s.weight.x;
            }
        }
        let mut quad = 0.0;
        for _ in 0..n {
            let wi = uniform_sphere(rng.f64(), rng.f64());
            quad += m.eval(wo, wi).x * wi.z.max(0.0) * 4.0 * PI;
        }
        (est / n as f64, quad / n as f64)
    }

    #[test]
    fn importance_sampling_matches_quadrature() {
        // catches a sampler that draws from a different distribution than its pdf claims
        for r in [0.5, 0.75, 1.0] { // uniform quadrature is too noisy for sharper lobes
            let m = Material::Conductor { f0: Vec3::ONE, roughness: r };
            for mu in [0.15, 0.5, 1.0] {
                let (a, b) = both(&m, mu, 400_000);
                assert!((a - b).abs() < 0.01, "roughness {r} mu {mu}: sampled {a} quadrature {b}");
            }
        }
        // GGX at alpha = 1 head-on reflects only about 31% in a single bounce (checked independently)
        let (a, _) = both(&Material::Conductor { f0: Vec3::ONE, roughness: 1.0 }, 1.0, 400_000);
        assert!((a - 0.307).abs() < 0.005, "{a}");
    }
}
