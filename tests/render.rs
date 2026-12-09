//! End-to-end checks of the integrator against answers known exactly.

use path_tracer::material::Material;
use path_tracer::math::*;
use path_tracer::render::{self, Mode};
use path_tracer::scenes;

fn furnace_mean(m: Material, mode: Mode) -> (f64, f64) {
    let (img, _) = render::render(&scenes::furnace(m), 32, 32, 64, mode, 3);
    let v: Vec<f64> = img.pixels.iter().map(|p| p.mean()).collect();
    let n = v.len() as f64;
    let mean = v.iter().sum::<f64>() / n;
    let se = (v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n - 1.0) / n).sqrt();
    (mean, se)
}

#[test]
fn furnace_diffuse_returns_its_albedo() {
    for (a, mode) in [(1.0, Mode::Mis), (0.5, Mode::Mis), (0.25, Mode::Naive)] {
        let (m, se) = furnace_mean(Material::Diffuse { albedo: Vec3::splat(a) }, mode);
        // a convex diffuse object in a uniform environment reflects exactly albedo x 1, with no noise at all
        assert!((m - a).abs() < 1e-9, "albedo {a}: {m} +- {se}");
    }
}

#[test]
fn furnace_glass_and_mirror_conserve_energy() {
    let (m, se) = furnace_mean(Material::Dielectric { ior: 1.5 }, Mode::Mis);
    assert!((m - 1.0).abs() < 4.0 * se + 1e-9, "glass {m} +- {se}");
    let (m, _) = furnace_mean(Material::Conductor { f0: Vec3::ONE, roughness: 0.0 }, Mode::Mis);
    assert!((m - 1.0).abs() < 1e-9);
}

#[test]
fn rough_metal_loses_some_energy_but_not_too_much() {
    // single-scattering microfacet models drop the light that bounces between microfacets. The furnace view sees
    // the sphere within about 28 degrees of head-on, where GGX at roughness 1 reflects about 31%
    let (m, _) = furnace_mean(Material::Conductor { f0: Vec3::ONE, roughness: 1.0 }, Mode::Mis);
    assert!(m < 0.4 && m > 0.28, "{m}");
    let (m2, _) = furnace_mean(Material::Conductor { f0: Vec3::ONE, roughness: 0.2 }, Mode::Mis);
    assert!(m2 > 0.98 && m2 > m);
}

#[test]
fn floor_under_spherical_light_matches_closed_form() {
    let scene = scenes::sphere_light_over_plane(0.8, 10.0, 0.5, 2.0);
    let exact = 0.8 * 10.0 * 0.25 * 0.25;
    let ray = scene.camera.ray(0.5, 0.5);
    for (mode, n) in [(Mode::Mis, 200_000), (Mode::Naive, 400_000)] {
        let mut rng = Rng::new(1, 2);
        let v: Vec<f64> = (0..n).map(|_| render::radiance(&scene, ray, &mut rng, mode).mean()).collect();
        let mean = v.iter().sum::<f64>() / n as f64;
        let se = (v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n as f64 - 1.0) / n as f64).sqrt();
        assert!((mean - exact).abs() < 4.0 * se, "{mode:?}: {mean} +- {se}, exact {exact}");
    }
}

#[test]
fn naive_and_mis_agree_on_the_cornell_box() {
    let scene = scenes::cornell(1.0);
    let (a, _) = render::render(&scene, 48, 48, 256, Mode::Naive, 1);
    let (b, _) = render::render(&scene, 48, 48, 256, Mode::Mis, 2);
    let (ma, mb) = (a.mean().mean(), b.mean().mean());
    assert!((ma - mb).abs() / mb < 0.03, "{ma} vs {mb}");
    // and MIS is much less noisy
    let (c, _) = render::render(&scene, 48, 48, 256, Mode::Mis, 3);
    let (d, _) = render::render(&scene, 48, 48, 256, Mode::Naive, 4);
    assert!(b.rmse(&c) < 0.5 * a.rmse(&d));
}

#[test]
fn rendering_is_deterministic() {
    let scene = scenes::cornell_spheres(1.0);
    let (a, _) = render::render(&scene, 24, 24, 8, Mode::Mis, 9);
    let (b, _) = render::render(&scene, 24, 24, 8, Mode::Mis, 9);
    assert_eq!(a.pixels, b.pixels);
}
