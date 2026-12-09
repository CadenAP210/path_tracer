//! Built-in scenes.

use crate::material::Material;
use crate::math::*;
use crate::scene::*;

/// The Cornell box, from the measurements published by the Cornell Program of Computer Graphics (units: mm).
pub fn cornell(aspect: f64) -> Scene {
    let mut b = SceneBuilder::default();
    let white = b.material(Material::Diffuse { albedo: v3(0.725, 0.71, 0.68) });
    let red = b.material(Material::Diffuse { albedo: v3(0.63, 0.065, 0.05) });
    let green = b.material(Material::Diffuse { albedo: v3(0.14, 0.45, 0.091) });
    let light = b.material(Material::Emissive { radiance: v3(17.0, 12.0, 4.0) });
    let q = |b: &mut SceneBuilder, p: [[f64; 3]; 4], m| {
        let v = p.map(|a| v3(a[0], a[1], a[2]));
        b.quad(v[0], v[1], v[2], v[3], m);
    };
    q(&mut b, [[552.8, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 559.2], [549.6, 0.0, 559.2]], white); // floor
    q(&mut b, [[556.0, 548.8, 0.0], [556.0, 548.8, 559.2], [0.0, 548.8, 559.2], [0.0, 548.8, 0.0]], white); // ceiling
    q(&mut b, [[549.6, 0.0, 559.2], [0.0, 0.0, 559.2], [0.0, 548.8, 559.2], [556.0, 548.8, 559.2]], white); // back
    q(&mut b, [[0.0, 0.0, 559.2], [0.0, 0.0, 0.0], [0.0, 548.8, 0.0], [0.0, 548.8, 559.2]], green); // right
    q(&mut b, [[552.8, 0.0, 0.0], [549.6, 0.0, 559.2], [556.0, 548.8, 559.2], [556.0, 548.8, 0.0]], red); // left
    q(&mut b, [[343.0, 548.7, 227.0], [343.0, 548.7, 332.0], [213.0, 548.7, 332.0], [213.0, 548.7, 227.0]], light);
    let short = [
        [[130.0, 165.0, 65.0], [82.0, 165.0, 225.0], [240.0, 165.0, 272.0], [290.0, 165.0, 114.0]],
        [[290.0, 0.0, 114.0], [290.0, 165.0, 114.0], [240.0, 165.0, 272.0], [240.0, 0.0, 272.0]],
        [[130.0, 0.0, 65.0], [130.0, 165.0, 65.0], [290.0, 165.0, 114.0], [290.0, 0.0, 114.0]],
        [[82.0, 0.0, 225.0], [82.0, 165.0, 225.0], [130.0, 165.0, 65.0], [130.0, 0.0, 65.0]],
        [[240.0, 0.0, 272.0], [240.0, 165.0, 272.0], [82.0, 165.0, 225.0], [82.0, 0.0, 225.0]],
    ];
    let tall = [
        [[423.0, 330.0, 247.0], [265.0, 330.0, 296.0], [314.0, 330.0, 456.0], [472.0, 330.0, 406.0]],
        [[423.0, 0.0, 247.0], [423.0, 330.0, 247.0], [472.0, 330.0, 406.0], [472.0, 0.0, 406.0]],
        [[472.0, 0.0, 406.0], [472.0, 330.0, 406.0], [314.0, 330.0, 456.0], [314.0, 0.0, 456.0]],
        [[314.0, 0.0, 456.0], [314.0, 330.0, 456.0], [265.0, 330.0, 296.0], [265.0, 0.0, 296.0]],
        [[265.0, 0.0, 296.0], [265.0, 330.0, 296.0], [423.0, 330.0, 247.0], [423.0, 0.0, 247.0]],
    ];
    for f in short.into_iter().chain(tall) {
        q(&mut b, f, white);
    }
    let cam = Camera::look_at(v3(278.0, 273.0, -800.0), v3(278.0, 273.0, 0.0), v3(0.0, 1.0, 0.0), 39.3, aspect);
    b.build(Vec3::ZERO, cam)
}

/// The Cornell box with the blocks swapped for a glass sphere and a mirror sphere.
pub fn cornell_spheres(aspect: f64) -> Scene {
    let base = cornell(aspect);
    let mut b = SceneBuilder { shapes: vec![], prim_material: vec![], materials: base.materials.clone() };
    // keep the walls and the light (the first 12 triangles), drop the blocks
    for i in 0..12 {
        b.add(base.shapes[i], base.prim_material[i]);
    }
    let glass = b.material(Material::Dielectric { ior: 1.5 });
    let mirror = b.material(Material::Conductor { f0: v3(0.95, 0.95, 0.95), roughness: 0.0 });
    b.sphere(v3(160.0, 100.0, 180.0), 100.0, glass);
    b.sphere(v3(390.0, 100.0, 370.0), 100.0, mirror);
    b.build(Vec3::ZERO, base.camera)
}

/// A row of spheres showing each material, on a floor under a large soft light and a dim sky.
pub fn materials(aspect: f64) -> Scene {
    let mut b = SceneBuilder::default();
    let floor = b.material(Material::Diffuse { albedo: v3(0.5, 0.5, 0.5) });
    let dark = b.material(Material::Diffuse { albedo: v3(0.15, 0.15, 0.15) });
    let s = 40.0;
    b.quad(v3(-s, 0.0, -s), v3(-s, 0.0, s), v3(s, 0.0, s), v3(s, 0.0, -s), floor);
    // a dark wall behind, so the glass and mirrors have something to show
    b.quad(v3(-s, 0.0, -6.0), v3(s, 0.0, -6.0), v3(s, 20.0, -6.0), v3(-s, 20.0, -6.0), dark);
    let light = b.material(Material::Emissive { radiance: v3(6.0, 5.8, 5.4) });
    b.quad(v3(-3.0, 9.0, -2.0), v3(3.0, 9.0, -2.0), v3(3.0, 9.0, 3.0), v3(-3.0, 9.0, 3.0), light);
    let small = b.material(Material::Emissive { radiance: v3(40.0, 22.0, 8.0) });
    b.sphere(v3(6.5, 4.0, 2.5), 0.4, small);
    let mats = [
        Material::Dielectric { ior: 1.5 },
        Material::Conductor { f0: v3(0.97, 0.97, 0.97), roughness: 0.0 },
        Material::Conductor { f0: v3(1.0, 0.71, 0.29), roughness: 0.25 },
        Material::Conductor { f0: v3(0.95, 0.64, 0.54), roughness: 0.55 },
        Material::Diffuse { albedo: v3(0.12, 0.25, 0.65) },
    ];
    for (i, m) in mats.into_iter().enumerate() {
        let id = b.material(m);
        b.sphere(v3(-5.0 + 2.5 * i as f64, 1.0, 0.0), 1.0, id);
    }
    let cam = Camera::look_at(v3(0.0, 3.2, 11.0), v3(0.0, 1.0, 0.0), v3(0.0, 1.0, 0.0), 40.0, aspect);
    b.build(v3(0.05, 0.06, 0.08), cam)
}

/// The white furnace: one sphere inside a uniform environment of radiance 1, filling the view. The narrow view
/// sees the sphere's surface within about 28 degrees of head-on.
pub fn furnace(m: Material) -> Scene {
    let mut b = SceneBuilder::default();
    let id = b.material(m);
    b.sphere(Vec3::ZERO, 1.0, id);
    let cam = Camera::look_at(v3(0.0, 0.0, 4.0), Vec3::ZERO, v3(0.0, 1.0, 0.0), 10.0, 1.0);
    b.build(Vec3::ONE, cam)
}

/// A diffuse floor lit by one spherical light of radius r at height d. The radiance leaving the floor point straight
/// below the light is exactly albedo * Le * (r / d)^2.
pub fn sphere_light_over_plane(albedo: f64, le: f64, r: f64, d: f64) -> Scene {
    let mut b = SceneBuilder::default();
    let floor = b.material(Material::Diffuse { albedo: Vec3::splat(albedo) });
    let light = b.material(Material::Emissive { radiance: Vec3::splat(le) });
    let s = 100.0;
    b.quad(v3(-s, 0.0, -s), v3(-s, 0.0, s), v3(s, 0.0, s), v3(s, 0.0, -s), floor);
    b.sphere(v3(0.0, d, 0.0), r, light);
    let cam = Camera::look_at(v3(3.0, 1.0, 0.0), Vec3::ZERO, v3(0.0, 1.0, 0.0), 1e-3, 1.0);
    b.build(Vec3::ZERO, cam)
}

pub fn by_name(name: &str, aspect: f64) -> Option<Scene> {
    match name {
        "cornell" => Some(cornell(aspect)),
        "cornell-spheres" => Some(cornell_spheres(aspect)),
        "materials" => Some(materials(aspect)),
        _ => None,
    }
}
