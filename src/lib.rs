//! A physically based Monte Carlo path tracer with no dependencies.
//!
//! Modules, from the bottom up: `math` (vectors, random numbers, sampling), `geometry` (spheres, triangles, BVH),
//! `material` (BSDFs), `scene` (lights and camera), `render` (the integrator), `png` (image output) and `scenes`.

pub mod geometry;
pub mod material;
pub mod math;
pub mod png;
pub mod render;
pub mod scene;
pub mod scenes;
