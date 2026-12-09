# Path Tracer

A physically based renderer written from scratch in Rust, with no dependencies (it even writes
its own PNG files). It makes images by simulating light: for every pixel it follows thousands
of random paths that bounce off walls, through glass and off metal until they reach a light,
and averages what they carry back.

![Cornell box](results/cornell.png)

Every part is checked against an answer known exactly: test scenes whose correct brightness can
be worked out on paper, a 16,384-sample reference image, and brute-force versions of the fast
algorithms.

## Run it

```bash
git clone https://github.com/CadenAP210/path_tracer.git
cd path_tracer
cargo run --release -- --scene cornell --spp 1024 --size 512 --out cornell.png
```

Scenes: `cornell`, `cornell-spheres` and `materials`. Add `--naive` to turn off light sampling
and see how much noisier the image gets. `--height` gives a non-square image and `--exposure`
brightens or darkens it.

`cargo run --release --bin experiments` reproduces every number and image below (about 8
minutes on 8 cores), and `cargo test --release` runs the 19 tests.

## What's inside

| File | Contents |
|---|---|
| `math.rs` | Vectors, rays, orthonormal frames, the PCG32 random number generator, sampling routines |
| `geometry.rs` | Ray–sphere and ray–triangle intersection; a bounding volume hierarchy built with the surface area heuristic |
| `material.rs` | Diffuse, metal (GGX microfacets, sampled by visible normals), glass (exact Fresnel, refraction, total internal reflection), lights |
| `scene.rs` | Camera, light selection in proportion to power, sampling points on spherical and triangular lights |
| `render.rs` | The path tracer: next-event estimation, multiple importance sampling, Russian roulette, multithreading |
| `png.rs` | A PNG encoder (CRC-32, Adler-32, uncompressed deflate) |
| `scenes.rs` | The Cornell box from Cornell's published measurements, a material showcase, and test scenes |

## Results

### Exact answers

**White furnace.** Put a sphere inside an environment that glows with brightness 1 in every
direction. A white diffuse sphere has to come out at exactly 1 and a 50% grey one at 0.5, and
glass or a perfect mirror lose no light, so they must come out at 1 too. Each test averages 256
samples per pixel over a 64 × 64 image.

| Sphere | Rendered | Exact |
|---|---|---|
| Diffuse, white | 1.00000 | 1 |
| Diffuse, 50% grey | 0.50000 | 0.5 |
| Glass, n = 1.5 | 1.00000 ± 0.00001 | 1 |
| Mirror | 1.00000 | 1 |
| Rough metal, roughness 0.5 | 0.912 | 0.916* |
| Rough metal, roughness 1.0 | 0.315 | 0.307* |

\*Rough metal really does lose light. The standard microfacet model only accounts for one bounce
off the microscopic bumps and ignores light that bounces between them, and at roughness 1 that
is most of the light. The starred values come from integrating the model numerically for light
hitting the surface head-on. The furnace view sees the sphere within about 28° of head-on, which
is why it lands slightly above 0.307.

**A floor lit by a ball of light.** A diffuse floor with albedo 0.8 sits under a spherical
light of radius 0.5 and brightness 10, centred 2 units up. The point directly below the light
has brightness exactly 0.8 × 10 × (0.5/2)² = 0.5. Over 2 million samples:

| Method | Result | Spread of a single sample |
|---|---|---|
| BSDF sampling only | 0.4975 ± 0.0014 | 1.93 |
| Light sampling + MIS | 0.50000 ± 0.00001 | 0.009 |

Both methods are correct, but aiming at the light makes each sample about 200 times less noisy.

### Noise and how fast it goes away

![Naive vs MIS at 16 samples per pixel](results/naive_vs_mis.png)

Both images use 16 samples per pixel. On the left, rays bounce at random and only light up a
pixel if they happen to hit the small ceiling light. On the right, every bounce also sends a
shadow ray straight at the light, and multiple importance sampling (Veach, 1997) blends the two
strategies so neither one's weak spots show.

![Convergence](results/convergence.svg)

The error against a 16,384-sample reference falls as 1/√(samples), the textbook Monte Carlo
rate: the fitted slopes are −0.504 for both methods (theory: −0.5). At 256 samples per pixel,
light sampling with MIS needs 11.3× fewer samples, and 7.6× less time, for the same error. The
naive renderer's average brightness at 1,024 samples is within 0.08% of the reference, so it is
noisier but not biased.

### The BVH

Testing every triangle for every ray is hopeless for big scenes. The bounding volume hierarchy
puts triangles into nested boxes so a ray only checks the few boxes it actually passes through.
These are closest-hit queries from random points in random directions, on one core:

| Triangles | Build time | Rays per second | Brute force |
|---|---|---|---|
| 1,000 | < 1 ms | 2.5 M | 0.31 M (8× slower) |
| 10,000 | 3 ms | 1.2 M | 0.034 M (35× slower) |
| 100,000 | 34 ms | 0.73 M | — |
| 1,000,000 | 0.52 s | 0.31 M | — |

A thousandfold increase in triangles costs about 8× in speed, against 1000× for brute force. A
test fires 5,000 rays through a mixed scene of 3,000 triangles and 200 spheres and checks that
the BVH finds exactly the same closest hit as testing everything.

### Images

![Glass and mirror spheres](results/cornell-spheres.png)

The Cornell box with a mirror ball (left) and a glass ball (right). The bright spot under the
glass ball is a caustic: light focused through the glass onto the floor. 512 × 512, 4,096
samples per pixel, 108 seconds.

![Materials](results/materials.png)

Glass, a mirror, rough gold, rougher copper and blue diffuse paint. 960 × 540, 2,048 samples
per pixel, 70 seconds. All renders run at 8–15 million paths per second on 8 cores.

## Tests

The tests check the Fresnel equations at normal incidence, at Brewster's angle and past the
critical angle. They also check that the GGX distribution is normalized, that every sampler draws
from the distribution its pdf claims (against brute-force quadrature), and that the BVH agrees
with brute force. End to end, they cover the furnace and floor-under-a-light scenes, agreement
between naive and MIS rendering, the PNG checksums and determinism.

## License

MIT. See [LICENSE](LICENSE).
