//! Shapes, ray intersection and a bounding volume hierarchy.

use crate::math::*;

#[derive(Clone, Copy, Debug)]
pub enum Shape {
    Sphere { center: Vec3, radius: f64 },
    Triangle { v0: Vec3, v1: Vec3, v2: Vec3 },
}

#[derive(Clone, Copy, Debug)]
pub struct Hit {
    pub t: f64,
    pub p: Vec3,
    /// Geometric normal, unit length, on the side the ray came from.
    pub n: Vec3,
    /// True if the ray hit the outside (the side the shape's own normal points to).
    pub front: bool,
    pub prim: usize,
}

impl Shape {
    pub fn intersect(&self, ray: &Ray, t_min: f64, t_max: f64) -> Option<(f64, Vec3)> {
        match *self {
            Shape::Sphere { center, radius } => {
                // Numerically careful quadratic (Ray Tracing Gems, ch. 7)
                let f = ray.origin - center;
                let a = ray.dir.length_squared();
                let b = -f.dot(ray.dir);
                let l = f + ray.dir * (b / a);
                let disc = radius * radius - l.length_squared();
                if disc < 0.0 {
                    return None;
                }
                let c = f.length_squared() - radius * radius;
                let q = b + b.signum() * (a * disc).sqrt();
                let (mut t0, mut t1) = (c / q, q / a);
                if t0 > t1 {
                    std::mem::swap(&mut t0, &mut t1);
                }
                let t = if t0 > t_min && t0 < t_max {
                    t0
                } else if t1 > t_min && t1 < t_max {
                    t1
                } else {
                    return None;
                };
                Some((t, (ray.at(t) - center) / radius))
            }
            Shape::Triangle { v0, v1, v2 } => {
                // Moller-Trumbore
                let e1 = v1 - v0;
                let e2 = v2 - v0;
                let pv = ray.dir.cross(e2);
                let det = e1.dot(pv);
                if det.abs() < 1e-14 {
                    return None;
                }
                let inv = 1.0 / det;
                let tv = ray.origin - v0;
                let u = tv.dot(pv) * inv;
                if !(0.0..=1.0).contains(&u) {
                    return None;
                }
                let qv = tv.cross(e1);
                let v = ray.dir.dot(qv) * inv;
                if v < 0.0 || u + v > 1.0 {
                    return None;
                }
                let t = e2.dot(qv) * inv;
                if t > t_min && t < t_max { Some((t, e1.cross(e2).normalize())) } else { None }
            }
        }
    }

    pub fn bounds(&self) -> Aabb {
        match *self {
            Shape::Sphere { center, radius } => {
                Aabb { lo: center - Vec3::splat(radius), hi: center + Vec3::splat(radius) }
            }
            Shape::Triangle { v0, v1, v2 } => Aabb { lo: v0.min(v1).min(v2), hi: v0.max(v1).max(v2) },
        }
    }

    pub fn area(&self) -> f64 {
        match *self {
            Shape::Sphere { radius, .. } => 4.0 * std::f64::consts::PI * radius * radius,
            Shape::Triangle { v0, v1, v2 } => 0.5 * (v1 - v0).cross(v2 - v0).length(),
        }
    }

    pub fn centroid(&self) -> Vec3 {
        match *self {
            Shape::Sphere { center, .. } => center,
            Shape::Triangle { v0, v1, v2 } => (v0 + v1 + v2) / 3.0,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Aabb {
    pub lo: Vec3,
    pub hi: Vec3,
}

impl Aabb {
    pub const EMPTY: Aabb = Aabb { lo: v3(f64::INFINITY, f64::INFINITY, f64::INFINITY), hi: v3(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY) };

    pub fn union(self, o: Aabb) -> Aabb {
        Aabb { lo: self.lo.min(o.lo), hi: self.hi.max(o.hi) }
    }
    pub fn grow(self, p: Vec3) -> Aabb {
        Aabb { lo: self.lo.min(p), hi: self.hi.max(p) }
    }
    pub fn surface_area(&self) -> f64 {
        let d = self.hi - self.lo;
        if d.x < 0.0 { 0.0 } else { 2.0 * (d.x * d.y + d.y * d.z + d.z * d.x) }
    }
    /// Slab test with a precomputed reciprocal direction.
    #[inline]
    pub fn hit(&self, origin: Vec3, inv_dir: Vec3, t_max: f64) -> Option<f64> {
        let mut t0 = 0.0f64;
        let mut t1 = t_max;
        for a in 0..3 {
            let ta = (self.lo[a] - origin[a]) * inv_dir[a];
            let tb = (self.hi[a] - origin[a]) * inv_dir[a];
            let (near, far) = if ta < tb { (ta, tb) } else { (tb, ta) };
            t0 = if near > t0 { near } else { t0 };
            t1 = if far < t1 { far } else { t1 };
            if t0 > t1 * (1.0 + 2e-15) {
                return None;
            }
        }
        Some(t0)
    }
}

#[derive(Clone, Copy, Debug)]
struct Node {
    bounds: Aabb,
    /// Leaf: first primitive index into `order`; interior: index of the second child (the first is next).
    offset: u32,
    count: u32, // 0 for interior nodes
    axis: u8,
}

/// A binned surface-area-heuristic BVH (Wald 2007), flattened in depth-first order.
pub struct Bvh {
    nodes: Vec<Node>,
    order: Vec<u32>,
}

const BINS: usize = 16;
const LEAF: usize = 4;

impl Bvh {
    pub fn build(shapes: &[Shape]) -> Bvh {
        let bounds: Vec<Aabb> = shapes.iter().map(|s| s.bounds()).collect();
        let centers: Vec<Vec3> = shapes.iter().map(|s| s.centroid()).collect();
        let mut order: Vec<u32> = (0..shapes.len() as u32).collect();
        let mut nodes = Vec::with_capacity(2 * shapes.len().max(1));
        if !shapes.is_empty() {
            Self::build_rec(&bounds, &centers, &mut order, 0, shapes.len(), &mut nodes);
        }
        Bvh { nodes, order }
    }

    fn build_rec(b: &[Aabb], c: &[Vec3], order: &mut [u32], lo: usize, hi: usize, nodes: &mut Vec<Node>) -> usize {
        let idx = nodes.len();
        let mut bounds = Aabb::EMPTY;
        let mut cb = Aabb::EMPTY;
        for &i in &order[lo..hi] {
            bounds = bounds.union(b[i as usize]);
            cb = cb.grow(c[i as usize]);
        }
        nodes.push(Node { bounds, offset: lo as u32, count: (hi - lo) as u32, axis: 0 });
        let n = hi - lo;
        if n <= LEAF {
            return idx;
        }
        // best split over all axes by SAH on binned centroids
        let mut best = (f64::INFINITY, 0usize, 0usize);
        for axis in 0..3 {
            let (cmin, cmax) = (cb.lo[axis], cb.hi[axis]);
            if cmax - cmin < 1e-12 {
                continue;
            }
            let mut bin_b = [Aabb::EMPTY; BINS];
            let mut bin_n = [0usize; BINS];
            let scale = BINS as f64 / (cmax - cmin);
            for &i in &order[lo..hi] {
                let k = (((c[i as usize][axis] - cmin) * scale) as usize).min(BINS - 1);
                bin_b[k] = bin_b[k].union(b[i as usize]);
                bin_n[k] += 1;
            }
            let mut right_area = [0.0; BINS];
            let mut acc = Aabb::EMPTY;
            let mut cnt = 0;
            let mut right_n = [0usize; BINS];
            for k in (1..BINS).rev() {
                acc = acc.union(bin_b[k]);
                cnt += bin_n[k];
                right_area[k] = acc.surface_area();
                right_n[k] = cnt;
            }
            let mut acc = Aabb::EMPTY;
            let mut cnt = 0;
            for k in 0..BINS - 1 {
                acc = acc.union(bin_b[k]);
                cnt += bin_n[k];
                let cost = acc.surface_area() * cnt as f64 + right_area[k + 1] * right_n[k + 1] as f64;
                if cnt > 0 && right_n[k + 1] > 0 && cost < best.0 {
                    best = (cost, axis, k + 1);
                }
            }
        }
        let leaf_cost = bounds.surface_area() * n as f64;
        let mid;
        if best.0.is_finite() && (best.0 < leaf_cost || n > 16) {
            let (axis, split) = (best.1, best.2);
            let (cmin, cmax) = (cb.lo[axis], cb.hi[axis]);
            let scale = BINS as f64 / (cmax - cmin);
            let slice = &mut order[lo..hi];
            let mut i = 0;
            for j in 0..slice.len() {
                let k = (((c[slice[j] as usize][axis] - cmin) * scale) as usize).min(BINS - 1);
                if k < split {
                    slice.swap(i, j);
                    i += 1;
                }
            }
            mid = lo + i;
            nodes[idx].axis = axis as u8;
        } else if n > 16 {
            // all centroids coincide: split in half
            mid = lo + n / 2;
        } else {
            return idx;
        }
        nodes[idx].count = 0;
        Self::build_rec(b, c, order, lo, mid, nodes);
        let right = Self::build_rec(b, c, order, mid, hi, nodes);
        nodes[idx].offset = right as u32;
        idx
    }

    /// Closest hit in (t_min, t_max). With `any`, returns the first hit found (for shadow rays).
    pub fn traverse(&self, shapes: &[Shape], ray: &Ray, t_min: f64, mut t_max: f64, any: bool) -> Option<(usize, f64, Vec3)> {
        if self.nodes.is_empty() {
            return None;
        }
        let inv = v3(1.0 / ray.dir.x, 1.0 / ray.dir.y, 1.0 / ray.dir.z);
        let neg = [ray.dir.x < 0.0, ray.dir.y < 0.0, ray.dir.z < 0.0];
        let mut stack = [0usize; 64];
        let mut sp = 0;
        let mut node = 0usize;
        let mut best = None;
        loop {
            let nd = &self.nodes[node];
            if nd.bounds.hit(ray.origin, inv, t_max).is_some() {
                if nd.count > 0 {
                    for &pi in &self.order[nd.offset as usize..(nd.offset + nd.count) as usize] {
                        if let Some((t, n)) = shapes[pi as usize].intersect(ray, t_min, t_max) {
                            t_max = t;
                            best = Some((pi as usize, t, n));
                            if any {
                                return best;
                            }
                        }
                    }
                } else {
                    // visit the child on the near side first
                    let (first, second) = if neg[nd.axis as usize] { (nd.offset as usize, node + 1) } else { (node + 1, nd.offset as usize) };
                    stack[sp] = second;
                    sp += 1;
                    node = first;
                    continue;
                }
            }
            if sp == 0 {
                break;
            }
            sp -= 1;
            node = stack[sp];
        }
        best
    }

    pub fn node_count(&self) -> usize {
        self.nodes.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn random_triangles(n: usize, rng: &mut Rng) -> Vec<Shape> {
        (0..n)
            .map(|_| {
                let c = v3(rng.f64(), rng.f64(), rng.f64()) * 10.0;
                let mut p = || c + v3(rng.f64() - 0.5, rng.f64() - 0.5, rng.f64() - 0.5);
                Shape::Triangle { v0: p(), v1: p(), v2: p() }
            })
            .collect()
    }

    #[test]
    fn bvh_agrees_with_brute_force() {
        let mut rng = Rng::new(11, 1);
        let mut shapes = random_triangles(3000, &mut rng);
        for _ in 0..200 {
            let c = v3(rng.f64(), rng.f64(), rng.f64()) * 10.0;
            shapes.push(Shape::Sphere { center: c, radius: 0.05 + 0.3 * rng.f64() });
        }
        let bvh = Bvh::build(&shapes);
        for _ in 0..5000 {
            let o = v3(rng.f64(), rng.f64(), rng.f64()) * 14.0 - Vec3::splat(2.0);
            let d = uniform_sphere(rng.f64(), rng.f64());
            let ray = Ray::new(o, d);
            let mut brute: Option<(usize, f64)> = None;
            for (i, s) in shapes.iter().enumerate() {
                if let Some((t, _)) = s.intersect(&ray, 1e-9, brute.map_or(f64::INFINITY, |b| b.1)) {
                    brute = Some((i, t));
                }
            }
            let fast = bvh.traverse(&shapes, &ray, 1e-9, f64::INFINITY, false);
            match (brute, fast) {
                (None, None) => {}
                (Some((i, t)), Some((j, u, _))) => assert!(i == j && (t - u).abs() < 1e-9, "{i} {j} {t} {u}"),
                other => panic!("mismatch {other:?}"),
            }
            let any = bvh.traverse(&shapes, &ray, 1e-9, f64::INFINITY, true).is_some();
            assert_eq!(any, brute.is_some());
        }
    }

    #[test]
    fn sphere_hit_from_outside_and_inside() {
        let s = Shape::Sphere { center: v3(0.0, 0.0, 5.0), radius: 1.0 };
        let (t, n) = s.intersect(&Ray::new(Vec3::ZERO, v3(0.0, 0.0, 1.0)), 1e-9, 1e9).unwrap();
        assert!((t - 4.0).abs() < 1e-12 && (n - v3(0.0, 0.0, -1.0)).length() < 1e-12);
        let (t, _) = s.intersect(&Ray::new(v3(0.0, 0.0, 5.0), v3(0.0, 1.0, 0.0)), 1e-9, 1e9).unwrap();
        assert!((t - 1.0).abs() < 1e-12);
    }

    #[test]
    fn triangle_edges() {
        let tri = Shape::Triangle { v0: v3(0.0, 0.0, 0.0), v1: v3(1.0, 0.0, 0.0), v2: v3(0.0, 1.0, 0.0) };
        let down = v3(0.0, 0.0, -1.0);
        assert!(tri.intersect(&Ray::new(v3(0.25, 0.25, 1.0), down), 1e-9, 1e9).is_some());
        assert!(tri.intersect(&Ray::new(v3(0.6, 0.6, 1.0), down), 1e-9, 1e9).is_none());
        assert!((tri.area() - 0.5).abs() < 1e-15);
    }
}
