//! The member's B-rep from its stack of prisms and its holes, built face
//! by face without booleans.

use crate::holes::Hole;
use crate::prism::{as_section, inside, Carrier, Carriers, Path, Region};
use crate::section::{Edge, P2};
use gusset_sheet::fold::accuracy;
use gusset_sheet::SheetError;
use opengeometry::brep::{
    boundary, plane_boundary, projected_boundary, uv_line, BrepEnvelope, Builder, CurveGeometry,
    Frame3, Orientation, SurfaceGeometry, Use,
};
use opengeometry::math::Interval;
use std::collections::{BTreeMap, HashMap};
use std::f64::consts::TAU;

/// An end plane as z = z0 + g · (x, y).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct EndPlane {
    pub z0: f64,
    pub g: P2,
}

impl EndPlane {
    pub fn z(&self, p: P2) -> f64 {
        self.z0 + self.g[0] * p[0] + self.g[1] * p[1]
    }

    /// The tangent of its angle from square.
    pub fn slope(&self) -> f64 {
        self.g[0].hypot(self.g[1])
    }

    /// The plane's frame, its normal out of the member at the start
    /// (`out = -1`) or the end (`out = 1`).
    pub fn frame(&self, out: f64) -> Frame3 {
        let k = (1.0 + self.slope().powi(2)).sqrt();
        let n = [-out * self.g[0] / k, -out * self.g[1] / k, out / k];
        let x = unit([1.0 - n[0] * n[0], -n[0] * n[1], -n[0] * n[2]]);
        Frame3 {
            origin: [0.0, 0.0, self.z0],
            x,
            y: cross(n, x),
            z: n,
        }
    }
}

/// Each hole's wall (a cylinder per round of its outline, a plane per
/// straight), and the rings it leaves in the flat sides it goes through, by
/// outline edge (loop, index).
pub(crate) type Ring = Vec<(u32, u32, u32, Orientation)>;

/// The rings by the section edge (loop, index) they lie on, each with where
/// its axis crosses that edge and its place along the member.
type Pierced = HashMap<(usize, usize), Vec<(Ring, P2, f64)>>;

pub(crate) fn drill(b: &mut Builder, holes: &[Hole]) -> Result<Pierced, SheetError> {
    let mut pierced: Pierced = HashMap::new();
    for (n, h) in holes.iter().enumerate() {
        let fp = &h.footprint;
        let m = fp.len();
        let axes = [
            [h.lateral[0], h.lateral[1], 0.0],
            [0.0, 0.0, 1.0],
            [h.d[0], h.d[1], 0.0],
        ];
        let walls = [h.entry, h.exit];
        let v: Vec<[u32; 2]> = fp
            .iter()
            .map(|e| walls.map(|c| b.vertex(h.point(e.from, c.s(e.from)))))
            .collect();
        let along: Vec<u32> = fp
            .iter()
            .map(|e| {
                let line = CurveGeometry::Line {
                    origin: h.point(e.from, h.entry.s(e.from)),
                    direction: axes[2],
                };
                Ok(b.edge(
                    line,
                    span(0.0, h.exit.s(e.from) - h.entry.s(e.from))?,
                    false,
                ))
            })
            .collect::<Result<_, SheetError>>()?;
        let mut rings: [Ring; 2] = [Vec::new(), Vec::new()];
        let s_range = [
            h.entry.s0 - 2.0 * reach_of(fp) * h.entry.g[0].abs(),
            h.exit.s0 + 2.0 * reach_of(fp) * h.exit.g[0].abs(),
        ];
        for (j, e) in fp.iter().enumerate() {
            let next = (j + 1) % m;
            let key = format!("hole.{n}.{j}");
            match (e.arc, e.radius(), e.angles()) {
                (Some(arc), Some(r), Some((start, sweep))) => {
                    let start = if start.min(start + sweep) < 0.0 {
                        start + TAU
                    } else {
                        start
                    };
                    let (lo, hi) = (start.min(start + sweep), start.max(start + sweep));
                    let o = h.point(arc.center, 0.0);
                    let cylinder = SurfaceGeometry::Cylinder {
                        frame: Frame3 {
                            origin: o,
                            x: axes[0],
                            y: axes[1],
                            z: axes[2],
                        },
                        radius: r,
                    };
                    let sense = if sweep > 0.0 {
                        Orientation::Forward
                    } else {
                        Orientation::Reverse
                    };
                    let at_angle =
                        |t: f64| [arc.center[0] + r * t.cos(), arc.center[1] + r * t.sin()];
                    let mut uses = Vec::new();
                    for (w, c) in walls.iter().enumerate() {
                        let (curve, phi) = cylinder_cut(o, axes, r, c.s(arc.center), c.g);
                        let edge = b.edge(curve, span(lo - phi, hi - phi)?, false);
                        rings[w].push((edge, v[j][w], v[next][w], sense));
                        let (from, to, s) = if w == 0 {
                            (v[j][0], v[next][0], sense)
                        } else {
                            (v[next][1], v[j][1], flip(sense))
                        };
                        uses.push(if c.g == [0.0, 0.0] {
                            boundary(edge, from, to, s, uv_line([0.0, c.s0], [1.0, 0.0]))
                        } else {
                            projected_boundary(
                                b,
                                &cylinder,
                                edge,
                                from,
                                to,
                                s,
                                Some([lo, c.s(at_angle(lo))]),
                            )?
                        });
                    }
                    let [bottom, top] = [uses.remove(0), uses.remove(0)];
                    let uses = vec![
                        bottom,
                        boundary(
                            along[next],
                            v[next][0],
                            v[next][1],
                            Orientation::Forward,
                            uv_line([start + sweep, h.entry.s(e.to)], [0.0, 1.0]),
                        ),
                        top,
                        boundary(
                            along[j],
                            v[j][1],
                            v[j][0],
                            Orientation::Reverse,
                            uv_line([start, h.entry.s(e.from)], [0.0, 1.0]),
                        ),
                    ];
                    let face = b.face(&key, cylinder, [[lo, hi], s_range], uses)?;
                    if arc.ccw {
                        b.set_face_sense(face, Orientation::Reverse)?;
                    }
                }
                _ => {
                    let t = [e.to[0] - e.from[0], e.to[1] - e.from[1]];
                    let len = t[0].hypot(t[1]);
                    // q across the hole in 3D.
                    let across =
                        |q: P2| unit([0, 1, 2].map(|i| q[0] * axes[0][i] + q[1] * axes[1][i]));
                    // Its normal into the hole: left of its counter-clockwise outline.
                    let (x, n) = (across(t), across([-t[1], t[0]]));
                    let frame = Frame3 {
                        origin: h.point(e.from, 0.0),
                        x,
                        y: cross(n, x),
                        z: n,
                    };
                    for (w, c) in walls.iter().enumerate() {
                        let (p, q) = (h.point(e.from, c.s(e.from)), h.point(e.to, c.s(e.to)));
                        let dir = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
                        let line = CurveGeometry::Line {
                            origin: p,
                            direction: unit(dir),
                        };
                        let length = (dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2]).sqrt();
                        let edge = b.edge(line, span(0.0, length)?, false);
                        rings[w].push((edge, v[j][w], v[next][w], Orientation::Forward));
                    }
                    let [(bottom, ..), (top, ..)] =
                        [rings[0][rings[0].len() - 1], rings[1][rings[1].len() - 1]];
                    let uses = vec![
                        plane_boundary(
                            b,
                            frame,
                            bottom,
                            v[j][0],
                            v[next][0],
                            Orientation::Forward,
                        )?,
                        plane_boundary(
                            b,
                            frame,
                            along[next],
                            v[next][0],
                            v[next][1],
                            Orientation::Forward,
                        )?,
                        plane_boundary(b, frame, top, v[next][1], v[j][1], Orientation::Reverse)?,
                        plane_boundary(b, frame, along[j], v[j][1], v[j][0], Orientation::Reverse)?,
                    ];
                    let size = 2.0 * (len + s_range[1] - s_range[0]);
                    b.face(
                        &key,
                        SurfaceGeometry::Plane { frame },
                        [[-size, size]; 2],
                        uses,
                    )?;
                }
            }
        }
        let [entry, exit] = rings;
        pierced
            .entry(h.entry.edge)
            .or_default()
            .push((entry, h.entry.at, h.z));
        pierced
            .entry(h.exit.edge)
            .or_default()
            .push((exit, h.exit.at, h.z));
    }
    Ok(pierced)
}

/// The farthest a loop reaches from its origin.
fn reach_of(edges: &[Edge]) -> f64 {
    edges
        .iter()
        .map(|e| e.from[0].hypot(e.from[1]) + e.radius().unwrap_or(0.0))
        .fold(0.0, f64::max)
}

/// Where a plane cuts a cylinder (its axis through `o` along `axes[2]`,
/// `axes[0]` and `axes[1]` across it): the axis position is s0 + r g ·
/// (cos θ, sin θ) round it. A circle when the plane is square to the axis,
/// else an ellipse whose parameter is θ - φ, which is returned.
fn cylinder_cut(o: [f64; 3], axes: [[f64; 3]; 3], r: f64, s0: f64, g: P2) -> (CurveGeometry, f64) {
    let [u1, u2, a] = axes;
    let c = [0, 1, 2].map(|i| o[i] + s0 * a[i]);
    let k = g[0].hypot(g[1]);
    if k < 1e-12 {
        let frame = Frame3 {
            origin: c,
            x: u1,
            y: u2,
            z: a,
        };
        return (CurveGeometry::Circle { frame, radius: r }, 0.0);
    }
    let phi = g[1].atan2(g[0]);
    let (sn, cs) = phi.sin_cos();
    let x = unit([0, 1, 2].map(|i| cs * u1[i] + sn * u2[i] + k * a[i]));
    let y = [0, 1, 2].map(|i| -sn * u1[i] + cs * u2[i]);
    let frame = Frame3 {
        origin: c,
        x,
        y,
        z: cross(x, y),
    };
    (
        CurveGeometry::Ellipse {
            frame,
            major_radius: r * (1.0 + k * k).sqrt(),
            minor_radius: r,
        },
        phi,
    )
}

pub(crate) fn span(lo: f64, hi: f64) -> Result<Interval, SheetError> {
    Interval::new(lo, hi).map_err(|e| SheetError::Kernel(e.to_string()))
}

fn flip(o: Orientation) -> Orientation {
    match o {
        Orientation::Forward => Orientation::Reverse,
        Orientation::Reverse => Orientation::Forward,
    }
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit(a: [f64; 3]) -> [f64; 3] {
    let n = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    a.map(|v| v / n)
}

/// A member's material: regions of the section plane between planes
/// across it, regions[i] from planes[i] to planes[i + 1].
pub(crate) struct Stack<'a> {
    pub carriers: Carriers<'a>,
    pub planes: Vec<EndPlane>,
    pub regions: Vec<Region>,
}

/// One edge of a carrier face's outline in (u, plane): along the member at
/// u through prism `seg`, or across it at `plane` from u[0] to u[1].
#[derive(Clone, Copy, Debug)]
enum Item {
    Along {
        u: f64,
        seg: usize,
        up: bool,
    },
    Across {
        plane: usize,
        u: [f64; 2],
        forward: bool,
    },
}

impl Item {
    /// Its start and end as (u, plane).
    fn ends(&self) -> [(f64, usize); 2] {
        match *self {
            Item::Along { u, seg, up } => {
                if up {
                    [(u, seg), (u, seg + 1)]
                } else {
                    [(u, seg + 1), (u, seg)]
                }
            }
            Item::Across { plane, u, forward } => {
                if forward {
                    [(u[0], plane), (u[1], plane)]
                } else {
                    [(u[1], plane), (u[0], plane)]
                }
            }
        }
    }
}

/// The parts of the intervals `a` not covered by `b`.
fn minus(a: &[[f64; 2]], b: &[[f64; 2]], tol: f64) -> Vec<[f64; 2]> {
    let mut out = Vec::new();
    for &[lo, hi] in a {
        let mut start = lo;
        for &[blo, bhi] in b {
            if bhi <= start + tol || blo >= hi - tol {
                continue;
            }
            if blo > start + tol {
                out.push([start, blo]);
            }
            start = start.max(bhi);
        }
        if hi > start + tol {
            out.push([start, hi]);
        }
    }
    out
}

/// An edge and its two vertices: (edge, start, end).
type Ends = (u32, u32, u32);

/// Shared vertices and edges, found again by where they are.
struct Registry {
    tol: f64,
    vertices: Vec<(P2, usize, u32)>,
    alongs: Vec<(P2, usize, Ends)>,
    acrosses: Vec<(usize, Carrier, [f64; 2], Ends)>,
}

impl Registry {
    fn vertex(&mut self, b: &mut Builder, stack: &Stack, p: P2, plane: usize) -> u32 {
        let near = |q: P2| (q[0] - p[0]).hypot(q[1] - p[1]) < self.tol;
        if let Some(&(_, _, v)) = self
            .vertices
            .iter()
            .find(|&&(q, i, _)| i == plane && near(q))
        {
            return v;
        }
        let v = b.vertex([p[0], p[1], stack.planes[plane].z(p)]);
        self.vertices.push((p, plane, v));
        v
    }

    /// The edge along the member at p through prism `seg`: (edge, its lower
    /// vertex, its upper).
    fn along(
        &mut self,
        b: &mut Builder,
        stack: &Stack,
        p: P2,
        seg: usize,
    ) -> Result<Ends, SheetError> {
        let near = |q: P2| (q[0] - p[0]).hypot(q[1] - p[1]) < self.tol;
        if let Some(&(_, _, e)) = self.alongs.iter().find(|&&(q, i, _)| i == seg && near(q)) {
            return Ok(e);
        }
        let (lo, hi) = (stack.planes[seg].z(p), stack.planes[seg + 1].z(p));
        let line = CurveGeometry::Line {
            origin: [p[0], p[1], lo],
            direction: [0.0, 0.0, 1.0],
        };
        let edge = b.edge(line, span(0.0, hi - lo)?, false);
        let e = (
            edge,
            self.vertex(b, stack, p, seg),
            self.vertex(b, stack, p, seg + 1),
        );
        self.alongs.push((p, seg, e));
        Ok(e)
    }

    /// The edge across the member at `plane` on carrier c from u[0] to
    /// u[1]: (edge, its start, its end) as a curve, and its vertices at u[0]
    /// and u[1].
    fn across(
        &mut self,
        b: &mut Builder,
        stack: &Stack,
        plane: usize,
        c: Carrier,
        u: [f64; 2],
    ) -> Result<(Ends, [u32; 2]), SheetError> {
        let tol = self.tol;
        let same = |v: [f64; 2]| (v[0] - u[0]).abs() < tol && (v[1] - u[1]).abs() < tol;
        if let Some(&(_, _, _, e)) = self
            .acrosses
            .iter()
            .find(|&&(i, k, v, _)| i == plane && k == c && same(v))
        {
            return Ok(ordered(e, natural(stack, c, u)));
        }
        let cs = &stack.carriers;
        let pl = stack.planes[plane];
        let (pa, pb) = (cs.point(c, u[0]), cs.point(c, u[1]));
        let edge = match cs.path(c) {
            Path::Line { .. } => {
                let (a3, b3) = ([pa[0], pa[1], pl.z(pa)], [pb[0], pb[1], pl.z(pb)]);
                let d = [b3[0] - a3[0], b3[1] - a3[1], b3[2] - a3[2]];
                let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
                let line = CurveGeometry::Line {
                    origin: a3,
                    direction: unit(d),
                };
                b.edge(line, span(0.0, len)?, false)
            }
            Path::Arc { center, r, .. } => {
                let [ta, tb] = u.map(|v| angle(stack, c, v));
                let (curve, phi) =
                    cylinder_cut([center[0], center[1], 0.0], AXES, r, pl.z(center), pl.g);
                b.edge(curve, span(ta.min(tb) - phi, ta.max(tb) - phi)?, false)
            }
        };
        let e = (
            edge,
            self.vertex(b, stack, pa, plane),
            self.vertex(b, stack, pb, plane),
        );
        self.acrosses.push((plane, c, u, e));
        Ok(ordered(e, natural(stack, c, u)))
    }
}

/// An edge stored by its vertices at u[0] and u[1], as (edge, start, end)
/// in curve order with those vertices.
fn ordered((edge, va, vb): Ends, natural: bool) -> (Ends, [u32; 2]) {
    let e = if natural {
        (edge, va, vb)
    } else {
        (edge, vb, va)
    };
    (e, [va, vb])
}

const AXES: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

/// Whether a carrier's edge from u[0] to u[1] runs that way as a curve.
fn natural(stack: &Stack, c: Carrier, u: [f64; 2]) -> bool {
    match stack.carriers.path(c) {
        Path::Line { .. } => true,
        Path::Arc { .. } => {
            let [ta, tb] = u.map(|v| angle(stack, c, v));
            ta < tb
        }
    }
}

/// The angle round an arc carrier at u, from 0 up over the whole carrier.
fn angle(stack: &Stack, c: Carrier, u: f64) -> f64 {
    match stack.carriers.path(c) {
        Path::Arc {
            start, sign, sweep, ..
        } => {
            let shift = if start.min(start + sign * sweep) < 0.0 {
                TAU
            } else {
                0.0
            };
            start + shift + sign * u
        }
        Path::Line { .. } => u,
    }
}

/// The use of an edge from vertex `from` to `to`, given which way it runs.
fn sense(e: Ends, from: u32) -> Orientation {
    if e.1 == from {
        Orientation::Forward
    } else {
        Orientation::Reverse
    }
}

/// The member: a face per carrier along the stack, a plane face per step
/// and end, and the holes.
pub(crate) fn solid(id: &str, stack: &Stack, holes: &[Hole]) -> Result<BrepEnvelope, SheetError> {
    let mut b = Builder::new(id.to_string(), accuracy())?;
    let pierced = drill(&mut b, holes)?;
    let reach = stack.carriers.reach();
    let tol = 1e-7 * reach.max(1.0);
    let mut reg = Registry {
        tol,
        vertices: Vec::new(),
        alongs: Vec::new(),
        acrosses: Vec::new(),
    };
    let n = stack.regions.len();
    let mut spans: BTreeMap<Carrier, Vec<Vec<[f64; 2]>>> = BTreeMap::new();
    for (i, region) in stack.regions.iter().enumerate() {
        for p in region.iter().flatten() {
            spans
                .entry(p.carrier)
                .or_insert_with(|| vec![Vec::new(); n])[i]
                .push(p.u);
        }
    }
    let z_range = [
        stack.planes[0].z0 - stack.planes[0].slope() * reach - 1.0,
        stack.planes[n].z0 + stack.planes[n].slope() * reach + 1.0,
    ];
    let mut at_plane: Vec<Vec<(Carrier, [f64; 2])>> = vec![Vec::new(); n + 1];
    for (&c, per_seg) in spans.iter_mut() {
        for s in per_seg.iter_mut() {
            s.sort_by(|a, b| a[0].total_cmp(&b[0]));
        }
        let mut items = Vec::new();
        for (seg, s) in per_seg.iter().enumerate() {
            for &[a, bb] in s {
                items.push(Item::Along {
                    u: a,
                    seg,
                    up: false,
                });
                items.push(Item::Along {
                    u: bb,
                    seg,
                    up: true,
                });
            }
        }
        for plane in 0..=n {
            let none: &[[f64; 2]] = &[];
            let below = if plane > 0 {
                &per_seg[plane - 1][..]
            } else {
                none
            };
            let above = if plane < n { &per_seg[plane][..] } else { none };
            for (u, forward) in minus(above, below, tol)
                .into_iter()
                .map(|u| (u, true))
                .chain(minus(below, above, tol).into_iter().map(|u| (u, false)))
            {
                items.push(Item::Across { plane, u, forward });
                at_plane[plane].push((c, u));
            }
        }
        for l in chain_items(items, tol)? {
            carrier_face(
                &mut b, &mut reg, stack, c, &l, per_seg, &pierced, holes, z_range,
            )?;
        }
    }
    for (plane, pieces) in at_plane.into_iter().enumerate() {
        cross_faces(&mut b, &mut reg, stack, plane, pieces, reach)?;
    }
    Ok(b.finish_solid()?)
}

fn chain_items(mut items: Vec<Item>, tol: f64) -> Result<Vec<Vec<Item>>, SheetError> {
    let mut loops = Vec::new();
    while let Some(first) = items.pop() {
        let mut l = vec![first];
        loop {
            let (u, level) = l[l.len() - 1].ends()[1];
            let meets = |it: &Item| {
                let (v, k) = it.ends()[0];
                k == level && (v - u).abs() < tol
            };
            if meets(&l[0]) {
                break;
            }
            let next: Vec<usize> = (0..items.len()).filter(|&i| meets(&items[i])).collect();
            match next.as_slice() {
                [i] => l.push(items.swap_remove(*i)),
                _ => {
                    return Err(SheetError::Kernel(format!(
                        "a member face does not close at u = {u}, plane {level}"
                    )))
                }
            }
        }
        loops.push(l);
    }
    Ok(loops)
}

/// One face of carrier c, its outline `l`, with the rings of the holes
/// through it that lie inside.
#[allow(clippy::too_many_arguments)]
fn carrier_face(
    b: &mut Builder,
    reg: &mut Registry,
    stack: &Stack,
    c: Carrier,
    l: &[Item],
    per_seg: &[Vec<[f64; 2]>],
    pierced: &Pierced,
    holes_of: &[Hole],
    z_range: [f64; 2],
) -> Result<(), SheetError> {
    let _ = holes_of;
    let cs = &stack.carriers;
    let path = cs.path(c);
    let key = match c {
        Carrier::Side(k, j) => format!("side.{k}.{j}"),
        Carrier::Cut(k, j) => format!("cut.{k}.{j}"),
    };
    let mut ends = Vec::new();
    for it in l {
        let e = match *it {
            Item::Along { u, seg, up } => {
                let e = reg.along(b, stack, cs.point(c, u), seg)?;
                if up {
                    (e, e.1, e.2)
                } else {
                    (e, e.2, e.1)
                }
            }
            Item::Across { plane, u, forward } => {
                let (e, [va, vb]) = reg.across(b, stack, plane, c, u)?;
                if forward {
                    (e, va, vb)
                } else {
                    (e, vb, va)
                }
            }
        };
        ends.push(e);
    }
    let rings: Vec<&Ring> = match c {
        Carrier::Side(k, j) => pierced
            .get(&(k, j))
            .into_iter()
            .flatten()
            .filter(|(_, at, z)| {
                // In this face: the prism the hole is in has this carrier
                // there, on an interval that this outline runs along.
                let u = cs.param_of(c, *at);
                (0..per_seg.len()).any(|seg| {
                    let (lo, hi) = (stack.planes[seg].z(*at), stack.planes[seg + 1].z(*at));
                    *z > lo && *z < hi && per_seg[seg].iter().any(|&[a, bb]| {
                        u > a && u < bb && l.iter().any(|it| matches!(*it, Item::Along { u: v, seg: s, .. } if s == seg && (v - a).abs() < 1e-7))
                    })
                })
            })
            .map(|(r, _, _)| r)
            .collect(),
        Carrier::Cut(..) => Vec::new(),
    };
    match path {
        Path::Line { origin, dir, len } => {
            let frame = Frame3 {
                origin: [origin[0], origin[1], 0.0],
                x: [dir[0], dir[1], 0.0],
                y: [0.0, 0.0, 1.0],
                z: [dir[1], -dir[0], 0.0],
            };
            let uses = ends
                .iter()
                .map(|&(e, from, to)| plane_boundary(b, frame, e.0, from, to, sense(e, from)))
                .collect::<Result<Vec<_>, _>>()?;
            let holes = rings
                .iter()
                .map(|ring| {
                    ring.iter()
                        .map(|&(e, from, to, s)| plane_boundary(b, frame, e, from, to, s))
                        .collect::<Result<Vec<_>, _>>()
                })
                .collect::<Result<Vec<_>, _>>()?;
            let size = len.abs() + 1.0;
            b.face_with_holes(
                &key,
                SurfaceGeometry::Plane { frame },
                [[-size, 2.0 * size], z_range],
                uses,
                holes,
            )?;
        }
        Path::Arc {
            center,
            r,
            ccw,
            sweep,
            ..
        } => {
            let cylinder = SurfaceGeometry::Cylinder {
                frame: Frame3 {
                    origin: [center[0], center[1], 0.0],
                    x: AXES[0],
                    y: AXES[1],
                    z: AXES[2],
                },
                radius: r,
            };
            let mut uses = Vec::new();
            for (it, &(e, from, to)) in l.iter().zip(&ends) {
                let s = sense(e, from);
                uses.push(match *it {
                    Item::Along { u, seg, .. } => {
                        let p = cs.point(c, u);
                        boundary(
                            e.0,
                            from,
                            to,
                            s,
                            uv_line([angle(stack, c, u), stack.planes[seg].z(p)], [0.0, 1.0]),
                        )
                    }
                    Item::Across { plane, u, .. } => {
                        let pl = stack.planes[plane];
                        if pl.slope() < 1e-12 {
                            boundary(e.0, from, to, s, uv_line([0.0, pl.z0], [1.0, 0.0]))
                        } else {
                            let lo = if angle(stack, c, u[0]) < angle(stack, c, u[1]) {
                                u[0]
                            } else {
                                u[1]
                            };
                            let hint = [angle(stack, c, lo), pl.z(cs.point(c, lo))];
                            projected_boundary(b, &cylinder, e.0, from, to, s, Some(hint))?
                        }
                    }
                });
            }
            let [t0, t1] = [0.0, sweep].map(|u| angle(stack, c, u));
            let face = b.face(&key, cylinder, [[t0.min(t1), t0.max(t1)], z_range], uses)?;
            if !ccw {
                b.set_face_sense(face, Orientation::Reverse)?;
            }
        }
    }
    Ok(())
}

/// The plane faces across the member at `plane`: its pieces chained into
/// loops, each outer loop a face with the loops inside it as holes.
fn cross_faces(
    b: &mut Builder,
    reg: &mut Registry,
    stack: &Stack,
    plane: usize,
    pieces: Vec<(Carrier, [f64; 2])>,
    reach: f64,
) -> Result<(), SheetError> {
    let cs = &stack.carriers;
    let tol = reg.tol * 10.0;
    let mut left = pieces;
    let mut loops: Vec<Vec<(Carrier, [f64; 2], bool)>> = Vec::new();
    while let Some((c, u)) = left.pop() {
        let mut l = vec![(c, u, true)];
        let start = cs.point(c, u[0]);
        let mut at = cs.point(c, u[1]);
        while (at[0] - start[0]).hypot(at[1] - start[1]) >= tol {
            let near = |p: P2| (p[0] - at[0]).hypot(p[1] - at[1]) < tol;
            let i = left
                .iter()
                .position(|&(k, v)| near(cs.point(k, v[0])) || near(cs.point(k, v[1])))
                .ok_or_else(|| {
                    SheetError::Kernel(format!(
                        "a face across the member at plane {plane} does not close"
                    ))
                })?;
            let (k, v) = left.swap_remove(i);
            let forward = near(cs.point(k, v[0]));
            at = cs.point(k, if forward { v[1] } else { v[0] });
            l.push((k, v, forward));
        }
        loops.push(l);
    }
    let edges = |l: &[(Carrier, [f64; 2], bool)]| -> Vec<Edge> {
        l.iter()
            .map(|&(c, u, f)| {
                if f {
                    cs.edge(c, u[0], u[1])
                } else {
                    cs.edge(c, u[1], u[0])
                }
            })
            .collect()
    };
    let outlines: Vec<Vec<Edge>> = loops.iter().map(|l| edges(l)).collect();
    let sample = |k: usize| outlines[k][0].at(0.5).0;
    let depth = |k: usize| {
        (0..loops.len())
            .filter(|&o| o != k && inside(outlines[o].iter(), sample(k)))
            .count()
    };
    let last = stack.planes.len() - 1;
    let out = if plane == 0 {
        -1.0
    } else if plane == last {
        1.0
    } else {
        let area = |i: usize| as_section(&stack.regions[i]).moments()[0];
        if area(plane - 1) > area(plane) {
            1.0
        } else {
            -1.0
        }
    };
    let pl = stack.planes[plane];
    let frame = pl.frame(out);
    let size = 2.0 * reach * (1.0 + pl.slope().powi(2)).sqrt() + 1.0;
    for k in (0..loops.len()).filter(|&k| depth(k) % 2 == 0) {
        let inner: Vec<usize> = (0..loops.len())
            .filter(|&h| depth(h) == depth(k) + 1 && inside(outlines[k].iter(), sample(h)))
            .collect();
        let mut uses_of = |l: &[(Carrier, [f64; 2], bool)]| -> Result<Vec<Use>, SheetError> {
            let mut uses = Vec::new();
            for &(c, u, forward) in l {
                let (e, [va, vb]) = reg.across(b, stack, plane, c, u)?;
                let (from, to) = if forward { (va, vb) } else { (vb, va) };
                uses.push(plane_boundary(b, frame, e.0, from, to, sense(e, from))?);
            }
            Ok(uses)
        };
        let outer = uses_of(&loops[k])?;
        let holes = inner
            .iter()
            .map(|&h| uses_of(&loops[h]))
            .collect::<Result<Vec<_>, _>>()?;
        let key = match plane {
            0 => "start".to_string(),
            p if p == last => "end".to_string(),
            p => format!("step.{p}.{k}"),
        };
        b.face_with_holes(
            &key,
            SurfaceGeometry::Plane { frame },
            [[-size, size]; 2],
            outer,
            holes,
        )?;
    }
    Ok(())
}
