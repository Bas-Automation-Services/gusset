//! A member rolled along an arc: its section turned about an axis in the
//! section's plane, by the angle its length subtends at the radius. Lines
//! of the section sweep planes, cylinders or cones, arcs sweep tori, each
//! corner a circle round the axis. Square ends, exact.

use crate::build::span;
use crate::section::{gauss, lowest, Edge, Section, P2};
use gusset_sheet::fold::{accuracy, Mass};
use gusset_sheet::SheetError;
use opengeometry::brep::{
    boundary, plane_boundary, uv_line, BrepEnvelope, Builder, CurveGeometry, Frame3, Orientation,
    SurfaceGeometry, Use,
};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::f64::consts::{PI, TAU};

type P3 = [f64; 3];

/// Where the arc's centre lies from the member's axis, in the section.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
pub enum Towards {
    #[serde(rename = "+x")]
    PlusX,
    #[serde(rename = "-x")]
    MinusX,
    #[serde(rename = "+y")]
    PlusY,
    #[serde(rename = "-y")]
    MinusY,
}

/// The member's axis bent round an arc of `radius`, its centre towards a
/// side of the section: `-y` rolls an I about its strong axis into an arch.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Rolled {
    pub radius: f64,
    pub centre: Towards,
}

/// The turn: its centre C on the axis' side `e` at the radius, the axis of
/// turning through C along `a`, and the angle.
pub(crate) struct Turn {
    e: P2,
    radius: f64,
    angle: f64,
}

impl Turn {
    pub fn new(rolled: &Rolled, length: f64, section: &Section) -> Result<Turn, String> {
        let e = match rolled.centre {
            Towards::PlusX => [1.0, 0.0],
            Towards::MinusX => [-1.0, 0.0],
            Towards::PlusY => [0.0, 1.0],
            Towards::MinusY => [0.0, -1.0],
        };
        let r = rolled.radius;
        let angle = length / r;
        let nearest = -lowest(&section.outer, [-e[0], -e[1]]);
        if !(r > nearest + 1e-6) {
            return Err(format!(
                "a radius of {r} runs inside the section; it needs more than {nearest}"
            ));
        }
        if !(angle < TAU - 1e-9) {
            return Err("the arc turns a full circle or more".into());
        }
        Ok(Turn {
            e,
            radius: r,
            angle,
        })
    }

    fn c(&self) -> P3 {
        [self.radius * self.e[0], self.radius * self.e[1], 0.0]
    }

    /// From the centre towards the member at the start: φ = 0.
    fn x(&self) -> P3 {
        [-self.e[0], -self.e[1], 0.0]
    }

    /// The way the member leaves its start.
    fn y(&self) -> P3 {
        [0.0, 0.0, 1.0]
    }

    /// The axis of turning: x × y.
    fn a(&self) -> P3 {
        cross(self.x(), self.y())
    }

    /// A section point's distance from the axis of turning, and its height
    /// along it.
    fn rho_h(&self, p: P2) -> (f64, f64) {
        let d = sub([p[0], p[1], 0.0], self.c());
        (dot(d, self.x()), dot(d, self.a()))
    }

    /// The section point p turned by φ.
    fn at(&self, p: P2, phi: f64) -> P3 {
        let (rho, h) = self.rho_h(p);
        add(
            add(self.c(), scale(self.a(), h)),
            add(
                scale(self.x(), rho * phi.cos()),
                scale(self.y(), rho * phi.sin()),
            ),
        )
    }

    /// A vector of the section's plane turned by φ.
    fn turn(&self, v: P3, phi: f64) -> P3 {
        let (x, y, a) = (self.x(), self.y(), self.a());
        let (s, c) = phi.sin_cos();
        add(
            scale(a, dot(v, a)),
            add(
                scale(x, dot(v, x) * c - dot(v, y) * s),
                scale(y, dot(v, x) * s + dot(v, y) * c),
            ),
        )
    }

    /// The arc length along the line through the section's centroid.
    pub fn centroid_length(&self, section: &Section) -> f64 {
        let p = section.props();
        self.rho_h(p.centroid).0 * self.angle
    }
}

/// Volume, surface and centre of mass by Pappus: each bit of the section
/// sweeps its distance from the axis of turning times the angle.
pub(crate) fn mass(section: &Section, turn: &Turn) -> Mass {
    let [a0, sx, sy, xx, yy, xy] = section.moments();
    let (e, r, th) = (turn.e, turn.radius, turn.angle);
    let s = [sx, sy];
    let quad =
        |u: P2, v: P2| u[0] * v[0] * xx + (u[0] * v[1] + u[1] * v[0]) * xy + u[1] * v[1] * yy;
    let es = e[0] * s[0] + e[1] * s[1];
    // ∫ρ dA, ∫ρ h dA, ∫ρ² dA with ρ = R - e·p, h = a·p.
    let a2 = [turn.a()[0], turn.a()[1]];
    let m1 = r * a0 - es;
    let mh = r * (a2[0] * s[0] + a2[1] * s[1]) - quad(e, a2);
    let m2 = r * r * a0 - 2.0 * r * es + quad(e, e);
    let volume = th * m1;
    let first = add(
        add(scale(turn.c(), th * m1), scale(turn.a(), th * mh)),
        add(
            scale(turn.x(), th.sin() * m2),
            scale(turn.y(), (1.0 - th.cos()) * m2),
        ),
    );
    let sides: f64 = std::iter::once(&section.outer)
        .chain(&section.holes)
        .flatten()
        .map(|edge| {
            gauss()
                .iter()
                .map(|&(t, w)| {
                    let (p, d) = edge.at(t);
                    w * turn.rho_h(p).0 * d[0].hypot(d[1])
                })
                .sum::<f64>()
        })
        .sum();
    Mass {
        volume,
        area: 2.0 * a0 + th * sides,
        center_of_mass: scale(first, 1.0 / volume),
    }
}

/// The surface an edge sweeps, its own outward normal at a point, and the
/// (u, v) of a point on it.
enum Swept {
    Plane(Frame3),
    Cylinder(Frame3, f64),
    /// Apex frame, semi-angle; flipped when its axis runs against a.
    Cone(Frame3, f64),
    Torus(Frame3, f64, f64),
}

impl Swept {
    fn surface(&self) -> SurfaceGeometry {
        match *self {
            Swept::Plane(frame) => SurfaceGeometry::Plane { frame },
            Swept::Cylinder(frame, radius) => SurfaceGeometry::Cylinder { frame, radius },
            Swept::Cone(frame, semi_angle) => SurfaceGeometry::Cone { frame, semi_angle },
            Swept::Torus(frame, major_radius, minor_radius) => SurfaceGeometry::Torus {
                frame,
                major_radius,
                minor_radius,
            },
        }
    }

    /// Which way u runs as the member turns.
    fn spin(&self) -> f64 {
        match *self {
            Swept::Cone(f, _) if f.y[2] < 0.0 => -1.0,
            _ => 1.0,
        }
    }

    fn frame(&self) -> Frame3 {
        match *self {
            Swept::Plane(f) | Swept::Cylinder(f, _) | Swept::Cone(f, _) | Swept::Torus(f, ..) => f,
        }
    }

    /// The point in the frame, and its angle round the frame's z from x,
    /// from 0 up.
    fn local(&self, p: P3) -> (P3, f64) {
        let f = self.frame();
        let d = sub(p, f.origin);
        let l = [dot(d, f.x), dot(d, f.y), dot(d, f.z)];
        (l, l[1].atan2(l[0]).rem_euclid(TAU))
    }

    /// The surface's normal at p (its own sense).
    fn normal(&self, p: P3) -> P3 {
        let f = self.frame();
        let (l, u) = self.local(p);
        let radial = add(scale(f.x, u.cos()), scale(f.y, u.sin()));
        match *self {
            Swept::Plane(f) => f.z,
            Swept::Cylinder(..) => radial,
            Swept::Cone(_, alpha) => sub(scale(radial, alpha.cos()), scale(f.z, alpha.sin())),
            Swept::Torus(_, major, _) => {
                let rho = l[0].hypot(l[1]);
                unit(add(scale(radial, rho - major), scale(f.z, l[2])))
            }
        }
    }

    /// (u, v) at p, each angle within half a turn of `near`.
    fn uv(&self, p: P3, near: [f64; 2]) -> [f64; 2] {
        let (l, u) = self.local(p);
        let wrap = |mut t: f64, to: f64| {
            while t - to > PI {
                t -= TAU;
            }
            while to - t > PI {
                t += TAU;
            }
            t
        };
        match *self {
            Swept::Plane(_) => [l[0], l[1]],
            Swept::Cylinder(..) | Swept::Cone(..) => [wrap(u, near[0]), l[2]],
            Swept::Torus(_, major, _) => [
                wrap(u, near[0]),
                wrap(l[2].atan2(l[0].hypot(l[1]) - major), near[1]),
            ],
        }
    }
}

/// The surface edge e of the section sweeps, at the start.
fn swept(turn: &Turn, e: &Edge) -> Swept {
    let c = turn.c();
    let (x, y, a) = (turn.x(), turn.y(), turn.a());
    let frame = |origin: P3, flip: bool| {
        if flip {
            Frame3 {
                origin,
                x,
                y: scale(y, -1.0),
                z: scale(a, -1.0),
            }
        } else {
            Frame3 { origin, x, y, z: a }
        }
    };
    match (e.arc, e.radius()) {
        (Some(arc), Some(r)) => {
            let (rho, h) = turn.rho_h(arc.center);
            Swept::Torus(frame(add(c, scale(a, h)), false), rho, r)
        }
        _ => {
            let ((r1, h1), (r2, h2)) = (turn.rho_h(e.from), turn.rho_h(e.to));
            let size = (r1 - r2).hypot(h1 - h2);
            if (r1 - r2).abs() < 1e-9 * size {
                Swept::Cylinder(frame(c, false), r1)
            } else if (h1 - h2).abs() < 1e-9 * size {
                Swept::Plane(frame(add(c, scale(a, h1)), false))
            } else {
                // Where the line meets the axis of turning.
                let t = -r1 / (r2 - r1);
                let apex = h1 + t * (h2 - h1);
                let alpha = ((r2 - r1) / (h2 - h1)).abs().atan();
                Swept::Cone(frame(add(c, scale(a, apex)), h1 < apex), alpha)
            }
        }
    }
}

pub(crate) fn solid(id: &str, section: &Section, turn: &Turn) -> Result<BrepEnvelope, SheetError> {
    let mut b = Builder::new(id.to_string(), accuracy())?;
    let th = turn.angle;
    let (xy, z) = ([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], [0.0, 0.0, 1.0]);
    let mut caps: [Vec<Vec<Use>>; 2] = [Vec::new(), Vec::new()];
    let start = Frame3 {
        origin: [0.0; 3],
        x: xy[0],
        y: scale(xy[1], -1.0),
        z: scale(z, -1.0),
    };
    let end = Frame3 {
        origin: turn.at([0.0, 0.0], th),
        x: turn.turn(xy[0], th),
        y: turn.turn(xy[1], th),
        z: turn.turn(z, th),
    };
    for (k, l) in std::iter::once(&section.outer)
        .chain(&section.holes)
        .enumerate()
    {
        let n = l.len();
        let v: Vec<[u32; 2]> = l
            .iter()
            .map(|e| [0.0, th].map(|phi| b.vertex(turn.at(e.from, phi))))
            .collect();
        // Each corner's circle round the axis of turning.
        let round: Vec<u32> = l
            .iter()
            .map(|e| {
                let (rho, h) = turn.rho_h(e.from);
                let frame = Frame3 {
                    origin: add(turn.c(), scale(turn.a(), h)),
                    x: turn.x(),
                    y: turn.y(),
                    z: turn.a(),
                };
                Ok(b.edge(
                    CurveGeometry::Circle { frame, radius: rho },
                    span(0.0, th)?,
                    false,
                ))
            })
            .collect::<Result<_, SheetError>>()?;
        let mut rims: [Vec<(u32, u32, u32, Orientation)>; 2] = [Vec::new(), Vec::new()];
        for (j, e) in l.iter().enumerate() {
            let next = (j + 1) % n;
            // The edge at both ends: as a curve, and whether it runs from j.
            let mut rim = [(0, Orientation::Forward); 2];
            for (k, phi) in [0.0, th].into_iter().enumerate() {
                let (edge, sense) = match (e.arc, e.radius(), e.angles()) {
                    (Some(arc), Some(r), Some((s0, sweep))) => {
                        let frame = Frame3 {
                            origin: turn.at(arc.center, phi),
                            x: turn.turn(xy[0], phi),
                            y: turn.turn(xy[1], phi),
                            z: turn.turn(z, phi),
                        };
                        let (lo, hi) = (s0.min(s0 + sweep), s0.max(s0 + sweep));
                        let sense = if sweep > 0.0 {
                            Orientation::Forward
                        } else {
                            Orientation::Reverse
                        };
                        (
                            b.edge(
                                CurveGeometry::Circle { frame, radius: r },
                                span(lo, hi)?,
                                false,
                            ),
                            sense,
                        )
                    }
                    _ => {
                        let (p, q) = (turn.at(e.from, phi), turn.at(e.to, phi));
                        let d = sub(q, p);
                        let len = dot(d, d).sqrt();
                        let line = CurveGeometry::Line {
                            origin: p,
                            direction: scale(d, 1.0 / len),
                        };
                        (b.edge(line, span(0.0, len)?, false), Orientation::Forward)
                    }
                };
                rim[k] = (edge, sense);
                rims[k].push((edge, v[j][k], v[next][k], sense));
            }
            let sw = swept(turn, e);
            let surface = sw.surface();
            // Its outward side at the start, from the section: right of the edge.
            let (m, d) = e.at(0.5);
            let len = d[0].hypot(d[1]);
            let out = [d[1] / len, -d[0] / len, 0.0];
            let p = [m[0], m[1], 0.0];
            let flipped = dot(sw.normal(p), out) < 0.0;
            // Angles near the edge's middle at the start.
            let near = sw.uv(turn.at(m, 0.0), [sw.local(turn.at(m, 0.0)).1, 0.0]);
            let flip = |o: Orientation| {
                if o == Orientation::Forward {
                    Orientation::Reverse
                } else {
                    Orientation::Forward
                }
            };
            let uses: Vec<Use> = if let Swept::Plane(frame) = sw {
                vec![
                    plane_boundary(&b, frame, rim[0].0, v[j][0], v[next][0], rim[0].1)?,
                    plane_boundary(
                        &b,
                        frame,
                        round[next],
                        v[next][0],
                        v[next][1],
                        Orientation::Forward,
                    )?,
                    plane_boundary(&b, frame, rim[1].0, v[next][1], v[j][1], flip(rim[1].1))?,
                    plane_boundary(&b, frame, round[j], v[j][1], v[j][0], Orientation::Reverse)?,
                ]
            } else {
                // Every edge is a line in (u, v): the corners' circles at
                // their v, the ends at their u.
                let spin = sw.spin();
                let u_at = |phi: f64| near[0] + spin * phi;
                let v_of = |p: P2| sw.uv(turn.at(p, 0.0), near)[1];
                let fz = sw.frame().z;
                let rim_line = |k: usize| match (e.arc, e.radius(), e.angles()) {
                    (Some(arc), Some(r), Some((s0, sweep))) => {
                        let lo = s0.min(s0 + sweep);
                        // The tube angle turns with the circle's, or against it.
                        let fx = sw.frame().x;
                        let sigma = fx[0] * fz[1] - fx[1] * fz[0];
                        let at =
                            |t: f64| [arc.center[0] + r * t.cos(), arc.center[1] + r * t.sin()];
                        uv_line(
                            [u_at([0.0, th][k]), v_of(at(lo)) - sigma * lo],
                            [0.0, sigma],
                        )
                    }
                    _ => {
                        let d = [e.to[0] - e.from[0], e.to[1] - e.from[1]];
                        let rate = (d[0] * fz[0] + d[1] * fz[1]) / d[0].hypot(d[1]);
                        uv_line([u_at([0.0, th][k]), v_of(e.from)], [0.0, rate])
                    }
                };
                vec![
                    boundary(rim[0].0, v[j][0], v[next][0], rim[0].1, rim_line(0)),
                    boundary(
                        round[next],
                        v[next][0],
                        v[next][1],
                        Orientation::Forward,
                        uv_line([u_at(0.0), v_of(e.to)], [spin, 0.0]),
                    ),
                    boundary(rim[1].0, v[next][1], v[j][1], flip(rim[1].1), rim_line(1)),
                    boundary(
                        round[j],
                        v[j][1],
                        v[j][0],
                        Orientation::Reverse,
                        uv_line([u_at(0.0), v_of(e.from)], [spin, 0.0]),
                    ),
                ]
            };
            // Bounds round the loop: its corners and middles, in (u, v).
            let mut lo = [f64::INFINITY; 2];
            let mut hi = [f64::NEG_INFINITY; 2];
            for t in [0.0, 0.25, 0.5, 0.75, 1.0] {
                for phi in [0.0, th * 0.5, th] {
                    let q = sw.uv(turn.at(e.at(t).0, phi), near);
                    for i in 0..2 {
                        lo[i] = lo[i].min(q[i]);
                        hi[i] = hi[i].max(q[i]);
                    }
                }
            }
            let pad = [0.1 * (hi[0] - lo[0]) + 1e-3, 0.1 * (hi[1] - lo[1]) + 1e-3];
            let bounds = [
                [lo[0] - pad[0], hi[0] + pad[0]],
                [lo[1] - pad[1], hi[1] + pad[1]],
            ];
            let face = b.face(&format!("side.{k}.{j}"), surface, bounds, uses)?;
            if flipped {
                b.set_face_sense(face, Orientation::Reverse)?;
            }
        }
        for (k, frame) in [start, end].into_iter().enumerate() {
            let uses = rims[k]
                .iter()
                .map(|&(e, from, to, s)| plane_boundary(&b, frame, e, from, to, s))
                .collect::<Result<Vec<_>, _>>()?;
            caps[k].push(uses);
        }
    }
    let reach = section
        .outer
        .iter()
        .map(|e| e.from[0].hypot(e.from[1]) + e.radius().unwrap_or(0.0))
        .fold(0.0, f64::max);
    let size = 2.0 * reach + 1.0;
    for (k, (key, frame)) in [("start", start), ("end", end)].into_iter().enumerate() {
        let mut loops = std::mem::take(&mut caps[k]).into_iter();
        let outer = loops.next().expect("an outer loop");
        b.face_with_holes(
            key,
            SurfaceGeometry::Plane { frame },
            [[-size, size]; 2],
            outer,
            loops.collect(),
        )?;
    }
    Ok(b.finish_solid()?)
}

fn add(a: P3, b: P3) -> P3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn scale(a: P3, s: f64) -> P3 {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: P3, b: P3) -> P3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit(a: P3) -> P3 {
    scale(a, 1.0 / dot(a, a).sqrt())
}
