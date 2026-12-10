//! A member as a stack of prisms: between planes across it, each a region
//! of the section plane run along the member. A member without notches is
//! one prism; a notch or cope at an end makes the end's prism the section
//! less a rectangle.
//!
//! Every edge of a region lies on a carrier: an edge of the section, or a
//! side of a removed rectangle. A carrier's faces along the whole stack are
//! one face (a plane or a cylinder) whose outline steps where the regions
//! change; the steps between prisms are plane faces across the member.

use crate::holes::section_edge;
use crate::section::{Arc, Edge, Section, P2};
use std::f64::consts::TAU;

/// What an outline edge lies on: an edge of the section (loop, index), or a
/// side of a removed rectangle (cut, side: 0 its low x, 1 its high y, 2 its
/// high x, 3 its low y; run clockwise round the rectangle).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) enum Carrier {
    Side(usize, usize),
    Cut(usize, usize),
}

/// A piece of a region's outline: part of a carrier, from u[0] to u[1]
/// along it (a length along a line, an angle round an arc).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Piece {
    pub edge: Edge,
    pub carrier: Carrier,
    pub u: [f64; 2],
}

/// A region: its outer loop first, then its holes; material on the left.
pub(crate) type Region = Vec<Vec<Piece>>;

/// A rectangle taken out of the section.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Cutout {
    pub lo: P2,
    pub hi: P2,
}

impl Cutout {
    fn contains(&self, p: P2) -> bool {
        p[0] > self.lo[0] && p[0] < self.hi[0] && p[1] > self.lo[1] && p[1] < self.hi[1]
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum Path {
    Line {
        origin: P2,
        dir: P2,
        len: f64,
    },
    Arc {
        center: P2,
        r: f64,
        start: f64,
        sign: f64,
        sweep: f64,
        ccw: bool,
    },
}

/// The carriers of a section and its cutouts.
pub(crate) struct Carriers<'a> {
    pub section: &'a Section,
    pub cuts: &'a [Cutout],
}

impl Carriers<'_> {
    pub fn path(&self, c: Carrier) -> Path {
        match c {
            Carrier::Side(k, j) => {
                let e = section_edge(self.section, (k, j));
                match (e.arc, e.radius(), e.angles()) {
                    (Some(a), Some(r), Some((start, sweep))) => Path::Arc {
                        center: a.center,
                        r,
                        start,
                        sign: sweep.signum(),
                        sweep: sweep.abs(),
                        ccw: a.ccw,
                    },
                    _ => {
                        let d = [e.to[0] - e.from[0], e.to[1] - e.from[1]];
                        let len = d[0].hypot(d[1]);
                        Path::Line {
                            origin: e.from,
                            dir: [d[0] / len, d[1] / len],
                            len,
                        }
                    }
                }
            }
            Carrier::Cut(n, s) => {
                let Cutout { lo, hi } = self.cuts[n];
                let (origin, dir, len) = match s {
                    0 => ([lo[0], lo[1]], [0.0, 1.0], hi[1] - lo[1]),
                    1 => ([lo[0], hi[1]], [1.0, 0.0], hi[0] - lo[0]),
                    2 => ([hi[0], hi[1]], [0.0, -1.0], hi[1] - lo[1]),
                    _ => ([hi[0], lo[1]], [-1.0, 0.0], hi[0] - lo[0]),
                };
                Path::Line { origin, dir, len }
            }
        }
    }

    pub fn point(&self, c: Carrier, u: f64) -> P2 {
        match self.path(c) {
            Path::Line { origin, dir, .. } => [origin[0] + u * dir[0], origin[1] + u * dir[1]],
            Path::Arc {
                center,
                r,
                start,
                sign,
                ..
            } => {
                let t = start + sign * u;
                [center[0] + r * t.cos(), center[1] + r * t.sin()]
            }
        }
    }

    pub fn param_of(&self, c: Carrier, p: P2) -> f64 {
        match self.path(c) {
            Path::Line { origin, dir, .. } => {
                (p[0] - origin[0]) * dir[0] + (p[1] - origin[1]) * dir[1]
            }
            Path::Arc {
                center,
                start,
                sign,
                ..
            } => {
                let t = (p[1] - center[1]).atan2(p[0] - center[0]);
                let u = ((t - start) * sign).rem_euclid(TAU);
                if u > TAU - 1e-6 {
                    u - TAU
                } else {
                    u
                }
            }
        }
    }

    fn length(&self, c: Carrier) -> f64 {
        match self.path(c) {
            Path::Line { len, .. } => len,
            Path::Arc { sweep, .. } => sweep,
        }
    }

    /// The part of a carrier from u = a to b, run that way.
    pub fn edge(&self, c: Carrier, a: f64, b: f64) -> Edge {
        let (from, to) = (self.point(c, a), self.point(c, b));
        let arc = match self.path(c) {
            Path::Line { .. } => None,
            Path::Arc { center, sign, .. } => Some(Arc {
                center,
                ccw: (sign > 0.0) == (b > a),
            }),
        };
        Edge { from, to, arc }
    }

    /// The farthest the section reaches from its origin.
    pub fn reach(&self) -> f64 {
        self.section
            .outer
            .iter()
            .map(|e| e.from[0].hypot(e.from[1]) + e.radius().unwrap_or(0.0))
            .fold(0.0, f64::max)
    }

    /// The whole section as a region.
    pub fn whole(&self) -> Region {
        std::iter::once(&self.section.outer)
            .chain(&self.section.holes)
            .enumerate()
            .map(|(k, l)| {
                (0..l.len())
                    .map(|j| {
                        let c = Carrier::Side(k, j);
                        Piece {
                            edge: l[j],
                            carrier: c,
                            u: [0.0, self.length(c)],
                        }
                    })
                    .collect()
            })
            .collect()
    }

    /// Where two carriers' parts meet or touch, as u along the first: their
    /// crossings and the second's ends that lie on the first.
    fn meets(&self, a: (Carrier, [f64; 2]), b: (Carrier, [f64; 2]), tol: f64) -> Vec<f64> {
        let on = |c: (Carrier, [f64; 2]), p: P2| {
            let u = self.param_of(c.0, p);
            let q = self.point(c.0, u);
            ((q[0] - p[0]).hypot(q[1] - p[1]) < tol && u > c.1[0] - tol && u < c.1[1] + tol)
                .then_some(u)
        };
        let mut points = Vec::new();
        for u in b.1 {
            points.push(self.point(b.0, u));
        }
        match (self.path(a.0), self.path(b.0)) {
            (
                Path::Line {
                    origin: o1,
                    dir: d1,
                    ..
                },
                Path::Line {
                    origin: o2,
                    dir: d2,
                    ..
                },
            ) => {
                let den = d1[0] * d2[1] - d1[1] * d2[0];
                if den.abs() > 1e-12 {
                    let w = [o2[0] - o1[0], o2[1] - o1[1]];
                    let s = (w[0] * d2[1] - w[1] * d2[0]) / den;
                    points.push([o1[0] + s * d1[0], o1[1] + s * d1[1]]);
                }
            }
            (Path::Line { origin, dir, .. }, Path::Arc { center, r, .. })
            | (Path::Arc { center, r, .. }, Path::Line { origin, dir, .. }) => {
                let w = [center[0] - origin[0], center[1] - origin[1]];
                let along = w[0] * dir[0] + w[1] * dir[1];
                let off = w[0] * dir[1] - w[1] * dir[0];
                if off.abs() <= r {
                    let half = (r * r - off * off).sqrt();
                    for t in [along - half, along + half] {
                        points.push([origin[0] + t * dir[0], origin[1] + t * dir[1]]);
                    }
                }
            }
            _ => {}
        }
        points
            .into_iter()
            .filter(|&p| on(b, p).is_some())
            .filter_map(|p| on(a, p))
            .collect()
    }

    /// The section less the cutouts `active`, or why that leaves no one
    /// piece of material.
    pub fn without(&self, active: &[usize]) -> Result<Region, String> {
        if active.is_empty() {
            return Ok(self.whole());
        }
        let scale = self.reach().max(1.0);
        let tol = 1e-9 * scale;
        let mut curves: Vec<(Carrier, [f64; 2])> = self
            .whole()
            .iter()
            .flatten()
            .map(|p| (p.carrier, p.u))
            .collect();
        for &n in active {
            for s in 0..4 {
                let c = Carrier::Cut(n, s);
                curves.push((c, [0.0, self.length(c)]));
            }
        }
        let mut pieces = Vec::new();
        for (i, &a) in curves.iter().enumerate() {
            let mut us = vec![a.1[0], a.1[1]];
            for (j, &b) in curves.iter().enumerate() {
                let different = matches!(a.0, Carrier::Cut(..)) || matches!(b.0, Carrier::Cut(..));
                if i != j && different {
                    us.extend(self.meets(a, b, 1e-7 * scale));
                }
            }
            us.retain(|&u| u >= a.1[0] - tol && u <= a.1[1] + tol);
            us.sort_by(f64::total_cmp);
            us.dedup_by(|x, y| (*x - *y).abs() < 1e-7 * scale);
            for w in us.windows(2) {
                let piece = Piece {
                    edge: self.edge(a.0, w[0], w[1]),
                    carrier: a.0,
                    u: [w[0], w[1]],
                };
                // The material side, just left of its middle.
                let (m, d) = piece.edge.at(0.5);
                let len = d[0].hypot(d[1]);
                let q = [
                    m[0] - 1e-6 * scale * d[1] / len,
                    m[1] + 1e-6 * scale * d[0] / len,
                ];
                let outside = |except: Option<usize>| {
                    active
                        .iter()
                        .all(|&n| Some(n) == except || !self.cuts[n].contains(q))
                };
                let keep = match a.0 {
                    Carrier::Side(..) => outside(None),
                    Carrier::Cut(n, _) => outside(Some(n)) && contains(self.section, q),
                };
                if keep {
                    pieces.push(piece);
                }
            }
        }
        let loops = chain(pieces, 1e-6 * scale)?;
        let mut outer = Vec::new();
        let mut holes = Vec::new();
        for l in loops {
            let l = self.merged(l);
            let edges: Vec<Edge> = l.iter().map(|p| p.edge).collect();
            let area = Section {
                outer: edges,
                holes: Vec::new(),
            }
            .moments()[0];
            if area > 0.0 {
                outer.push(l);
            } else {
                holes.push(l);
            }
        }
        match outer.len() {
            0 => Err("it takes the whole section".into()),
            1 => Ok(std::iter::once(outer.remove(0)).chain(holes).collect()),
            _ => Err("it cuts the member in two".into()),
        }
    }

    /// The loop with neighbouring pieces of one carrier joined.
    fn merged(&self, l: Vec<Piece>) -> Vec<Piece> {
        let mut out: Vec<Piece> = Vec::new();
        for p in l {
            match out.last_mut() {
                Some(last) if last.carrier == p.carrier && (last.u[1] - p.u[0]).abs() < 1e-9 => {
                    last.u[1] = p.u[1];
                    last.edge = self.edge(p.carrier, last.u[0], last.u[1]);
                }
                _ => out.push(p),
            }
        }
        if out.len() > 1 {
            let (first, last) = (out[0], out[out.len() - 1]);
            if first.carrier == last.carrier && (last.u[1] - first.u[0]).abs() < 1e-9 {
                out.pop();
                out[0].u[0] = last.u[0];
                out[0].edge = self.edge(first.carrier, last.u[0], first.u[1]);
            }
        }
        out
    }
}

/// Pieces joined end to start into loops.
fn chain(mut pieces: Vec<Piece>, tol: f64) -> Result<Vec<Vec<Piece>>, String> {
    let mut loops = Vec::new();
    while let Some(first) = pieces.pop() {
        let mut l = vec![first];
        loop {
            let end = l[l.len() - 1].edge.to;
            let near = |p: &Piece| (p.edge.from[0] - end[0]).hypot(p.edge.from[1] - end[1]) < tol;
            if near(&l[0]) {
                break;
            }
            let next: Vec<usize> = (0..pieces.len()).filter(|&i| near(&pieces[i])).collect();
            match next.as_slice() {
                [i] => l.push(pieces.swap_remove(*i)),
                [] => return Err("its outline does not close".into()),
                _ => return Err("it meets the outline at a corner".into()),
            }
        }
        loops.push(l);
    }
    Ok(loops)
}

/// Whether p lies inside the section (outer loop less its holes).
pub(crate) fn contains(section: &Section, p: P2) -> bool {
    inside(
        std::iter::once(&section.outer)
            .chain(&section.holes)
            .flatten(),
        p,
    )
}

/// Whether p lies inside the loops of these edges (odd crossings of a ray).
pub(crate) fn inside<'a>(edges: impl Iterator<Item = &'a Edge>, p: P2) -> bool {
    let d = [0.31f64.cos(), 0.31f64.sin()];
    edges
        .map(|e| {
            crate::holes::crossing_params(e, p, d)
                .into_iter()
                .filter(|&t| t > 0.0)
                .count()
        })
        .sum::<usize>()
        % 2
        == 1
}

/// The region as a section, for its moments and outline.
pub(crate) fn as_section(region: &Region) -> Section {
    let edges = |l: &Vec<Piece>| l.iter().map(|p| p.edge).collect::<Vec<_>>();
    Section {
        outer: edges(&region[0]),
        holes: region[1..].iter().map(edges).collect(),
    }
}
