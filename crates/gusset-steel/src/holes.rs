//! Holes and slots drilled through a member's wall, square to it: one at a
//! time or in rows and grids.
//!
//! A hole enters a wall from outside (`top`, `bottom`, `left`, `right`) at
//! a point across it, and runs through the first material it meets: the web
//! of an I from the left, a flange from the top, one wall of a box. Both
//! sides of that stretch must be flat where the hole passes.

use crate::section::{gauss, lowest, Arc, Edge, Section, P2};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// The side a hole is drilled from.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Wall {
    Top,
    Bottom,
    Left,
    Right,
    /// Left: an I's web, a channel's web from its back.
    Web,
    /// Top.
    TopFlange,
    /// Bottom.
    BottomFlange,
}

#[derive(Clone, Debug, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct HoleSpec {
    pub on: Wall,
    /// [along the member from its start, across the wall from the middle of
    /// the section]: x for the top and bottom, y for the left and right.
    /// A slot's middle.
    pub at: [f64; 2],
    pub diameter: f64,
    /// A slot: from the centre of one round end to the other's, [along,
    /// across]; a plain hole when left out.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub slot: [f64; 2],
    /// For a row or grid: the spacing [along, across].
    #[serde(default, skip_serializing_if = "is_zero")]
    pub pitch: [f64; 2],
    /// For a row or grid: how many [along, across].
    #[serde(default = "one", skip_serializing_if = "is_one")]
    pub count: [usize; 2],
}

fn one() -> [usize; 2] {
    [1, 1]
}

fn is_one(c: &[usize; 2]) -> bool {
    *c == [1, 1]
}

fn is_zero(p: &[f64; 2]) -> bool {
    *p == [0.0, 0.0]
}

/// One hole, resolved against the section: its axis runs along `d` in the
/// section plane at `z`, in through `entry` and out through `exit`.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Hole {
    pub z: f64,
    pub d: P2,
    /// Across the hole in the section plane: (-d.y, d.x).
    pub lateral: P2,
    /// The hole's outline round its axis, counter-clockwise, in q =
    /// (along `lateral`, along the member) from the axis.
    pub footprint: Vec<Edge>,
    pub entry: Crossing,
    pub exit: Crossing,
}

/// Where the hole crosses a flat side of the outline (loop, index).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Crossing {
    pub edge: (usize, usize),
    /// Where the axis crosses it, in the section plane.
    pub at: P2,
    /// The axis position s = s0 + g · q where the side is met at q across
    /// the hole (s = 0 where the axis enters).
    pub s0: f64,
    pub g: [f64; 2],
}

impl Crossing {
    pub fn s(&self, q: P2) -> f64 {
        self.s0 + self.g[0] * q[0] + self.g[1] * q[1]
    }
}

impl Hole {
    /// Volume and first moments (∫ x, y, z dV) of the material it takes.
    pub fn moments(&self) -> (f64, [f64; 3]) {
        let [a, s1, s2, i11, i22, i12] = Section {
            outer: self.footprint.clone(),
            holes: Vec::new(),
        }
        .moments();
        let (en, ex) = (self.entry, self.exit);
        let (h0, dg) = (ex.s0 - en.s0, [ex.g[0] - en.g[0], ex.g[1] - en.g[1]]);
        let volume = h0 * a + dg[0] * s1 + dg[1] * s2;
        // ∫ q (s_exit - s_entry) dA, and ∫ s² dA for one side.
        let q1 = h0 * s1 + dg[0] * i11 + dg[1] * i12;
        let q2 = h0 * s2 + dg[0] * i12 + dg[1] * i22;
        let square = |c: Crossing| {
            let g = c.g;
            c.s0 * c.s0 * a
                + 2.0 * c.s0 * (g[0] * s1 + g[1] * s2)
                + g[0] * g[0] * i11
                + 2.0 * g[0] * g[1] * i12
                + g[1] * g[1] * i22
        };
        let along = (square(ex) - square(en)) / 2.0;
        let o = self.origin();
        let first = [
            o[0] * volume + self.lateral[0] * q1 + self.d[0] * along,
            o[1] * volume + self.lateral[1] * q1 + self.d[1] * along,
            o[2] * volume + q2,
        ];
        (volume, first)
    }

    /// The surface it removes from its two sides and adds as its own wall.
    pub fn area_change(&self) -> f64 {
        let a = Section {
            outer: self.footprint.clone(),
            holes: Vec::new(),
        }
        .moments()[0];
        let lean = |c: Crossing| (1.0 + c.g[0].powi(2) + c.g[1].powi(2)).sqrt();
        let wall: f64 = self
            .footprint
            .iter()
            .map(|e| {
                gauss()
                    .iter()
                    .map(|&(t, w)| {
                        let (q, dq) = e.at(t);
                        w * (self.exit.s(q) - self.entry.s(q)) * dq[0].hypot(dq[1])
                    })
                    .sum::<f64>()
            })
            .sum();
        wall - a * (lean(self.entry) + lean(self.exit))
    }

    /// The axis point s = 0: where it enters, at its place along the member.
    pub fn origin(&self) -> [f64; 3] {
        [self.entry.at[0], self.entry.at[1], self.z]
    }

    /// The point at q across the hole and s along its axis.
    pub fn point(&self, q: P2, s: f64) -> [f64; 3] {
        let o = self.origin();
        [
            o[0] + q[0] * self.lateral[0] + s * self.d[0],
            o[1] + q[0] * self.lateral[1] + s * self.d[1],
            o[2] + q[1],
        ]
    }

    /// How far it reaches across its axis: the least and most q.
    pub fn extent(&self) -> ([f64; 2], [f64; 2]) {
        let lo = [
            lowest(&self.footprint, [1.0, 0.0]),
            lowest(&self.footprint, [0.0, 1.0]),
        ];
        let hi = [
            -lowest(&self.footprint, [-1.0, 0.0]),
            -lowest(&self.footprint, [0.0, -1.0]),
        ];
        (lo, hi)
    }
}

/// An obround of radius r between the centres ±half (a circle when half is
/// zero), counter-clockwise, as two half arcs and two lines.
fn obround(r: f64, half: P2) -> Vec<Edge> {
    let len = half[0].hypot(half[1]);
    let u = if len > 0.0 {
        [half[0] / len, half[1] / len]
    } else {
        [0.0, 1.0]
    };
    let w = [-u[1], u[0]];
    let at = |c: f64, s: f64| [c * half[0] + s * r * w[0], c * half[1] + s * r * w[1]];
    let arc = |from: P2, to: P2, center: P2| Edge {
        from,
        to,
        arc: Some(Arc { center, ccw: true }),
    };
    let line = |from: P2, to: P2| Edge {
        from,
        to,
        arc: None,
    };
    let (c1, c0) = (half, [-half[0], -half[1]]);
    let mut loop_ = vec![arc(at(1.0, -1.0), at(1.0, 1.0), c1)];
    if len > 0.0 {
        loop_.push(line(at(1.0, 1.0), at(-1.0, 1.0)));
    }
    loop_.push(arc(at(-1.0, 1.0), at(-1.0, -1.0), c0));
    if len > 0.0 {
        loop_.push(line(at(-1.0, -1.0), at(1.0, -1.0)));
    }
    loop_
}

/// Every hole of the specs, or why one can't be drilled.
pub(crate) fn resolve(
    specs: &[HoleSpec],
    section: &Section,
    ends: impl Fn(P2) -> [f64; 2],
    slopes: [P2; 2],
) -> Result<Vec<Hole>, String> {
    let mut holes = Vec::new();
    for (k, spec) in specs.iter().enumerate() {
        let name = format!("hole {k}");
        if !(spec.diameter > 0.0) {
            return Err(format!("{name}: the diameter must be positive"));
        }
        if spec.count[0] == 0 || spec.count[1] == 0 {
            return Err(format!("{name}: a count must be at least 1"));
        }
        for i in 0..spec.count[0] {
            for j in 0..spec.count[1] {
                let at = [
                    spec.at[0] + i as f64 * spec.pitch[0],
                    spec.at[1] + j as f64 * spec.pitch[1],
                ];
                let hole = drill(section, spec, at)
                    .and_then(|h| inside_ends(&h, &ends, slopes).map(|_| h))
                    .map_err(|m| format!("{name} at {at:?}: {m}"))?;
                holes.push((name.clone(), hole));
            }
        }
    }
    for (i, (a, ha)) in holes.iter().enumerate() {
        for (b, hb) in &holes[i + 1..] {
            if overlap(ha, hb) {
                return Err(format!("{a} and {b} overlap"));
            }
        }
    }
    Ok(holes.into_iter().map(|(_, h)| h).collect())
}

fn drill(section: &Section, spec: &HoleSpec, at: [f64; 2]) -> Result<Hole, String> {
    let (d, across_x) = match spec.on {
        Wall::Top | Wall::TopFlange => ([0.0, -1.0], true),
        Wall::Bottom | Wall::BottomFlange => ([0.0, 1.0], true),
        Wall::Left | Wall::Web => ([1.0, 0.0], false),
        Wall::Right => ([-1.0, 0.0], false),
    };
    let lateral = [-d[1], d[0]];
    // Across in the spec is +x or +y; q runs along `lateral`.
    let sign = if across_x { lateral[0] } else { lateral[1] };
    let footprint = obround(
        spec.diameter / 2.0,
        [sign * spec.slot[1] / 2.0, spec.slot[0] / 2.0],
    );
    let side = |q: f64| at[1] + sign * q;
    let far = section_reach(section) * 2.0 + 1.0;
    // The line in from outside, `q` across from the hole's axis.
    let line = |q: f64| -> (P2, Hits) {
        let base = if across_x {
            [side(q), 0.0]
        } else {
            [0.0, side(q)]
        };
        let start = [base[0] - far * d[0], base[1] - far * d[1]];
        (start, crossings(section, start, d))
    };
    let (start, hits) = line(0.0);
    let [(t0, e0), (t1, e1)] = match hits.as_slice() {
        [first, second, ..] => [*first, *second],
        _ => return Err("it misses the section".into()),
    };
    for e in [e0, e1] {
        if section_edge(section, e).arc.is_some() {
            return Err("it meets a round (a fillet, toe or tube wall)".into());
        }
    }
    // The whole hole goes through the same two flat sides, and nothing of
    // the outline lies between them.
    let (lo, hi) = (
        lowest(&footprint, [1.0, 0.0]),
        -lowest(&footprint, [-1.0, 0.0]),
    );
    for q in [lo, hi] {
        let hits = line(q).1;
        if hits.len() < 2 || hits[0].1 != e0 || hits[1].1 != e1 {
            return Err("it runs off its wall".into());
        }
    }
    let point = |t: f64| [start[0] + t * d[0], start[1] + t * d[1]];
    let (p0, p1) = (point(t0), point(t1));
    let between = |p: P2| {
        let depth = (p[0] - p0[0]) * d[0] + (p[1] - p0[1]) * d[1];
        let q = (p[0] - p0[0]) * lateral[0] + (p[1] - p0[1]) * lateral[1];
        q > lo && q < hi && depth > 0.0 && depth < t1 - t0
    };
    let intrudes = std::iter::once(&section.outer)
        .chain(&section.holes)
        .flatten()
        .any(|e| between(e.from) || (e.arc.is_some() && between(e.at(0.5).0)));
    if intrudes {
        return Err("it runs off its wall".into());
    }
    let crossing = |edge: (usize, usize), at: P2| {
        let e = section_edge(section, edge);
        let t = [e.to[0] - e.from[0], e.to[1] - e.from[1]];
        let n = [t[1], -t[0]];
        let nd = n[0] * d[0] + n[1] * d[1];
        Crossing {
            edge,
            at,
            s0: (at[0] - p0[0]) * d[0] + (at[1] - p0[1]) * d[1],
            g: [-(n[0] * lateral[0] + n[1] * lateral[1]) / nd, 0.0],
        }
    };
    Ok(Hole {
        z: at[0],
        d,
        lateral,
        footprint,
        entry: crossing(e0, p0),
        exit: crossing(e1, p1),
    })
}

/// Where a line crosses the outline: its parameter and the edge (loop, index).
type Hits = Vec<(f64, (usize, usize))>;

/// Where the line from `start` along `d` crosses the outline, nearest first.
fn crossings(section: &Section, start: P2, d: P2) -> Hits {
    let mut hits = Vec::new();
    for (k, l) in std::iter::once(&section.outer)
        .chain(&section.holes)
        .enumerate()
    {
        for (j, e) in l.iter().enumerate() {
            for t in crossing_params(e, start, d) {
                hits.push((t, (k, j)));
            }
        }
    }
    hits.sort_by(|a, b| a.0.total_cmp(&b.0));
    hits
}

pub(crate) fn crossing_params(e: &Edge, start: P2, d: P2) -> Vec<f64> {
    let cross = |a: P2, b: P2| a[0] * b[1] - a[1] * b[0];
    let rel = |p: P2| [p[0] - start[0], p[1] - start[1]];
    match (e.arc, e.radius(), e.angles()) {
        (Some(arc), Some(r), Some((begin, sweep))) => {
            let c = rel(arc.center);
            let along = c[0] * d[0] + c[1] * d[1];
            let off = cross(d, c);
            if off.abs() > r {
                return Vec::new();
            }
            let half = (r * r - off * off).sqrt();
            [along - half, along + half]
                .into_iter()
                .filter(|&t| {
                    let p = [
                        start[0] + t * d[0] - arc.center[0],
                        start[1] + t * d[1] - arc.center[1],
                    ];
                    let angle = p[1].atan2(p[0]);
                    ((angle - begin) * sweep.signum()).rem_euclid(2.0 * PI) <= sweep.abs()
                })
                .collect()
        }
        _ => {
            let (a, b) = (rel(e.from), rel(e.to));
            let (ca, cb) = (cross(d, a), cross(d, b));
            if ca * cb > 0.0 || ca == cb {
                return Vec::new();
            }
            let f = ca / (ca - cb);
            vec![(a[0] + f * (b[0] - a[0])) * d[0] + (a[1] + f * (b[1] - a[1])) * d[1]]
        }
    }
}

/// Clear of both ends on both sides: the rim stays between the end planes
/// z = ends(p), which lean by `slopes`.
fn inside_ends(hole: &Hole, ends: &impl Fn(P2) -> [f64; 2], slopes: [P2; 2]) -> Result<(), String> {
    for c in [hole.entry, hole.exit] {
        let [zs, ze] = ends(c.at);
        // Along the rim the side is met at p + q1 lateral + (g0 q1) d, where
        // an end plane lies at zs + lean q1.
        let dot = |g: P2, v: P2| g[0] * v[0] + g[1] * v[1];
        let lean = |g: P2| dot(g, hole.lateral) + c.g[0] * dot(g, hole.d);
        let clear_start = lowest(&hole.footprint, [-lean(slopes[0]), 1.0]) + hole.z - zs;
        let clear_end = lowest(&hole.footprint, [lean(slopes[1]), -1.0]) + ze - hole.z;
        if !(clear_start > 1e-6 && clear_end > 1e-6) {
            return Err("it runs past an end of the member".into());
        }
    }
    Ok(())
}

/// Whether two holes' boxes (across their sides, along the member) meet.
fn overlap(a: &Hole, b: &Hole) -> bool {
    let bounds = |h: &Hole| {
        let (lo, hi) = h.extent();
        let mut min = [f64::INFINITY; 3];
        let mut max = [f64::NEG_INFINITY; 3];
        for c in [h.entry, h.exit] {
            for q in [
                [lo[0], lo[1]],
                [lo[0], hi[1]],
                [hi[0], lo[1]],
                [hi[0], hi[1]],
            ] {
                let p = h.point(q, c.s(q));
                for i in 0..3 {
                    min[i] = min[i].min(p[i]);
                    max[i] = max[i].max(p[i]);
                }
            }
        }
        (min, max)
    };
    let ((alo, ahi), (blo, bhi)) = (bounds(a), bounds(b));
    (0..3).all(|i| alo[i] < bhi[i] && blo[i] < ahi[i])
}

pub(crate) fn section_edge(section: &Section, (k, j): (usize, usize)) -> &Edge {
    if k == 0 {
        &section.outer[j]
    } else {
        &section.holes[k - 1][j]
    }
}

fn section_reach(section: &Section) -> f64 {
    section
        .outer
        .iter()
        .map(|e| e.from[0].hypot(e.from[1]) + e.radius().unwrap_or(0.0))
        .fold(0.0, f64::max)
}
