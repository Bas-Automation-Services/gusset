//! Holes drilled through a member's wall, square to it: one at a time or
//! in rows and grids.
//!
//! A hole enters a wall from outside (`top`, `bottom`, `left`, `right`) at
//! a point across it, and runs through the first material it meets: the web
//! of an I from the left, a flange from the top, one wall of a box. Both
//! sides of that stretch must be flat where the hole passes.

use crate::section::{Edge, Section, P2};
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
    pub at: [f64; 2],
    pub diameter: f64,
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
/// section plane, through `entry` and out of `exit` (each an outline edge,
/// as loop and index, and the point on the axis where it is crossed).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Hole {
    pub z: f64,
    pub radius: f64,
    pub d: P2,
    /// Across the hole in the section plane: (-d.y, d.x).
    pub lateral: P2,
    pub entry: Crossing,
    pub exit: Crossing,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Crossing {
    pub edge: (usize, usize),
    pub at: P2,
    /// Where the wall's plane crosses the hole's axis, and how it leans:
    /// the axis position s = s0 + g · q for a point q across the hole
    /// (q along `lateral`, then along the member).
    pub s0: f64,
    pub g: [f64; 2],
}

impl Hole {
    /// Volume and first moments (∫ x, y, z dV) of the material it takes.
    pub fn moments(&self) -> (f64, [f64; 3]) {
        let r2 = self.radius * self.radius;
        let (a, b) = (self.entry, self.exit);
        let length = b.s0 - a.s0;
        let volume = PI * r2 * length;
        // ∫ q (s_b - s_a) dA and ∫ (s_b² - s_a²) / 2 dA over the disc.
        let tilt = [0, 1].map(|i| (b.g[i] - a.g[i]) * PI * r2 * r2 / 4.0);
        let square = |c: Crossing| {
            c.s0 * c.s0 * PI * r2 + (c.g[0].powi(2) + c.g[1].powi(2)) * PI * r2 * r2 / 4.0
        };
        let along = (square(b) - square(a)) / 2.0;
        let o = self.origin();
        let first = [
            o[0] * volume + self.lateral[0] * tilt[0] + self.d[0] * along,
            o[1] * volume + self.lateral[1] * tilt[0] + self.d[1] * along,
            o[2] * volume + tilt[1],
        ];
        (volume, first)
    }

    /// The surface it removes from its two walls and adds as its own.
    pub fn area_change(&self) -> f64 {
        let disc = PI * self.radius * self.radius;
        let lean = |c: Crossing| (1.0 + c.g[0].powi(2) + c.g[1].powi(2)).sqrt();
        2.0 * PI * self.radius * (self.exit.s0 - self.entry.s0)
            - disc * (lean(self.entry) + lean(self.exit))
    }

    /// The axis point s = 0: where it enters, at its height along the member.
    pub fn origin(&self) -> [f64; 3] {
        [self.entry.at[0], self.entry.at[1], self.z]
    }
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
                let hole = drill(section, spec.on, at, spec.diameter / 2.0)
                    .map_err(|m| format!("{name} at {at:?}: {m}"))?;
                inside_ends(&hole, &ends, slopes).map_err(|m| format!("{name} at {at:?}: {m}"))?;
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

fn drill(section: &Section, wall: Wall, at: [f64; 2], r: f64) -> Result<Hole, String> {
    let (d, across_x) = match wall {
        Wall::Top | Wall::TopFlange => ([0.0, -1.0], true),
        Wall::Bottom | Wall::BottomFlange => ([0.0, 1.0], true),
        Wall::Left | Wall::Web => ([1.0, 0.0], false),
        Wall::Right => ([-1.0, 0.0], false),
    };
    let lateral = [-d[1], d[0]];
    let far = section_reach(section) * 2.0 + 1.0;
    // The line in from outside at `across` (measured along x or y).
    let line = |across: f64| -> (P2, Hits) {
        let base = if across_x {
            [across, 0.0]
        } else {
            [0.0, across]
        };
        let start = [base[0] - far * d[0], base[1] - far * d[1]];
        (start, crossings(section, start, d))
    };
    let (start, hits) = line(at[1]);
    let [(t0, e0), (t1, e1)] = match hits.as_slice() {
        [first, second, ..] => [*first, *second],
        _ => return Err("it misses the section".into()),
    };
    for &(_, (k, j)) in &[(t0, e0), (t1, e1)] {
        if section_edge(section, (k, j)).arc.is_some() {
            return Err("it meets a round (a fillet, toe or tube wall)".into());
        }
    }
    // The whole hole goes through the same two flat sides, and nothing of
    // the outline lies between them.
    let flank = |s: f64| line(at[1] + s * r).1;
    for s in [-1.0, 1.0] {
        let hits = flank(s);
        if hits.len() < 2 || hits[0].1 != e0 || hits[1].1 != e1 {
            return Err("it runs off its wall".into());
        }
    }
    let point = |t: f64| [start[0] + t * d[0], start[1] + t * d[1]];
    let (p0, p1) = (point(t0), point(t1));
    let between = |q: P2| {
        let depth = (q[0] - p0[0]) * d[0] + (q[1] - p0[1]) * d[1];
        let side = (q[0] - p0[0]) * lateral[0] + (q[1] - p0[1]) * lateral[1];
        side.abs() < r && depth > 0.0 && depth < t1 - t0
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
        let s0 = (at[0] - p0[0]) * d[0] + (at[1] - p0[1]) * d[1];
        Crossing {
            edge,
            at,
            s0,
            g: [-(n[0] * lateral[0] + n[1] * lateral[1]) / nd, 0.0],
        }
    };
    Ok(Hole {
        z: at[0],
        radius: r,
        d,
        lateral,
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

fn crossing_params(e: &Edge, start: P2, d: P2) -> Vec<f64> {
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

/// Clear of both ends on both walls: the hole's rim stays between the end
/// planes, z = ends(p) at a point p of the section, leaning by `slopes`.
fn inside_ends(hole: &Hole, ends: &impl Fn(P2) -> [f64; 2], slopes: [P2; 2]) -> Result<(), String> {
    for c in [hole.entry, hole.exit] {
        let [zs, ze] = ends(c.at);
        let lean = |g: P2| {
            let gl = g[0] * hole.lateral[0] + g[1] * hole.lateral[1];
            hole.radius * (1.0 + gl * gl).sqrt()
        };
        if !(hole.z - zs > lean(slopes[0]) + 1e-6 && ze - hole.z > lean(slopes[1]) + 1e-6) {
            return Err("it runs past an end of the member".into());
        }
    }
    Ok(())
}

/// Whether two holes' boxes (across their wall, along the member) meet.
fn overlap(a: &Hole, b: &Hole) -> bool {
    let bounds = |h: &Hole| {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for c in [h.entry.at, h.exit.at] {
            for s in [-1.0, 1.0] {
                let p = [
                    c[0] + s * h.radius * h.lateral[0],
                    c[1] + s * h.radius * h.lateral[1],
                    h.z + s * h.radius,
                ];
                for i in 0..3 {
                    lo[i] = lo[i].min(p[i]);
                    hi[i] = hi[i].max(p[i]);
                }
            }
        }
        (lo, hi)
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
