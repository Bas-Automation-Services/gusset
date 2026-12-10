//! A profile's cross-section: an outline of lines and arcs in the section
//! plane, x across (an I section's flanges) and y up (its web), centred on
//! its bounding box. The outer loop runs counter-clockwise, holes clockwise.
//!
//! The shapes are three-steel's (same centres, same tangent points); a
//! symmetric shape is drawn a quarter or a half at a time and mirrored.

use crate::catalog::Shape;
use serde::Serialize;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::OnceLock;

pub type P2 = [f64; 2];

/// One edge of a loop, a line or an arc from `from` to `to`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Edge {
    pub from: P2,
    pub to: P2,
    pub arc: Option<Arc>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Arc {
    pub center: P2,
    pub ccw: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Section {
    pub outer: Vec<Edge>,
    pub holes: Vec<Vec<Edge>>,
}

/// Exact section properties (mm, mm², mm⁴).
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Props {
    pub area: f64,
    pub centroid: P2,
    /// About the horizontal axis through the centroid, ∫(y - cy)² dA: an I
    /// section's strong axis (EN's Iy).
    pub i_x: f64,
    /// About the vertical axis through the centroid, ∫(x - cx)² dA (EN's Iz).
    pub i_y: f64,
    /// ∫(x - cx)(y - cy) dA: zero on a symmetric section, not on an angle.
    pub i_xy: f64,
    /// The outer loop's length: the surface to paint per millimetre of member.
    pub perimeter: f64,
}

impl Edge {
    fn line(from: P2, to: P2) -> Edge {
        Edge {
            from,
            to,
            arc: None,
        }
    }

    /// Mirrored by `x * sx`, `y * sy` (each 1 or -1).
    fn mirrored(self, sx: f64, sy: f64) -> Edge {
        let m = |p: P2| [sx * p[0], sy * p[1]];
        Edge {
            from: m(self.from),
            to: m(self.to),
            arc: self.arc.map(|a| Arc {
                center: m(a.center),
                ccw: a.ccw == (sx * sy > 0.0),
            }),
        }
    }

    fn reversed(self) -> Edge {
        Edge {
            from: self.to,
            to: self.from,
            arc: self.arc.map(|a| Arc { ccw: !a.ccw, ..a }),
        }
    }

    pub fn radius(&self) -> Option<f64> {
        self.arc.map(|a| dist(a.center, self.from))
    }

    /// The arc's start angle and signed sweep (positive counter-clockwise).
    pub fn angles(&self) -> Option<(f64, f64)> {
        let a = self.arc?;
        let angle = |p: P2| (p[1] - a.center[1]).atan2(p[0] - a.center[0]);
        let start = angle(self.from);
        let mut sweep = angle(self.to) - start;
        if a.ccw && sweep <= 1e-12 {
            sweep += TAU;
        } else if !a.ccw && sweep >= -1e-12 {
            sweep -= TAU;
        }
        Some((start, sweep))
    }

    pub fn length(&self) -> f64 {
        match (self.radius(), self.angles()) {
            (Some(r), Some((_, sweep))) => r * sweep.abs(),
            _ => dist(self.from, self.to),
        }
    }

    /// The point a fraction `s` along the edge, and the derivative there.
    pub fn at(&self, s: f64) -> (P2, P2) {
        match (self.radius(), self.angles(), self.arc) {
            (Some(r), Some((start, sweep)), Some(a)) => {
                let t = start + s * sweep;
                let (sin, cos) = t.sin_cos();
                (
                    [a.center[0] + r * cos, a.center[1] + r * sin],
                    [-r * sweep * sin, r * sweep * cos],
                )
            }
            _ => {
                let d = [self.to[0] - self.from[0], self.to[1] - self.from[1]];
                ([self.from[0] + s * d[0], self.from[1] + s * d[1]], d)
            }
        }
    }
}

/// Edges drawn one after the other from a start point.
struct Path {
    edges: Vec<Edge>,
    at: P2,
}

impl Path {
    fn from(at: P2) -> Path {
        Path {
            edges: Vec::new(),
            at,
        }
    }

    fn line(&mut self, to: P2) -> &mut Path {
        if dist(self.at, to) > 1e-9 {
            self.edges.push(Edge::line(self.at, to));
        }
        self.at = to;
        self
    }

    fn arc(&mut self, to: P2, center: P2, ccw: bool) -> &mut Path {
        self.edges.push(Edge {
            from: self.at,
            to,
            arc: Some(Arc { center, ccw }),
        });
        self.at = to;
        self
    }

    fn mirrored(&self, sx: f64, sy: f64) -> Vec<Edge> {
        self.edges.iter().map(|e| e.mirrored(sx, sy)).collect()
    }
}

fn reversed(edges: &[Edge]) -> Vec<Edge> {
    edges.iter().rev().map(|e| e.reversed()).collect()
}

/// One closed loop of the parts in order, straight lines that carry on in
/// the same direction joined into one.
fn closed(parts: &[&[Edge]]) -> Vec<Edge> {
    let carries_on = |a: &Edge, b: &Edge| {
        let (u, v) = (sub(a.to, a.from), sub(b.to, b.from));
        a.arc.is_none()
            && b.arc.is_none()
            && (u[0] * v[1] - u[1] * v[0]).abs() < 1e-9 * dist(a.from, a.to) * dist(b.from, b.to)
            && u[0] * v[0] + u[1] * v[1] > 0.0
    };
    let mut out: Vec<Edge> = Vec::new();
    for &e in parts.iter().flat_map(|p| p.iter()) {
        match out.last_mut() {
            Some(last) if carries_on(last, &e) => last.to = e.to,
            _ => out.push(e),
        }
    }
    if out.len() > 1 && carries_on(&out[out.len() - 1], &out[0]) {
        let last = out.pop().expect("more than one edge");
        out[0].from = last.from;
    }
    out
}

fn polar(c: P2, r: f64, angle: f64) -> P2 {
    [c[0] + r * angle.cos(), c[1] + r * angle.sin()]
}

/// A rectangle (corners rounded by `r`), counter-clockwise.
fn rectangle(half_width: f64, half_height: f64, r: f64) -> Vec<Edge> {
    let (w, h) = (half_width, half_height);
    let mut p = Path::from([w - r, -h]);
    for (corner, start) in [
        ([w, -h], -FRAC_PI_2),
        ([w, h], 0.0),
        ([-w, h], FRAC_PI_2),
        ([-w, -h], PI),
    ] {
        let center = [
            corner[0] - r * corner[0].signum(),
            corner[1] - r * corner[1].signum(),
        ];
        p.line(polar(center, r, start));
        if r > 0.0 {
            p.arc(polar(center, r, start + FRAC_PI_2), center, true);
        }
    }
    p.line([w - r, -h]);
    closed(&[&p.edges])
}

/// A circle, counter-clockwise, as two half arcs.
fn circle(r: f64) -> Vec<Edge> {
    let mut p = Path::from([r, 0.0]);
    p.arc([-r, 0.0], [0.0, 0.0], true)
        .arc([r, 0.0], [0.0, 0.0], true);
    p.edges
}

pub fn section(shape: &Shape) -> Section {
    let outer = |outer| Section {
        outer,
        holes: Vec::new(),
    };
    match *shape {
        Shape::I {
            height,
            flange_width,
            web_thickness,
            flange_thickness,
            fillet_radius: r,
            toe_radius: r2,
            flange_slope,
        } => {
            let (hh, hw, web) = (height / 2.0, flange_width / 2.0, web_thickness / 2.0);
            let t = flange_slope / 100.0;
            let (n, a) = ((1.0 + t * t).sqrt(), t.atan());
            // The top flange's underside, x >= 0.
            let under = |x: f64| hh - flange_thickness + t * (x - hw / 2.0);
            // The top right quarter, from the middle of the web to the top's middle.
            let mut q = Path::from([web, 0.0]);
            if r > 0.0 {
                let c = [web + r, under(web + r) - r * n];
                q.line([web, c[1]])
                    .arc(polar(c, r, FRAC_PI_2 + a), c, false);
            } else {
                q.line([web, under(web)]);
            }
            if r2 > 0.0 {
                let c = [hw - r2, under(hw - r2) + r2 * n];
                q.line(polar(c, r2, 3.0 * FRAC_PI_2 + a))
                    .arc([hw, c[1]], c, true);
            } else {
                q.line([hw, under(hw)]);
            }
            q.line([hw, hh]).line([0.0, hh]);
            outer(closed(&[
                &q.edges,
                &reversed(&q.mirrored(-1.0, 1.0)),
                &q.mirrored(-1.0, -1.0),
                &reversed(&q.mirrored(1.0, -1.0)),
            ]))
        }
        Shape::U {
            height,
            flange_width,
            web_thickness,
            flange_thickness,
            inner_fillet_radius: r,
            outer_fillet_radius: r2,
            flange_slope,
            flange_thickness_at,
        } => {
            let (hh, hw) = (height / 2.0, flange_width / 2.0);
            let web = web_thickness - hw;
            let t = flange_slope / 100.0;
            let (n, a) = ((1.0 + t * t).sqrt(), t.atan());
            let measured = hw - flange_thickness_at.unwrap_or(hw);
            // The top flange's underside.
            let under = |x: f64| hh - flange_thickness + t * (x - measured);
            // The top half, from the middle of the web's inside round to the
            // middle of its back.
            let mut q = Path::from([web, 0.0]);
            if r > 0.0 {
                let c = [web + r, under(web + r) - r * n];
                q.line([web, c[1]])
                    .arc(polar(c, r, FRAC_PI_2 + a), c, false);
            } else {
                q.line([web, under(web)]);
            }
            if r2 > 0.0 {
                let c = [hw - r2, under(hw - r2) + r2 * n];
                q.line(polar(c, r2, 3.0 * FRAC_PI_2 + a))
                    .arc([hw, c[1]], c, true);
            } else {
                q.line([hw, under(hw)]);
            }
            q.line([hw, hh]).line([-hw, hh]).line([-hw, 0.0]);
            outer(closed(&[&q.edges, &reversed(&q.mirrored(1.0, -1.0))]))
        }
        Shape::Angle {
            leg_width: w,
            leg_height: h,
            thickness: t,
            outer_fillet_radius: ro,
            inner_fillet_radius: ri,
            toe_radius: r2,
        } => {
            let p = |x: f64, y: f64| [x - w / 2.0, y - h / 2.0];
            let mut q = Path::from(p(ro, 0.0));
            q.line(p(w, 0.0));
            if r2 > 0.0 {
                q.line(p(w, t - r2))
                    .arc(p(w - r2, t), p(w - r2, t - r2), true);
            } else {
                q.line(p(w, t));
            }
            q.line(p(t + ri, t));
            if ri > 0.0 {
                q.arc(p(t, t + ri), p(t + ri, t + ri), false);
            }
            if r2 > 0.0 {
                q.line(p(t, h - r2))
                    .arc(p(t - r2, h), p(t - r2, h - r2), true);
            } else {
                q.line(p(t, h));
            }
            q.line(p(0.0, h)).line(p(0.0, ro));
            if ro > 0.0 {
                q.arc(p(ro, 0.0), p(ro, ro), true);
            }
            outer(closed(&[&q.edges]))
        }
        Shape::RectHollow {
            height,
            width,
            wall_thickness: t,
            outer_corner_radius: r,
        } => Section {
            outer: rectangle(width / 2.0, height / 2.0, r),
            holes: vec![reversed(&rectangle(
                width / 2.0 - t,
                height / 2.0 - t,
                (r - t).max(0.0),
            ))],
        },
        Shape::CircHollow {
            outer_diameter,
            wall_thickness,
        } => Section {
            outer: circle(outer_diameter / 2.0),
            holes: vec![reversed(&circle(outer_diameter / 2.0 - wall_thickness))],
        },
        Shape::Rect { width, height } => outer(rectangle(width / 2.0, height / 2.0, 0.0)),
        Shape::Circle { diameter } => outer(circle(diameter / 2.0)),
    }
}

impl Section {
    /// Area, centroid and second moments about the centroid.
    pub fn props(&self) -> Props {
        let m = self.moments();
        let area = m[0];
        let c = [m[1] / area, m[2] / area];
        Props {
            area,
            centroid: c,
            i_x: m[4] - area * c[1] * c[1],
            i_y: m[3] - area * c[0] * c[0],
            i_xy: m[5] - area * c[0] * c[1],
            perimeter: self.outer.iter().map(Edge::length).sum(),
        }
    }

    /// ∫dA, ∫x dA, ∫y dA, ∫x² dA, ∫y² dA and ∫xy dA about the section's
    /// own origin, integrated along the loops (Green's theorem: lines
    /// exactly, arcs to rounding).
    pub fn moments(&self) -> [f64; 6] {
        // ∮ x dy, ∮ x²/2 dy, -∮ y²/2 dx, ∮ x³/3 dy, -∮ y³/3 dx, ∮ x²y/2 dy
        let mut m = [0.0; 6];
        for e in self.outer.iter().chain(self.holes.iter().flatten()) {
            for &(s, w) in gauss() {
                let ([x, y], [dx, dy]) = e.at(s);
                let terms = [
                    x * dy,
                    x * x / 2.0 * dy,
                    -y * y / 2.0 * dx,
                    x * x * x / 3.0 * dy,
                    -y * y * y / 3.0 * dx,
                    x * x * y / 2.0 * dy,
                ];
                for (acc, term) in m.iter_mut().zip(terms) {
                    *acc += w * term;
                }
            }
        }
        m
    }
}

/// Gauss-Legendre nodes and weights on [0, 1]: exact for a line's cubic
/// terms, and to rounding for an arc's (at most a half turn).
pub(crate) fn gauss() -> &'static [(f64, f64)] {
    static NODES: OnceLock<Vec<(f64, f64)>> = OnceLock::new();
    NODES.get_or_init(|| {
        let n = 24;
        (0..n)
            .map(|i| {
                let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
                let mut dp = 0.0;
                for _ in 0..100 {
                    let (mut p0, mut p1) = (1.0, x);
                    for k in 2..=n {
                        let p2 = ((2 * k - 1) as f64 * x * p1 - (k - 1) as f64 * p0) / k as f64;
                        (p0, p1) = (p1, p2);
                    }
                    dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                    let step = p1 / dp;
                    x -= step;
                    if step.abs() < 1e-16 {
                        break;
                    }
                }
                ((1.0 - x) / 2.0, 1.0 / ((1.0 - x * x) * dp * dp))
            })
            .collect()
    })
}

/// The least of d · p over a loop.
pub(crate) fn lowest(edges: &[Edge], d: P2) -> f64 {
    let dot = |p: P2| d[0] * p[0] + d[1] * p[1];
    edges
        .iter()
        .map(|e| {
            let mut least = dot(e.from);
            if let (Some(arc), Some(r), Some((start, sweep))) = (e.arc, e.radius(), e.angles()) {
                // The circle is lowest opposite d: there if the arc reaches it.
                let at = (-d[1]).atan2(-d[0]);
                if ((at - start) * sweep.signum()).rem_euclid(TAU) <= sweep.abs() {
                    least = least.min(dot(arc.center) - r * d[0].hypot(d[1]));
                }
            }
            least
        })
        .fold(f64::INFINITY, f64::min)
}

fn sub(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}

fn dist(a: P2, b: P2) -> f64 {
    let d = sub(a, b);
    d[0].hypot(d[1])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::catalog::{catalog, profile};
    use serde_json::Value;

    /// An edge as its two ends (the lower left first), and for an arc its middle.
    fn key(from: P2, to: P2, mid: Option<P2>) -> Vec<f64> {
        let dx = from[0] - to[0];
        let first = if dx.abs() > 1e-6 {
            dx < 0.0
        } else {
            from[1] < to[1]
        };
        let (a, b) = if first { (from, to) } else { (to, from) };
        let mut k = [a, b].concat();
        if let Some(m) = mid {
            k.extend(m);
        }
        k
    }

    fn ours(e: &Edge) -> Vec<f64> {
        key(e.from, e.to, e.arc.map(|_| e.at(0.5).0))
    }

    /// three-steel's edge: `["line", x1, y1, x2, y2]`, `["arc", cx, cy, r,
    /// start, end, ccw]` or `["circle", cx, cy, r]` (two half arcs here).
    fn theirs(e: &Value) -> Vec<Vec<f64>> {
        let f = |i: usize| e[i].as_f64().expect("number");
        match e[0].as_str() {
            Some("line") => vec![key([f(1), f(2)], [f(3), f(4)], None)],
            Some("arc") => {
                let (c, r, start, end) = ([f(1), f(2)], f(3), f(4), f(5));
                let mut sweep = end - start;
                if e[6].as_bool() == Some(true) {
                    sweep = sweep.rem_euclid(TAU);
                } else {
                    sweep = -(-sweep).rem_euclid(TAU);
                }
                let mid = polar(c, r, start + sweep / 2.0);
                vec![key(
                    polar(c, r, start),
                    polar(c, r, start + sweep),
                    Some(mid),
                )]
            }
            _ => {
                let (c, r) = ([f(1), f(2)], f(3));
                let (east, west) = (polar(c, r, 0.0), polar(c, r, PI));
                vec![
                    key(east, west, Some(polar(c, r, FRAC_PI_2))),
                    key(west, east, Some(polar(c, r, -FRAC_PI_2))),
                ]
            }
        }
    }

    /// Whether two loops hold the same edges, in any order, to 1e-6 mm.
    fn same(mut got: Vec<Vec<f64>>, expected: Vec<Vec<f64>>) -> bool {
        let close = |a: &Vec<f64>, b: &Vec<f64>| {
            a.len() == b.len() && a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-6)
        };
        expected.len() == got.len()
            && expected
                .iter()
                .all(|e| match got.iter().position(|g| close(g, e)) {
                    Some(i) => {
                        got.swap_remove(i);
                        true
                    }
                    None => false,
                })
    }

    #[test]
    fn outlines_match_three_steel() {
        let fixtures: Vec<Value> =
            serde_json::from_str(include_str!("../testdata/sections.json")).expect("parses");
        assert_eq!(fixtures.len(), 235);
        for fixture in &fixtures {
            let id = fixture["id"].as_str().expect("id");
            let s = section(&profile(id).expect(id).shape);
            let expected: Vec<&Value> = std::iter::once(&fixture["outer"])
                .chain(fixture["inner"].as_array().expect("inner"))
                .collect();
            let got: Vec<&Vec<Edge>> = std::iter::once(&s.outer).chain(&s.holes).collect();
            assert_eq!(got.len(), expected.len(), "{id}");
            for (g, e) in got.into_iter().zip(expected) {
                let e = e
                    .as_array()
                    .expect("loop")
                    .iter()
                    .flat_map(theirs)
                    .collect();
                assert!(same(g.iter().map(ours).collect(), e), "{id}");
            }
        }
    }

    #[test]
    fn loops_are_closed_and_turn_the_right_way() {
        for p in catalog() {
            let s = section(&p.shape);
            for (i, l) in std::iter::once(&s.outer).chain(&s.holes).enumerate() {
                for (e, next) in l.iter().zip(l.iter().cycle().skip(1)) {
                    assert!(dist(e.to, next.from) < 1e-9, "{} gap", p.id);
                }
                let area: f64 = Section {
                    outer: l.clone(),
                    holes: vec![],
                }
                .props()
                .area;
                assert_eq!(area > 0.0, i == 0, "{}", p.id);
            }
        }
    }

    /// The textbook area of each shape without sloped flanges.
    fn formula_area(shape: &Shape) -> Option<f64> {
        let q = 1.0 - PI / 4.0; // what a corner of radius 1 adds or takes
        Some(match *shape {
            Shape::I { flange_slope, .. } | Shape::U { flange_slope, .. }
                if flange_slope != 0.0 =>
            {
                return None
            }
            Shape::I {
                height: h,
                flange_width: b,
                web_thickness: tw,
                flange_thickness: tf,
                fillet_radius: r,
                toe_radius: r2,
                ..
            } => 2.0 * b * tf + (h - 2.0 * tf) * tw + 4.0 * q * (r * r - r2 * r2),
            Shape::U {
                height: h,
                flange_width: b,
                web_thickness: tw,
                flange_thickness: tf,
                inner_fillet_radius: r,
                outer_fillet_radius: r2,
                ..
            } => 2.0 * b * tf + (h - 2.0 * tf) * tw + 2.0 * q * (r * r - r2 * r2),
            Shape::Angle {
                leg_width: w,
                leg_height: h,
                thickness: t,
                outer_fillet_radius: ro,
                inner_fillet_radius: ri,
                toe_radius: r2,
            } => t * (w + h - t) + q * (ri * ri - 2.0 * r2 * r2 - ro * ro),
            Shape::RectHollow {
                height: h,
                width: b,
                wall_thickness: t,
                outer_corner_radius: ro,
            } => {
                let ri = (ro - t).max(0.0);
                b * h - (b - 2.0 * t) * (h - 2.0 * t) - 4.0 * q * (ro * ro - ri * ri)
            }
            Shape::CircHollow {
                outer_diameter: d,
                wall_thickness: t,
            } => PI * (d * d - (d - 2.0 * t).powi(2)) / 4.0,
            Shape::Rect { width, height } => width * height,
            Shape::Circle { diameter } => PI * diameter * diameter / 4.0,
        })
    }

    #[test]
    fn areas_match_the_formulas() {
        let mut checked = 0;
        for p in catalog() {
            if let Some(a) = formula_area(&p.shape) {
                let got = section(&p.shape).props().area;
                assert!((got - a).abs() < 1e-9 * a, "{}: {got} vs {a}", p.id);
                checked += 1;
            }
        }
        assert_eq!(checked, 383 - 21 - 18); // all but IPN and UPN
    }

    #[test]
    fn moments_match_the_formulas() {
        // A flat bar, a tube and a rectangle offset nowhere: bh³/12, π(D⁴-d⁴)/64.
        let p = section(&Shape::Rect {
            width: 40.0,
            height: 10.0,
        })
        .props();
        assert!((p.i_x - 40.0 * 1000.0 / 12.0).abs() < 1e-9);
        assert!((p.i_y - 10.0 * 64000.0 / 12.0).abs() < 1e-9);
        let p = section(&Shape::CircHollow {
            outer_diameter: 100.0,
            wall_thickness: 5.0,
        })
        .props();
        let i = PI * (100f64.powi(4) - 90f64.powi(4)) / 64.0;
        assert!((p.i_x - i).abs() < 1e-9 * i && (p.i_y - i).abs() < 1e-9 * i);
        assert!((p.perimeter - PI * 100.0).abs() < 1e-9);
        // A sharp angle: centroid and product of inertia by its two rectangles.
        let p = section(&Shape::Angle {
            leg_width: 60.0,
            leg_height: 40.0,
            thickness: 5.0,
            outer_fillet_radius: 0.0,
            inner_fillet_radius: 0.0,
            toe_radius: 0.0,
        })
        .props();
        let rects = [([30.0, 2.5], 60.0 * 5.0), ([2.5, 22.5], 5.0 * 35.0)];
        let area: f64 = rects.iter().map(|r| r.1).sum();
        let c = [0, 1]
            .map(|k| rects.iter().map(|r| r.0[k] * r.1).sum::<f64>() / area - [30.0, 20.0][k]);
        let ixy: f64 = rects
            .iter()
            .map(|r| r.1 * (r.0[0] - 30.0 - c[0]) * (r.0[1] - 20.0 - c[1]))
            .sum();
        assert!((p.centroid[0] - c[0]).abs() < 1e-12 && (p.centroid[1] - c[1]).abs() < 1e-12);
        assert!((p.i_xy - ixy).abs() < 1e-9 * ixy.abs());
    }

    #[test]
    fn properties_match_published_values() {
        // (profile, A cm², Iy cm⁴, Iz cm⁴) as published for EN 10365, to their rounding.
        for (id, a, iy, iz, tol) in [
            ("IPE200", 28.48, 1943.0, 142.4, 1e-3),
            ("IPE300", 53.81, 8356.0, 603.8, 1e-3),
            ("HEA200", 53.83, 3692.0, 1336.0, 1e-3),
            ("HEB200", 78.08, 5696.0, 2003.0, 1e-3),
            // Sloped flanges, and BS 4-1, published to three figures.
            ("IPN200", 33.4, 2140.0, 117.0, 5e-3),
            ("UPN200", 32.2, 1910.0, 148.0, 5e-3),
            ("UB457x191x67", 85.5, 29400.0, 1450.0, 5e-3),
        ] {
            let p = section(&profile(id).expect(id).shape).props();
            for (got, want) in [(p.area / 1e2, a), (p.i_x / 1e4, iy), (p.i_y / 1e4, iz)] {
                assert!((got - want).abs() < tol * want, "{id}: {got} vs {want}");
            }
        }
    }
}
