//! Flanges on a cut-out's edge (`on: {"cutout": ...}`): a tab bent out of a
//! window. Laid out after the rest: the flange stands into the cut-out, so
//! in the flat it lies inside it and the cut-out shrinks by its flat; the
//! base cell keeps the cut-out with the hinge's ends as vertices (and the
//! strip before the bend, if it starts past the edge). The fold, its bend
//! and flange cells are a base edge flange's, in a frame along the edge with
//! its normal into the cut-out. Its bend must lie in the cut-out, and its
//! flat clear of the cut-out's other edges.

use crate::flat::{add, dot, scale, sub, Cell, Curve, FlatBend, Fold, Layout, Ring, Zone, P2};
use crate::hem::Step;
use crate::spec::{EdgeRef, PartSpec, ReliefShape, Side};
use crate::SheetError;

const EPS: f64 = 1e-9;

pub(crate) fn add_flanges(
    spec: &PartSpec,
    layout: &mut Layout,
    steps: &[Step],
) -> Result<(), SheetError> {
    // Each flange on a cut-out's edge with the lips on its tip, laid out
    // along one frame; checked against the cut-out once the chain's flat
    // ends where its last lip does.
    let mut chains: Vec<Chain> = Vec::new();
    for step in steps {
        let id = &step.id;
        let invalid = |what: &str| SheetError::Invalid(format!("{id}: {what}"));
        let unsupported = |what: &str| SheetError::Unsupported(format!("{id}: {what}"));
        let (c, start, up) = match &step.on {
            EdgeRef::Tip(parent) => {
                if step.width.is_some() {
                    return Err(invalid("a flange on a tip spans its parent"));
                }
                let c = chains
                    .iter()
                    .position(|c| c.ids.contains(parent))
                    .expect("a lip on a window flange");
                let ch = &chains[c];
                // Same turning sense as the parent: the same flat bend direction.
                (c, ch.end, ch.up == (step.side == Side::Up))
            }
            EdgeRef::Cutout(on) => {
                let cut = spec
                    .base
                    .cutouts
                    .get(on.cutout)
                    .ok_or_else(|| invalid(&format!("no cut-out {}", on.cutout)))?;
                let ring = Ring::from_cutout(cut);
                let m = ring.points.len();
                let j = on.edge;
                if j >= m {
                    return Err(invalid(&format!("no edge {j} on cut-out {}", on.cutout)));
                }
                if ring.arcs[j].is_some() {
                    return Err(unsupported("on an arc edge"));
                }
                let (p, q) = (ring.points[j], ring.points[(j + 1) % m]);
                let len = dot(sub(q, p), sub(q, p)).sqrt();
                let d = scale(sub(q, p), 1.0 / len);
                // Into the cut-out: left of the edge on a counter-clockwise ring.
                let ccw = ring.area() > 0.0;
                let into = if ccw { [-d[1], d[0]] } else { [d[1], -d[0]] };
                // The fold's frame: its normal (into) right of u, as on a base edge.
                let (a, u) = if ccw { (q, scale(d, -1.0)) } else { (p, d) };
                let (os, oe) = step
                    .width
                    .map_or((0.0, 0.0), |w| (w.offset_start, w.offset_end));
                let (t0, t1) = if ccw { (oe, len - os) } else { (os, len - oe) };
                if !(os >= 0.0 && oe >= 0.0 && t1 - t0 > EPS) {
                    return Err(invalid("width doesn't fit on its edge"));
                }
                // A bend starting inside the plate: a relief beside each end
                // of it, from the edge to the relief's depth past the bend
                // start.
                let relief = spec.relief();
                let relieved = step.setback < -EPS;
                if relieved {
                    if relief.shape == ReliefShape::Tear {
                        return Err(unsupported("a tear relief beside a bend inside the plate"));
                    }
                    if !(os >= relief.width - EPS && oe >= relief.width - EPS) {
                        return Err(unsupported(
                            "no room on its edge for the reliefs beside its bend (give it a width)",
                        ));
                    }
                }
                chains.push(Chain {
                    ids: Vec::new(),
                    cutout: on.cutout,
                    ring,
                    j,
                    p,
                    q,
                    d,
                    into,
                    a,
                    u,
                    ccw,
                    os,
                    oe,
                    t0,
                    t1,
                    s0: step.setback,
                    relief: relieved.then_some((
                        relief.width,
                        step.setback - relief.depth,
                        relief.shape == ReliefShape::Round,
                    )),
                    end: 0.0,
                    up: step.side == Side::Up,
                    fold: None,
                    bend_end: 0.0,
                    flange_cell: None,
                });
                (chains.len() - 1, 0.0, step.side == Side::Up)
            }
            _ => unreachable!("a window flange or a lip on one"),
        };
        let ch = &mut chains[c];
        ch.ids.push(id.clone());
        let (a, u, into, t0, t1) = (ch.a, ch.u, ch.into, ch.t0, ch.t1);
        let at = |t: f64, s: f64| add(a, add(scale(u, t), scale(into, s)));
        let s0 = start + step.setback;
        let (s1, s2) = (s0 + step.bend_allowance, start + step.reach());
        // A lip's bend starts where its parent's flat ends.
        if let Some(k) = ch.flange_cell {
            let poly = &mut layout.cells[k].polygon;
            let far = |t: f64| add(a, add(scale(u, t), scale(into, s0)));
            if s0 < ch.bend_end - EPS {
                return Err(unsupported("its bend starts inside its parent's bend"));
            }
            poly[1] = far(t0);
            poly[2] = far(t1);
        }
        let fold = layout.folds.len();
        layout.folds.push(Fold {
            flange: id.clone(),
            parent: ch.fold,
            edge_point: a,
            u,
            n: into,
            s0,
            bend_allowance: step.bend_allowance,
            angle: step.angle.to_radians(),
            radius: step.radius,
            k_factor: step.k_factor,
            up,
        });
        ch.fold = Some(fold);
        ch.end = s2;
        ch.up = up;
        ch.bend_end = s1;
        ch.flange_cell = None;
        layout.cells.push(Cell {
            name: format!("{id}.bend"),
            polygon: vec![at(t0, s0), at(t0, s1), at(t1, s1), at(t1, s0)],
            arcs: vec![None; 4],
            holes: Vec::new(),
            inner: Vec::new(),
            zone: Zone::Bend(fold),
        });
        if s2 - s1 > EPS {
            chains[c].flange_cell = Some(layout.cells.len());
            layout.cells.push(Cell {
                name: id.clone(),
                polygon: vec![at(t0, s1), at(t0, s2), at(t1, s2), at(t1, s1)],
                arcs: vec![None; 4],
                holes: Vec::new(),
                inner: Vec::new(),
                zone: Zone::Flange(fold),
            });
        }
        let centre = s0 + step.bend_allowance / 2.0;
        layout.flat.bends.push(FlatBend {
            flange: id.clone(),
            order: 0,
            line: [at(t0, centre), at(t1, centre)],
            angle: step.angle,
            inner_radius: step.radius,
            k_factor: step.k_factor,
            up,
        });
    }
    // Per chain: its flat in the cut-out, clear of the rest; its notch.
    let mut notches: Vec<(usize, Notch)> = Vec::new();
    for ch in &chains {
        let id = &ch.ids[0];
        let unsupported = |what: &str| SheetError::Unsupported(format!("{id}: {what}"));
        let (ring, j, p, q, into, t0, t1) = (&ch.ring, ch.j, ch.p, ch.q, ch.into, ch.t0, ch.t1);
        let m = ring.points.len();
        let at = |t: f64, s: f64| add(ch.a, add(scale(ch.u, t), scale(into, s)));
        let s2 = ch.end;
        // A side with no offset along a cut-out edge running straight into
        // the cut-out from that corner: the side lies on it, a slit (the
        // sheet cut, nothing taken out). Per end (p, q): that edge's length.
        let along_into = |from: P2, to: P2, k: usize| -> Option<f64> {
            let e = sub(to, from);
            let l = dot(e, e).sqrt();
            let straight = ring.arcs[k].is_none()
                && (e[0] / l - into[0]).abs() < 1e-9
                && (e[1] / l - into[1]).abs() < 1e-9;
            straight.then_some(l)
        };
        let before = (j + m - 1) % m;
        let at_p = (ch.os < EPS)
            .then(|| along_into(p, ring.points[before], before))
            .flatten();
        let at_q = (ch.oe < EPS)
            .then(|| along_into(q, ring.points[(j + 2) % m], (j + 1) % m))
            .flatten();
        for l in [at_p, at_q].into_iter().flatten() {
            if s2 > l + EPS {
                return Err(unsupported(
                    "longer than the cut-out's side its own side lies on",
                ));
            }
        }
        if (at_p.is_some() || at_q.is_some()) && ch.s0 > EPS {
            return Err(unsupported(
                "a full-width flange whose bend starts past its edge",
            ));
        }
        // Which of t0, t1 is p's end.
        let (p_side, q_side) = if ch.ccw { (t1, t0) } else { (t0, t1) };
        // Its flat must lie in the cut-out, touching it only along the edge
        // (and its slits).
        let clear = |pt: P2| {
            crate::cut::inside(pt, &ring.points, &ring.arcs)
                && (0..m).all(|k| k == j || distance(ring, k, pt) > 1e-6)
        };
        let samples = 32;
        let mut ok = true;
        for k in 1..=samples {
            let f = k as f64 / samples as f64;
            if at_p.is_none() {
                ok &= clear(at(p_side, f * s2));
            }
            if at_q.is_none() {
                ok &= clear(at(q_side, f * s2));
            }
            if k < samples {
                ok &= clear(at(t0 + f * (t1 - t0), s2));
            }
        }
        let mut slits = Vec::new();
        if at_p.is_some() {
            slits.push([p, add(p, scale(into, s2))]);
        }
        if at_q.is_some() {
            slits.push([q, add(q, scale(into, s2))]);
        }
        // And no other edge reaching into it.
        let rect = [at(t0, 0.0), at(t1, 0.0), at(t1, s2), at(t0, s2)];
        for k in (0..m).filter(|&k| k != j) {
            for g in 0..=16 {
                if strictly_in(&rect, point_on(ring, k, g as f64 / 16.0)) {
                    ok = false;
                }
            }
        }
        if !ok {
            return Err(unsupported(
                "its flat runs into the cut-out's other edges (give it a width, or less length)",
            ));
        }
        let (hp, hq) = (add(p, scale(ch.d, ch.os)), sub(q, scale(ch.d, ch.oe)));
        // Clear of the flats of the cut-out's other flanges.
        for (c, other) in &notches {
            if *c == ch.cutout && overlaps(&rect, &other.rect) {
                return Err(unsupported(
                    "its flat runs into another flange's on the same cut-out",
                ));
            }
        }
        notches.push((
            ch.cutout,
            Notch {
                edge: j,
                hp,
                hq,
                into,
                cell: ch.s0,
                flat: s2,
                rect,
                slits,
                relief: ch.relief,
            },
        ));
    }
    // Each cut-out with its flanges' notches: in the base cell (to where the
    // bends start) and in the flat (to the flanges' tips).
    let mut done: Vec<usize> = Vec::new();
    for &(c, _) in &notches {
        if done.contains(&c) {
            continue;
        }
        done.push(c);
        let ring = Ring::from_cutout(&spec.base.cutouts[c]);
        let ccw = ring.area() > 0.0;
        let ccw_of = |r: Ring| if ccw { r } else { r.reversed() };
        let here: Vec<&Notch> = notches.iter().filter(|n| n.0 == c).map(|n| &n.1).collect();
        let unsupported =
            |what: &str| SheetError::Unsupported(format!("a flange on cut-out {c}: {what}"));
        // The base cell holding the cut-out (clockwise there).
        let held = ccw_of(ring.clone()).reversed();
        let (ci, ri) = layout
            .cells
            .iter()
            .enumerate()
            .filter(|(_, cell)| cell.zone == Zone::Base)
            .find_map(|(ci, cell)| {
                cell.inner
                    .iter()
                    .position(|r| same(r, &held))
                    .map(|ri| (ci, ri))
            })
            .ok_or_else(|| unsupported("its cut-out isn't held whole by the base"))?;
        layout.cells[ci].inner[ri] = ccw_of(notched(&ring, &here, |n| n.cell)).reversed();
        // The flat's cut-out (counter-clockwise there).
        let shown = ccw_of(ring.clone());
        let k = layout
            .flat
            .cutouts
            .iter()
            .position(|r| same(r, &shown))
            .ok_or_else(|| unsupported("its cut-out isn't in the flat as given"))?;
        // A side along the cut-out's edge doubles back on it: a slit.
        layout.flat.cutouts[k] = despiked(ccw_of(notched(&ring, &here, |n| n.flat)));
        layout
            .flat
            .slits
            .extend(here.iter().flat_map(|n| n.slits.iter().copied()));
    }
    Ok(())
}

/// A flange on a cut-out's edge and the lips on its tip: their frame
/// (edge point a, u along the edge, into the cut-out), the flange's width
/// and offsets, its bend start and reliefs, and where the chain's flat ends.
struct Chain {
    ids: Vec<String>,
    cutout: usize,
    ring: Ring,
    j: usize,
    p: P2,
    q: P2,
    d: P2,
    into: P2,
    a: P2,
    u: P2,
    ccw: bool,
    os: f64,
    oe: f64,
    t0: f64,
    t1: f64,
    s0: f64,
    relief: Option<(f64, f64, bool)>,
    end: f64,
    up: bool,
    fold: Option<usize>,
    /// The last fold's bend end, and its flange cell (a lip cuts it back).
    bend_end: f64,
    flange_cell: Option<usize>,
}

/// Where a flange takes its notch out of a cut-out.
struct Notch {
    edge: usize,
    /// The hinge's ends, nearest the edge's start and end.
    hp: P2,
    hq: P2,
    /// Into the cut-out.
    into: P2,
    /// Depth in the base cell (to the bend) and in the flat (to the tip).
    cell: f64,
    flat: f64,
    /// The flat's footprint.
    rect: [P2; 4],
    /// Its sides that lie along the cut-out's edges.
    slits: Vec<[P2; 2]>,
    /// Beside a bend inside the plate: the reliefs' width, the depth they
    /// reach to (along into, negative) and whether their ends are round.
    relief: Option<(f64, f64, bool)>,
}

/// The cut-out with each notch taken out of it, as given (in the spec's
/// order): a detour along each notched edge into the cut-out by its depth.
fn notched(ring: &Ring, notches: &[&Notch], depth: impl Fn(&Notch) -> f64) -> Ring {
    let m = ring.points.len();
    let mut points: Vec<P2> = Vec::new();
    let mut arcs: Vec<Option<Curve>> = Vec::new();
    for k in 0..m {
        points.push(ring.points[k]);
        arcs.push(ring.arcs[k]);
        let Some(n) = notches.iter().find(|n| n.edge == k) else {
            continue;
        };
        let q = ring.points[(k + 1) % m];
        let s = depth(n);
        let along = |pt: P2, by: f64| add(pt, scale(n.into, by));
        let d = {
            let e = sub(n.hq, n.hp);
            scale(e, 1.0 / dot(e, e).sqrt())
        };
        // (point, the segment from it): the hinge's ends, or a relief beside
        // each (down beside the tab, round its end, up the tab's side), and
        // across at the depth.
        let mut detour: Vec<(P2, Option<Curve>)> = Vec::new();
        match n.relief {
            Some((w, bottom, round)) => {
                detour.extend(relief(sub(n.hp, scale(d, w)), n.hp, n.into, bottom, round));
            }
            None => detour.push((n.hp, None)),
        }
        if s.abs() > EPS {
            detour.push((along(n.hp, s), None));
            detour.push((along(n.hq, s), None));
        }
        match n.relief {
            Some((w, bottom, round)) => {
                // The other way round: from the tab's side out; each arc moves
                // to the segment that now ends where it began.
                let back = relief(add(n.hq, scale(d, w)), n.hq, n.into, bottom, round);
                let pts: Vec<P2> = back.iter().rev().map(|b| b.0).collect();
                let curves = back
                    .iter()
                    .rev()
                    .skip(1)
                    .map(|b| {
                        b.1.map(|c| match c {
                            Curve::Arc(a) => Curve::Arc(crate::flat::Arc {
                                center: a.center,
                                ccw: !a.ccw,
                            }),
                            other => other,
                        })
                    })
                    .chain(std::iter::once(None));
                detour.extend(pts.into_iter().zip(curves));
            }
            None => detour.push((n.hq, None)),
        }
        for (pt, curve) in detour {
            let last = *points.last().unwrap();
            let fresh = dot(sub(pt, last), sub(pt, last)) > EPS * EPS;
            if fresh && dot(sub(pt, q), sub(pt, q)) > EPS * EPS {
                points.push(pt);
                arcs.push(curve);
            } else if curve.is_some() {
                // The segment from a point already there.
                *arcs.last_mut().unwrap() = curve;
            }
        }
    }
    Ring { points, arcs }
}

/// A relief from `outer` on the edge down to `bottom` along `into` (negative:
/// into the plate) and back up to `inner`: (point, the segment from it).
fn relief(outer: P2, inner: P2, into: P2, bottom: f64, round: bool) -> Vec<(P2, Option<Curve>)> {
    let along = |pt: P2, by: f64| add(pt, scale(into, by));
    if !round {
        return vec![
            (outer, None),
            (along(outer, bottom), None),
            (along(inner, bottom), None),
        ];
    }
    let r = dot(sub(inner, outer), sub(inner, outer)).sqrt() / 2.0;
    let (a, b) = (along(outer, bottom + r), along(inner, bottom + r));
    let c = scale(add(a, b), 0.5);
    let mid = along(c, -r);
    let (u0, u1) = (sub(a, c), sub(mid, c));
    let ccw = u0[0] * u1[1] - u0[1] * u1[0] > 0.0;
    vec![
        (outer, None),
        (a, Some(Curve::Arc(crate::flat::Arc { center: c, ccw }))),
        (b, None),
    ]
}

/// The ring without spikes: a point where a line turns straight back along
/// itself goes (the run there is a slit, kept apart).
fn despiked(mut r: Ring) -> Ring {
    loop {
        let n = r.points.len();
        let spike = (0..n).find(|&i| {
            let (a, b, c) = (
                r.points[(i + n - 1) % n],
                r.points[i],
                r.points[(i + 1) % n],
            );
            let (e, f) = (sub(b, a), sub(c, b));
            r.arcs[(i + n - 1) % n].is_none()
                && r.arcs[i].is_none()
                && (e[0] * f[1] - e[1] * f[0]).abs() < 1e-9 * (dot(e, e) * dot(f, f)).sqrt()
                && dot(e, f) < 0.0
        });
        let Some(i) = spike else {
            return r;
        };
        r.points.remove(i);
        r.arcs.remove(i);
        // A spike that came back to where it started leaves a repeated point.
        let n = r.points.len();
        let (a, b) = (r.points[(i + n - 1) % n], r.points[i % n]);
        if dot(sub(b, a), sub(b, a)) < EPS * EPS {
            r.points.remove(i % n);
            r.arcs.remove(i % n);
        }
    }
}

/// Whether two convex quads overlap (one's boundary inside the other).
fn overlaps(a: &[P2; 4], b: &[P2; 4]) -> bool {
    let samples = |q: &[P2; 4]| -> Vec<P2> {
        (0..4)
            .flat_map(|k| {
                let (p, r) = (q[k], q[(k + 1) % 4]);
                (0..16).map(move |g| add(p, scale(sub(r, p), g as f64 / 16.0)))
            })
            .collect()
    };
    samples(a).into_iter().any(|p| strictly_in(b, p))
        || samples(b).into_iter().any(|p| strictly_in(a, p))
}

/// The same closed boundary, whichever point it starts at.
fn same(a: &Ring, b: &Ring) -> bool {
    let n = a.points.len();
    if n != b.points.len() {
        return false;
    }
    let eq = |p: P2, q: P2| (p[0] - q[0]).abs() < 1e-9 && (p[1] - q[1]).abs() < 1e-9;
    (0..n).any(|s| (0..n).all(|k| eq(a.points[(s + k) % n], b.points[k])))
}

/// A point a fraction f along segment k (an arc through its centre).
fn point_on(r: &Ring, k: usize, f: f64) -> P2 {
    let n = r.points.len();
    let (p, q) = (r.points[k], r.points[(k + 1) % n]);
    match r.arcs[k] {
        Some(Curve::Arc(arc)) => {
            let c = arc.center;
            let rad = dot(sub(p, c), sub(p, c)).sqrt();
            let a0 = (p[1] - c[1]).atan2(p[0] - c[0]);
            let sweep = arc.sweep(p, q);
            let a = a0 + f * sweep;
            [c[0] + rad * a.cos(), c[1] + rad * a.sin()]
        }
        _ => add(p, scale(sub(q, p), f)),
    }
}

/// The distance from pt to segment k (sampled along an arc).
fn distance(r: &Ring, k: usize, pt: P2) -> f64 {
    let n = r.points.len();
    let (p, q) = (r.points[k], r.points[(k + 1) % n]);
    if r.arcs[k].is_none() {
        let d = sub(q, p);
        let f = (dot(sub(pt, p), d) / dot(d, d)).clamp(0.0, 1.0);
        let c = add(p, scale(d, f));
        return dot(sub(pt, c), sub(pt, c)).sqrt();
    }
    (0..=64)
        .map(|g| {
            let c = point_on(r, k, g as f64 / 64.0);
            dot(sub(pt, c), sub(pt, c)).sqrt()
        })
        .fold(f64::MAX, f64::min)
}

/// Whether pt lies strictly inside the convex quad (either way round).
fn strictly_in(quad: &[P2; 4], pt: P2) -> bool {
    let sides: Vec<f64> = (0..4)
        .map(|k| {
            let (a, b) = (quad[k], quad[(k + 1) % 4]);
            let (e, w) = (sub(b, a), sub(pt, a));
            e[0] * w[1] - e[1] * w[0]
        })
        .collect();
    sides.iter().all(|&s| s > 1e-7) || sides.iter().all(|&s| s < -1e-7)
}

#[cfg(test)]
mod tests {
    use crate::spec::PartSpec;

    fn part(flange: &str) -> PartSpec {
        serde_json::from_str(&format!(
            r#"{{"id": "w", "thickness": 2, "bend_radius": 2, "k_factor": 0.4,
            "base": {{"outline": [[0, 0], [100, 0], [100, 60], [0, 60]],
                "cutouts": [{{"outline": [[40, 15], [70, 15], [70, 45], [40, 45]]}}]}},
            "flanges": [{flange}]}}"#
        ))
        .unwrap()
    }

    /// A tab bent out of a window, either way: the solid meshes to its exact
    /// mass; the flat's window shrinks by the tab.
    #[test]
    fn a_flange_on_a_window_edge() {
        for side in ["up", "down"] {
            let spec = part(&format!(
                r#"{{"id": "t", "on": {{"cutout": {{"cutout": 0, "edge": 3}}}}, "angle": 90,
                "length": 12, "side": "{side}", "position": "bend_outside", "datum": "outer",
                "width": {{"offset_start": 3, "offset_end": 3}}}}"#
            ));
            let flat = crate::flat::flat_pattern(&spec).unwrap_or_else(|e| panic!("{side}: {e}"));
            assert_eq!(flat.cutouts.len(), 1);
            assert_eq!(
                flat.cutouts[0].points.len(),
                8,
                "{:?}",
                flat.cutouts[0].points
            );
            assert_eq!(flat.bends.len(), 1);
            let solid = crate::fold::fold(&spec).unwrap_or_else(|e| panic!("{side}: {e}"));
            let exact = crate::fold::exact_mass(&spec).unwrap();
            let mesh = crate::fold::mass(&solid, 2e-4).unwrap();
            let rel = |a: f64, b: f64| (a - b).abs() / b;
            println!("{side}: {exact:?} faces {}", solid.topology.faces.len());
            assert!(
                rel(mesh.volume, exact.volume) < 2e-5,
                "{side}: {} vs {}",
                mesh.volume,
                exact.volume
            );
            assert!(
                rel(mesh.area, exact.area) < 2e-5,
                "{side}: area {} vs {}",
                mesh.area,
                exact.area
            );
            for j in 0..3 {
                let d = (mesh.center_of_mass[j] - exact.center_of_mass[j]).abs();
                assert!(
                    d < 1e-3,
                    "{side}: {:?} vs {:?}",
                    mesh.center_of_mass,
                    exact.center_of_mass
                );
            }
        }
    }

    fn tab(id: &str, edge: usize, length: f64, position: &str, width: &str) -> String {
        format!(
            r#"{{"id": "{id}", "on": {{"cutout": {{"cutout": 0, "edge": {edge}}}}}, "angle": 90,
            "length": {length}, "side": "up", "position": "{position}", "datum": "outer"{width}}}"#
        )
    }

    /// Two tabs facing each other across the window: one notched cut-out.
    #[test]
    fn two_flanges_on_one_window() {
        let w = r#", "width": {"offset_start": 3, "offset_end": 3}"#;
        let spec = part(&format!(
            "{}, {}",
            tab("a", 3, 12.0, "bend_outside", w),
            tab("b", 1, 12.0, "bend_outside", w)
        ));
        let flat = crate::flat::flat_pattern(&spec).unwrap();
        assert_eq!(flat.cutouts[0].points.len(), 12);
        let solid = crate::fold::fold(&spec).unwrap();
        let exact = crate::fold::exact_mass(&spec).unwrap();
        let mesh = crate::fold::mass(&solid, 2e-4).unwrap();
        assert!((mesh.volume - exact.volume).abs() / exact.volume < 2e-5);
    }

    #[test]
    fn what_a_window_flange_refuses() {
        let w = r#", "width": {"offset_start": 3, "offset_end": 3}"#;
        let unsupported = |spec: PartSpec| {
            matches!(
                crate::flat::flat_pattern(&spec),
                Err(crate::SheetError::Unsupported(_))
            )
        };
        // No room for the reliefs beside a bend inside the plate; the full
        // edge (its sides on the window's); longer than the window; two flats
        // meeting.
        let narrow = r#", "width": {"offset_start": 1, "offset_end": 3}"#;
        assert!(unsupported(part(&tab("t", 3, 12.0, "inside", narrow))));
        // A full width with its bend inside the plate: no room for reliefs.
        assert!(unsupported(part(&tab("t", 3, 12.0, "inside", ""))));
        assert!(unsupported(part(&tab("t", 3, 40.0, "bend_outside", w))));
        assert!(unsupported(part(&format!(
            "{}, {}",
            tab("a", 3, 20.0, "bend_outside", w),
            tab("b", 1, 20.0, "bend_outside", w)
        ))));
    }

    /// The bend inside the plate (material inside and outside): reliefs
    /// beside it, as the reference CAD cuts them (straight, T wide, T / 2
    /// past the bend start); its volume.
    #[test]
    fn a_window_flange_with_its_bend_in_the_plate() {
        let w = r#", "width": {"offset_start": 3, "offset_end": 3}"#;
        for (position, volume, round) in [
            ("inside", 10578.194671058469, false),
            ("outside", 10690.194671058465, false),
            ("inside", 0.0, true),
        ] {
            let mut spec = part(&tab("t", 3, 12.0, position, w));
            if round {
                let mut r = spec.relief();
                r.shape = crate::spec::ReliefShape::Round;
                r.depth = 2.0;
                spec.relief = Some(r);
            }
            let flat =
                crate::flat::flat_pattern(&spec).unwrap_or_else(|e| panic!("{position}: {e}"));
            assert_eq!(flat.cutouts.len(), 1);
            let exact = crate::fold::exact_mass(&spec).unwrap();
            if !round {
                assert!(
                    (exact.volume - volume).abs() < 1e-9,
                    "{position}: {}",
                    exact.volume
                );
                // The window, the reliefs and the tab: 12 corners.
                assert_eq!(
                    flat.cutouts[0].points.len(),
                    12,
                    "{:?}",
                    flat.cutouts[0].points
                );
            }
            let solid = crate::fold::fold(&spec).unwrap_or_else(|e| panic!("{position}: {e}"));
            let mesh = crate::fold::mass(&solid, 2e-4).unwrap();
            let rel = |a: f64, b: f64| (a - b).abs() / b;
            assert!(
                rel(mesh.volume, exact.volume) < 2e-5,
                "{position}: {} vs {}",
                mesh.volume,
                exact.volume
            );
            assert!(
                rel(mesh.area, exact.area) < 2e-5,
                "{position}: area {} vs {}",
                mesh.area,
                exact.area
            );
        }
    }

    /// The full edge: the tab's sides lie on the window's, slits in the flat
    /// (each cut once); folded, the tab's sides and the window's walls stay
    /// whole faces, touching across the slit, as the reference CAD has them.
    #[test]
    fn a_full_width_window_flange_slits_its_sides() {
        let spec = part(&tab("t", 3, 12.0, "bend_outside", ""));
        let flat = crate::flat::flat_pattern(&spec).unwrap();
        assert_eq!(
            flat.cutouts[0].points.len(),
            4,
            "{:?}",
            flat.cutouts[0].points
        );
        assert_eq!(flat.slits.len(), 2);
        let reach = 52.39822971502571 - 40.0;
        for [a, b] in &flat.slits {
            let l = ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2)).sqrt();
            assert!((l - reach).abs() < 1e-9, "{l}");
        }
        let inner = 2.0 * (30.0 - reach) + 60.0 + 2.0 * reach;
        assert!((flat.cut_length_inner() - inner).abs() < 1e-9);
        let exact = crate::fold::exact_mass(&spec).unwrap();
        assert!(
            (exact.volume - 10962.743338823086).abs() < 1e-9,
            "{}",
            exact.volume
        );
        assert!(
            (exact.area - 11893.592894744615).abs() < 1e-9,
            "{}",
            exact.area
        );
        let solid = crate::fold::fold(&spec).unwrap();
        assert_eq!(solid.topology.faces.len(), 18);
        let mesh = crate::fold::mass(&solid, 2e-4).unwrap();
        assert!((mesh.volume - exact.volume).abs() / exact.volume < 2e-5);
    }

    /// A lip on a window tab, either way, partial or full width: the chain
    /// folds to its exact mass; a full width's slits run to the lip's end.
    #[test]
    fn lips_on_window_flanges() {
        let w = r#", "width": {"offset_start": 3, "offset_end": 3}"#;
        for (width, side) in [(w, "up"), (w, "down"), ("", "up")] {
            let lip = format!(
                r#"{{"id": "l", "on": {{"tip": "t"}}, "angle": 90, "length": 6, "side": "{side}",
                "position": "outside", "datum": "outer"}}"#
            );
            let spec = part(&format!(
                "{}, {lip}",
                tab("t", 3, 10.0, "bend_outside", width)
            ));
            let flat = crate::flat::flat_pattern(&spec).unwrap_or_else(|e| panic!("{side}: {e}"));
            assert_eq!(flat.bends.len(), 2);
            if width.is_empty() {
                assert_eq!(flat.slits.len(), 2);
                let tip = flat.cutouts[0]
                    .points
                    .iter()
                    .map(|p| p[0])
                    .fold(f64::MAX, f64::min);
                for [a, b] in &flat.slits {
                    assert!(
                        (a[0].max(b[0]) - tip).abs() < 1e-9,
                        "{:?} vs {tip}",
                        flat.slits
                    );
                }
            }
            let solid = crate::fold::fold(&spec).unwrap_or_else(|e| panic!("{side}: {e}"));
            let exact = crate::fold::exact_mass(&spec).unwrap();
            let mesh = crate::fold::mass(&solid, 2e-4).unwrap();
            let rel = |a: f64, b: f64| (a - b).abs() / b;
            assert!(
                rel(mesh.volume, exact.volume) < 2e-5,
                "{side}: {} vs {}",
                mesh.volume,
                exact.volume
            );
            assert!(
                rel(mesh.area, exact.area) < 2e-5,
                "{side}: area {} vs {}",
                mesh.area,
                exact.area
            );
        }
    }

    /// A lip cuts its parent's flat back to where its own bend starts: the
    /// reference CAD's volume for a 12 tab with a 6 lip, either way.
    #[test]
    fn a_lip_cuts_its_parent_back() {
        let w = r#", "width": {"offset_start": 3, "offset_end": 3}"#;
        for side in ["up", "down"] {
            let lip = format!(
                r#"{{"id": "l", "on": {{"tip": "t"}}, "angle": 90, "length": 6, "side": "{side}",
                "position": "outside", "datum": "outer"}}"#
            );
            let spec = part(&format!("{}, {lip}", tab("t", 3, 12.0, "bend_outside", w)));
            let exact = crate::fold::exact_mass(&spec).unwrap();
            assert!(
                (exact.volume - 11036.389342116932).abs() < 1e-6,
                "{side}: {}",
                exact.volume
            );
        }
    }
}
