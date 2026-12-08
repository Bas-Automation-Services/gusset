//! Step (bump) bending: a bend of radius R through angle A made as n small
//! bends (hits) of A / n each, with flat facets between them. Each facet
//! touches the arc of R at its middle, so the legs stay where the single bend
//! puts them. Expanded into features Gusset builds already before anything
//! else: a stepped flange becomes a contour flange, a stepped arc in a
//! profile becomes lines and small arcs, a stepped fold becomes n folds.

use crate::section::section;
use crate::spec::{
    BaseFace, BendLocation, Contour, EdgeRef, Facets, Flange, FoldLine, Hand, PartSpec, Side,
    StepBend,
};
use crate::SheetError;

const EPS: f64 = 1e-9;

impl PartSpec {
    pub(crate) fn has_steps(&self) -> bool {
        self.flanges.iter().any(|f| f.step.is_some())
            || self.contours.iter().any(|c| c.step.is_some())
            || self.folds.iter().any(|f| f.step.is_some())
            || self.base.profile.as_ref().is_some_and(|p| p.step.is_some())
    }

    /// This spec with every stepped bend expanded into plain features.
    pub(crate) fn without_steps(&self) -> Result<PartSpec, SheetError> {
        let mut spec = self.clone();
        // Stepped flanges as contour flanges with an explicit arc.
        let mut flanges = Vec::new();
        let mut contours = Vec::new();
        for f in &self.flanges {
            if f.step.is_some() {
                self.check_stepped(&f.id, &f.on, f.width.as_ref())?;
                contours.push(self.flange_contour(f)?);
            } else {
                flanges.push(f.clone());
            }
        }
        for c in &self.contours {
            if c.step.is_some() {
                if !c.along.is_empty() {
                    return Err(SheetError::Unsupported(format!(
                        "contour {}: stepped along several edges",
                        c.id
                    )));
                }
                self.check_stepped(&c.id, &c.on, c.width.as_ref())?;
            }
            contours.push(c.clone());
        }
        for c in &mut contours {
            let Some(step) = c.step.take() else { continue };
            let hit = step
                .radius
                .or(c.bend_radius)
                .unwrap_or(self.bend_radius);
            let material_left = c.face == BaseFace::Bottom;
            (c.profile, c.bulges) = self.step_arcs(
                &format!("contour {}", c.id),
                &c.profile,
                &c.bulges,
                material_left,
                &step,
                hit,
                c.k_factor,
                true,
            )?;
        }
        spec.flanges = flanges;
        spec.contours = contours;

        if let Some(p) = spec.base.profile.as_mut() {
            if let Some(step) = p.step.take() {
                let hit = step.radius.unwrap_or(self.bend_radius);
                (p.points, p.bulges) = self.step_arcs(
                    "profile",
                    &p.points,
                    &p.bulges,
                    p.material == Hand::Left,
                    &step,
                    hit,
                    None,
                    false,
                )?;
            }
        }

        // Stepped folds as one fold per hit, the zone placed on the line as
        // its location says (the flat stays as written).
        let mut folds = Vec::new();
        let mut order = Vec::new();
        for f in &self.folds {
            let Some(step) = &f.step else {
                folds.push(f.clone());
                continue;
            };
            let what = format!("fold {}", f.id);
            if !(f.angle > 0.0 && f.angle < 180.0) {
                return Err(SheetError::Invalid(format!(
                    "{what}: needs an angle between 0 and 180"
                )));
            }
            self.check_fold_side(f)?;
            let big = f.bend_radius.unwrap_or(self.bend_radius);
            let small = step.radius.unwrap_or(self.bend_radius);
            let theta = f.angle.to_radians();
            let n = self.hits(&what, step, theta, big, small, 0.0, f.k_factor)?;
            let half = theta / (2.0 * n as f64);
            let (allowance, _) = self.bend_allowance(f.angle / n as f64, small, f.k_factor)?;
            let straight = 2.0 * (big - small) * half.tan();
            let pitch = allowance + straight;
            let zone = n as f64 * allowance + (n - 1) as f64 * straight;
            let first = match f.location {
                BendLocation::Centerline => -zone / 2.0,
                BendLocation::Start => 0.0,
                BendLocation::End => -zone,
            } + allowance / 2.0;
            // The turning side: right of the line.
            let [a, b] = f.line;
            let d = [b[0] - a[0], b[1] - a[1]];
            let len = d[0].hypot(d[1]);
            let normal = [d[1] / len, -d[0] / len];
            let mut ids = Vec::new();
            for k in 0..n {
                let s = first + k as f64 * pitch;
                let shift = |p: [f64; 2]| [p[0] + s * normal[0], p[1] + s * normal[1]];
                let id = hit_id(&f.id, k);
                ids.push(id.clone());
                folds.push(FoldLine {
                    id,
                    line: [shift(a), shift(b)],
                    angle: f.angle / n as f64,
                    location: BendLocation::Centerline,
                    side: f.side,
                    bend_radius: Some(small),
                    k_factor: f.k_factor,
                    bounded: f.bounded,
                    step: None,
                });
            }
            order.push((f.id.clone(), ids));
        }
        spec.folds = folds;

        // A stepped flange's hits are its contour's bends: id, id.2, ...
        for f in self.flanges.iter().filter(|f| f.step.is_some()) {
            let c = spec.contours.iter().find(|c| c.id == f.id).unwrap();
            let n = c.bulges.iter().filter(|b| **b != 0.0).count();
            order.push((f.id.clone(), (0..n).map(|k| hit_id(&f.id, k)).collect()));
        }
        spec.bend_order = self
            .bend_order
            .iter()
            .flat_map(|id| match order.iter().find(|(o, _)| o == id) {
                Some((_, ids)) => ids.clone(),
                None => vec![id.clone()],
            })
            .collect();
        Ok(spec)
    }

    /// Refuses a stepped flange or contour that something else is placed on
    /// by id (it becomes several bends), or that meets another flange,
    /// contour or hem at a base corner.
    fn check_stepped(
        &self,
        id: &str,
        on: &EdgeRef,
        width: Option<&crate::spec::Width>,
    ) -> Result<(), SheetError> {
        let unsupported = |what: &str| {
            Err(SheetError::Unsupported(format!(
                "stepped {id}: {what}"
            )))
        };
        let named = |o: &Option<String>| o.as_deref() == Some(id);
        let b = &self.base;
        if self.corner_seams.iter().any(|s| s.flanges.iter().any(|f| f == id))
            || self.face_cuts.iter().any(|c| c.on == id)
            || self.tab_slots.iter().any(|s| s.tip == id || s.face == id)
            || self.gussets.iter().any(|g| g.on == id)
            || self.cross_breaks.iter().any(|c| named(&c.on))
            || b.embosses.iter().any(|e| named(&e.on))
            || b.louvers.iter().any(|e| named(&e.on))
            || b.flanged_holes.iter().any(|e| named(&e.on))
            || b.punches.iter().any(|e| named(&e.on))
        {
            return unsupported("features placed on it");
        }
        match on {
            EdgeRef::Base(e) => {
                let n = b.outline.len();
                let reaches = |w: Option<&crate::spec::Width>, end: bool| {
                    w.is_none_or(|w| (if end { w.offset_end } else { w.offset_start }) < EPS)
                };
                // Its end meets the next edge's start, its start the previous edge's end.
                for (other, here_end) in [((e + 1) % n, true), ((e + n - 1) % n, false)] {
                    if !reaches(width, here_end) {
                        continue;
                    }
                    let meets = |o: &EdgeRef, w: Option<&crate::spec::Width>| {
                        *o == EdgeRef::Base(other) && reaches(w, !here_end)
                    };
                    if self
                        .flanges
                        .iter()
                        .any(|f| f.id != id && meets(&f.on, f.width.as_ref()))
                        || self
                            .contours
                            .iter()
                            .any(|c| c.id != id && meets(&c.on, c.width.as_ref()))
                        || self.hems.iter().any(|h| meets(&h.on, h.width.as_ref()))
                    {
                        return unsupported("at a corner with another feature");
                    }
                }
                Ok(())
            }
            EdgeRef::Tip(_) => Ok(()),
            _ => unsupported("only on a base edge or a tip"),
        }
    }

    /// Refuses a stepped fold whose single bend the fold would turn round: on
    /// a strip (or a part an earlier fold turns) whose own bend lies right of
    /// the line, the left side turns, and the hits would run the wrong way.
    fn check_fold_side(&self, f: &FoldLine) -> Result<(), SheetError> {
        let mut probe = self.clone();
        for g in probe.folds.iter_mut().filter(|g| g.id == f.id) {
            g.step = None;
        }
        let layout = crate::flat::layout(&probe)?;
        let fold = layout.folds.iter().find(|g| g.flange == f.id).unwrap();
        let [a, b] = f.line;
        let right = [b[1] - a[1], a[0] - b[0]];
        if fold.n[0] * right[0] + fold.n[1] * right[1] < 0.0 {
            return Err(SheetError::Unsupported(format!(
                "stepped fold {}: on a strip whose own bend lies right of the line;                  reverse the line",
                f.id
            )));
        }
        Ok(())
    }

    /// A flange as a contour flange of the same size: its inner face as the
    /// profile, the bend as an arc of its radius.
    fn flange_contour(&self, f: &Flange) -> Result<Contour, SheetError> {
        if f.tip_corners.is_some() {
            return Err(SheetError::Unsupported(format!(
                "stepped flange {}: tip corners",
                f.id
            )));
        }
        let t = self.thickness;
        let r = f.bend_radius.unwrap_or(self.bend_radius);
        let (_, k) = self.bend_allowance(f.angle, r, f.k_factor)?;
        let sec = section(t, r, k, f)?;
        let theta = f.angle.to_radians();
        let (sin, cos) = theta.sin_cos();
        // Up: the inner face is the top one and the bend turns towards +z.
        let (z, sign, face) = match f.side {
            Side::Up => (t, 1.0, BaseFace::Top),
            Side::Down => (0.0, -1.0, BaseFace::Bottom),
        };
        let a = [sec.setback, z];
        let b = [sec.setback + r * sin, z + sign * r * (1.0 - cos)];
        let c = [b[0] + sec.straight * cos, b[1] + sign * sec.straight * sin];
        Ok(Contour {
            id: f.id.clone(),
            on: f.on.clone(),
            width: f.width,
            profile: vec![a, b, c],
            bulges: vec![sign * (theta / 4.0).tan(), 0.0],
            face,
            bend_radius: None,
            k_factor: f.k_factor,
            along: Vec::new(),
            step: f.step,
        })
    }

    /// A profile (one face of the sheet) with every arc made as hits of inner
    /// radius `hit`. A line next to an arc runs on to its first or last hit;
    /// with `first_on_face`, a first arc starts at its first hit (the base
    /// runs on to it).
    #[allow(clippy::too_many_arguments)]
    fn step_arcs(
        &self,
        what: &str,
        points: &[[f64; 2]],
        bulges: &[f64],
        material_left: bool,
        step: &StepBend,
        hit: f64,
        k: Option<f64>,
        first_on_face: bool,
    ) -> Result<(Vec<[f64; 2]>, Vec<f64>), SheetError> {
        let t = self.thickness;
        let bulge = |i: usize| bulges.get(i).copied().unwrap_or(0.0);
        let segments = points.len().saturating_sub(1);
        let mut pts = vec![points[0]];
        let mut out: Vec<f64> = Vec::new();
        for i in 0..segments {
            let (p0, p1) = (points[i], points[i + 1]);
            let sweep = 4.0 * bulge(i).atan();
            if sweep == 0.0 {
                out.push(0.0);
                pts.push(p1);
                continue;
            }
            let chord = [p1[0] - p0[0], p1[1] - p0[1]];
            let length = chord[0].hypot(chord[1]);
            let on_profile = length / (2.0 * (sweep.abs() / 2.0).sin());
            // The profile is the bend's outer face where the material is inside the turn.
            let face = if (sweep > 0.0) == material_left { t } else { 0.0 };
            let big = on_profile - face;
            let n = self.hits(what, step, sweep.abs(), big, hit, face, k)?;
            let phi = sweep / n as f64;
            let rotate = |v: [f64; 2], a: f64| {
                let (s, c) = a.sin_cos();
                [v[0] * c - v[1] * s, v[0] * s + v[1] * c]
            };
            let d0 = rotate([chord[0] / length, chord[1] / length], -sweep / 2.0);
            let left = [-d0[1], d0[0]];
            let sign = sweep.signum();
            let centre = [
                p0[0] + sign * on_profile * left[0],
                p0[1] + sign * on_profile * left[1],
            ];
            let tangent = |k: usize| {
                let v = rotate([p0[0] - centre[0], p0[1] - centre[1]], k as f64 * phi);
                [centre[0] + v[0], centre[1] + v[1]]
            };
            let dir = |k: usize| rotate(d0, k as f64 * phi);
            let reach = (phi.abs() / 2.0).tan();
            let (to_corner, to_hit) = (on_profile * reach, (hit + face) * reach);
            let at = |p: [f64; 2], d: [f64; 2], s: f64| [p[0] + s * d[0], p[1] + s * d[1]];
            // Hit j runs from a_j to b_j around corner j, past facet j.
            let corner = |j: usize| at(tangent(j), dir(j), to_corner);
            let start = |j: usize| at(corner(j), dir(j), -to_hit);
            let end = |j: usize| at(corner(j), dir(j + 1), to_hit);
            let line_before = out.last() == Some(&0.0) || (i == 0 && first_on_face);
            if line_before {
                *pts.last_mut().unwrap() = start(0);
            } else {
                out.push(0.0);
                pts.push(start(0));
            }
            for j in 0..n {
                out.push((phi / 4.0).tan());
                pts.push(end(j));
                if j + 1 < n {
                    out.push(0.0);
                    pts.push(start(j + 1));
                }
            }
            if bulge(i + 1) != 0.0 || i + 1 == segments {
                out.push(0.0);
                pts.push(p1);
            }
        }
        Ok((pts, out))
    }

    /// The fewest hits within the step's limit, for a bend of inner radius
    /// `big` through `angle` (radians) made with hits of inner radius `small`.
    /// `face`: 0 when R is the inner face's radius, T when the outer's.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn hits(
        &self,
        what: &str,
        step: &StepBend,
        angle: f64,
        big: f64,
        small: f64,
        face: f64,
        k: Option<f64>,
    ) -> Result<usize, SheetError> {
        let invalid = |m: &str| Err(SheetError::Invalid(format!("{what}: {m}")));
        let Some(rule) = step.rule() else {
            return invalid(
                "a step needs exactly one of bends, chord_tolerance, facet_angle, \
                 facet_distance and pitch",
            );
        };
        if !(small > 0.0 && small < big - EPS) {
            return invalid("the hits' radius must be above 0 and below the bend's");
        }
        let limit = match rule {
            Facets::Bends(n) => {
                return if n >= 1 { Ok(n) } else { invalid("needs at least one bend") };
            }
            Facets::ChordTolerance(x)
            | Facets::FacetAngle(x)
            | Facets::FacetDistance(x)
            | Facets::Pitch(x) => x,
        };
        if !(limit > 0.0) {
            return invalid("the step's limit must be positive");
        }
        let face_radius = big + face;
        for n in 1..=100_000usize {
            let half = angle / (2.0 * n as f64);
            let value = match rule {
                Facets::ChordTolerance(_) => face_radius * (1.0 / half.cos() - 1.0),
                Facets::FacetAngle(_) => half.to_degrees(),
                Facets::FacetDistance(_) => 2.0 * face_radius * half.tan(),
                Facets::Pitch(_) => {
                    let (allowance, _) =
                        self.bend_allowance((2.0 * half).to_degrees(), small, k)?;
                    allowance + 2.0 * (big - small) * half.tan()
                }
                Facets::Bends(_) => unreachable!(),
            };
            if value <= limit + EPS {
                return Ok(n);
            }
        }
        invalid("the step's limit needs too many hits")
    }
}

/// Hit k of a stepped feature: its own id first, then id.2, id.3, ... (as a
/// contour names its bends).
fn hit_id(id: &str, k: usize) -> String {
    match k {
        0 => id.to_string(),
        _ => format!("{id}.{}", k + 1),
    }
}

#[cfg(test)]
mod tests {
    use crate::flat::flat_pattern;
    use crate::fold::{exact_mass, fold, mass};
    use crate::spec::{PartSpec, StepBend};
    use crate::SheetError;
    use opengeometry::tessellation::tessellate;

    /// A 100 x 60 plate, T 2, R 2, K 0.4, with these features.
    fn part(features: &str) -> PartSpec {
        serde_json::from_str(&format!(
            r#"{{ "id": "t", "thickness": 2, "bend_radius": 2, "k_factor": 0.4,
                 "base": {{ "outline": [[0,0],[100,0],[100,60],[0,60]] }}{features} }}"#
        ))
        .unwrap()
    }

    fn flange(extra: &str) -> String {
        format!(
            r#", "flanges": [{{ "id": "f", "on": {{ "base": 2 }}, "angle": 90, "length": 40,
                 "datum": "outer", "position": "outside", "side": "up", "bend_radius": 20{extra} }}]"#
        )
    }

    /// The mesh's extents, per axis.
    fn extents(spec: &PartSpec) -> [[f64; 2]; 3] {
        let mesh = tessellate(&fold(spec).unwrap(), 1e-4, 10_000_000).unwrap();
        std::array::from_fn(|axis| {
            mesh.indices
                .iter()
                .map(|&i| mesh.positions[i as usize * 3 + axis])
                .fold([f64::MAX, f64::MIN], |[a, b], v| [a.min(v), b.max(v)])
        })
    }

    /// The solid is valid: its mesh holds the exact volume.
    fn sound(spec: &PartSpec, name: &str) {
        let exact = exact_mass(spec).unwrap_or_else(|e| panic!("{name}: {e}"));
        let m = mass(&fold(spec).unwrap(), 1e-4).unwrap();
        assert!(
            ((m.volume - exact.volume) / exact.volume).abs() < 1e-5,
            "{name}: mesh {} vs exact {}",
            m.volume,
            exact.volume
        );
    }

    /// A flange written as the contour it is expanded into (no hits yet)
    /// is the same part: same flat, same solid.
    #[test]
    fn a_flange_as_its_contour_is_the_same_part() {
        for (angle, datum, position, side, width, on_tip) in [
            (90.0, "outer", "outside", "up", "", false),
            (90.0, "inner", "inside", "down", "", false),
            (45.0, "tangent", "outside", "up", "", false),
            (135.0, "outer_ortho", "bend_outside", "down", "", false),
            (120.0, "outer", "outer_sharp", "up", "", false),
            (
                90.0,
                "outer",
                "outside",
                "up",
                r#", "width": { "offset_start": 20, "offset_end": 10 }"#,
                false,
            ),
            (60.0, "outer", "outside", "up", "", true),
            (90.0, "inner", "inside", "down", "", true),
        ] {
            let name = format!("{angle} {datum} {position} {side} {width} {on_tip}");
            let lip = |on: &str| {
                format!(
                    r#"{{ "id": "lip", "on": {on}, "angle": {angle}, "length": 30, "datum": "{datum}",
                         "position": "{position}", "side": "{side}", "bend_radius": 12{width} }}"#
                )
            };
            let flanges = if on_tip {
                format!(
                    r#"{{ "id": "f", "on": {{ "base": 2 }}, "angle": 90, "length": 40, "datum": "outer",
                         "position": "outside", "side": "up" }}, {}"#,
                    lip(r#"{ "tip": "f" }"#).replace(&width, "")
                )
            } else {
                lip(r#"{ "base": 2 }"#)
            };
            let smooth = part(&format!(r#", "flanges": [{flanges}]"#));
            let mut contour = smooth.clone();
            let f = contour.flanges.pop().unwrap();
            contour.contours.push(smooth.flange_contour(&f).unwrap());

            let (a, b) = (flat_pattern(&smooth).unwrap(), flat_pattern(&contour).unwrap());
            assert_eq!(a.bends.len(), b.bends.len(), "{name}");
            for (x, y) in a.bends.iter().zip(&b.bends) {
                for (p, q) in x.line.iter().zip(&y.line) {
                    assert!((p[0] - q[0]).abs() < 1e-9 && (p[1] - q[1]).abs() < 1e-9, "{name}");
                }
                assert!((x.angle - y.angle).abs() < 1e-9 && x.up == y.up, "{name}");
                assert!((x.inner_radius - y.inner_radius).abs() < 1e-9, "{name}");
            }
            let (ma, mb) = (exact_mass(&smooth).unwrap(), exact_mass(&contour).unwrap());
            assert!((ma.volume - mb.volume).abs() < 1e-6, "{name}");
            for i in 0..3 {
                assert!((ma.center_of_mass[i] - mb.center_of_mass[i]).abs() < 1e-9, "{name}");
            }
        }
    }

    /// A stepped flange keeps its legs: the same extents as the single bend,
    /// n bends of A / n, and a sound solid.
    #[test]
    fn a_stepped_flange_keeps_its_legs() {
        let smooth = part(&flange(""));
        for (step, n) in [
            (r#""bends": 5"#, 5),
            (r#""bends": 1, "radius": 4"#, 1),
            (r#""facet_angle": 5"#, 9),
            (r#""chord_tolerance": 0.1"#, 8),
            (r#""facet_distance": 3"#, 11),
            (r#""pitch": 4"#, 9),
        ] {
            let spec = part(&flange(&format!(r#", "step": {{ {step} }}"#)));
            let flat = flat_pattern(&spec).unwrap_or_else(|e| panic!("{step}: {e}"));
            assert_eq!(flat.bends.len(), n, "{step}");
            for b in &flat.bends {
                assert!((b.angle - 90.0 / n as f64).abs() < 1e-9 && b.up, "{step}");
            }
            let (e, s) = (extents(&spec), extents(&smooth));
            for axis in 0..3 {
                for end in 0..2 {
                    assert!((e[axis][end] - s[axis][end]).abs() < 1e-6, "{step}: {e:?} {s:?}");
                }
            }
            sound(&spec, step);
        }
    }

    /// Each facet touches the arc of R at its middle, at k A / n; the hits
    /// have radius r; the profile's ends stay.
    #[test]
    fn facets_touch_the_arc_at_equal_angles() {
        let spec = part("");
        let (r_big, n, theta) = (20.0, 6usize, 120f64.to_radians());
        let (sin, cos) = theta.sin_cos();
        // An arc on the profile from (0, 2) turning left about (0, 22).
        let centre = [0.0, 2.0 + r_big];
        let end = [r_big * sin, centre[1] - r_big * cos];
        let tip = [end[0] + 30.0 * cos, end[1] + 30.0 * sin];
        let step = StepBend {
            bends: Some(n),
            ..Default::default()
        };
        let (pts, bulges) = spec
            .step_arcs(
                "test",
                &[[-10.0, 2.0], [0.0, 2.0], end, tip],
                &[0.0, (theta / 4.0).tan(), 0.0],
                false,
                &step,
                2.0,
                None,
                false,
            )
            .unwrap();
        assert_eq!(bulges.iter().filter(|b| **b != 0.0).count(), n);
        assert_eq!(pts[0], [-10.0, 2.0]);
        assert_eq!(*pts.last().unwrap(), tip);
        let phi = theta / n as f64;
        let mut facet = 0;
        for (i, w) in pts.windows(2).enumerate() {
            if bulges[i] != 0.0 {
                let chord = (w[1][0] - w[0][0]).hypot(w[1][1] - w[0][1]);
                assert!((chord / (2.0 * (phi / 2.0).sin()) - 2.0).abs() < 1e-9);
                continue;
            }
            // The line's foot from the centre: R away, at facet * phi.
            let d = [w[1][0] - w[0][0], w[1][1] - w[0][1]];
            let len = d[0].hypot(d[1]);
            let normal = [d[1] / len, -d[0] / len];
            let dist = (w[0][0] - centre[0]) * normal[0] + (w[0][1] - centre[1]) * normal[1];
            assert!((dist.abs() - r_big).abs() < 1e-9, "line {i}: {dist}");
            // The foot's angle from the first facet's, straight below the centre.
            let v = [dist * normal[0], dist * normal[1]];
            let angle = (v[1] * 0.0 - (-1.0) * v[0]).atan2(-v[1]);
            assert!((angle - facet as f64 * phi).abs() < 1e-9, "line {i}: {angle}");
            facet += 1;
        }
        assert_eq!(facet, n + 1);
    }

    #[test]
    fn the_fewest_hits_within_each_limit() {
        let spec = part("");
        let a = 90f64.to_radians();
        let count = |step: StepBend, face: f64| spec.hits("t", &step, a, 20.0, 2.0, face, None);
        let s = |f: fn(&mut StepBend)| {
            let mut step = StepBend::default();
            f(&mut step);
            step
        };
        // Chord: 20 (1 / cos(45 / n) - 1) <= 0.1: cos >= 0.995025, 45 / n <= 5.7106 deg.
        assert_eq!(count(s(|s| s.chord_tolerance = Some(0.1)), 0.0).unwrap(), 8);
        // On the outer face (R 22) it takes more.
        assert_eq!(count(s(|s| s.chord_tolerance = Some(0.1)), 2.0).unwrap(), 9);
        assert_eq!(count(s(|s| s.facet_angle = Some(5.0)), 0.0).unwrap(), 9);
        assert_eq!(count(s(|s| s.facet_angle = Some(4.9)), 0.0).unwrap(), 10);
        // 40 tan(45 / n) <= 3: tan <= 0.075, 45 / n <= 4.2892 deg.
        assert_eq!(count(s(|s| s.facet_distance = Some(3.0)), 0.0).unwrap(), 11);
        // Pitch: (pi / 2n)(2 + 0.8) + 36 tan(pi / 4n) <= 4.
        let pitch = |n: f64| {
            (std::f64::consts::FRAC_PI_2 / n) * 2.8 + 36.0 * (std::f64::consts::FRAC_PI_4 / n).tan()
        };
        assert!(pitch(8.0) > 4.0 && pitch(9.0) <= 4.0);
        assert_eq!(count(s(|s| s.pitch = Some(4.0)), 0.0).unwrap(), 9);
        assert_eq!(count(s(|s| s.bends = Some(3)), 0.0).unwrap(), 3);
        // Refused: no limit, two limits, a zero count, a hit as big as the bend.
        assert!(count(StepBend::default(), 0.0).is_err());
        assert!(count(s(|s| (s.bends, s.pitch) = (Some(2), Some(3.0))), 0.0).is_err());
        assert!(count(s(|s| s.bends = Some(0)), 0.0).is_err());
        let big = s(|s| (s.bends, s.radius) = (Some(2), Some(20.0)));
        assert!(spec.hits("t", &big, a, 20.0, 20.0, 0.0, None).is_err());
    }

    /// A stepped fold keeps the blank: n bends at equal pitch, the zone on
    /// the line as its location says.
    #[test]
    fn a_stepped_fold_keeps_the_flat() {
        let blank = flat_pattern(&part("")).unwrap();
        for (location, centre) in [("centerline", 30.0), ("start", 0.0), ("end", 0.0)] {
            let spec = part(&format!(
                r#", "folds": [{{ "id": "x", "line": [[0, 30], [100, 30]], "angle": 90,
                     "location": "{location}", "side": "up", "bend_radius": 15,
                     "step": {{ "bends": 4 }} }}]"#
            ));
            let flat = flat_pattern(&spec).unwrap();
            assert_eq!(flat.outline.len(), blank.outline.len());
            let mut ys: Vec<f64> = flat.bends.iter().map(|b| b.line[0][1]).collect();
            ys.sort_by(f64::total_cmp);
            assert_eq!(ys.len(), 4, "{location}");
            let (ba, _) = spec.bend_allowance(22.5, 2.0, None).unwrap();
            let pitch = ba + 2.0 * 13.0 * (22.5f64 / 2.0).to_radians().tan();
            let zone = 4.0 * ba + 3.0 * (pitch - ba);
            for w in ys.windows(2) {
                assert!((w[1] - w[0] - pitch).abs() < 1e-9, "{location}");
            }
            // The right side of the line (y below 30) turns.
            let (lo, hi) = (ys[0] - ba / 2.0, ys[3] + ba / 2.0);
            match location {
                "centerline" => assert!(((lo + hi) / 2.0 - centre).abs() < 1e-9),
                "start" => assert!((hi - 30.0).abs() < 1e-9 && (hi - lo - zone).abs() < 1e-9),
                _ => assert!((lo - 30.0).abs() < 1e-9 && (hi - lo - zone).abs() < 1e-9),
            }
            sound(&spec, location);
        }
    }

    #[test]
    fn stepped_arcs_in_contours_and_profiles_are_sound() {
        let q = (std::f64::consts::PI / 8.0).tan();
        let first_arc = part(&format!(
            r#", "contours": [{{ "id": "c", "on": {{ "base": 2 }}, "face": "top",
                 "profile": [[0, 2], [20, 22], [20, 40]], "bulges": [{q}, 0],
                 "step": {{ "facet_angle": 6 }} }}]"#
        ));
        assert_eq!(flat_pattern(&first_arc).unwrap().bends.len(), 8);
        sound(&first_arc, "first arc");
        let profile: PartSpec = serde_json::from_str(&format!(
            r#"{{ "id": "t", "thickness": 2, "bend_radius": 2, "k_factor": 0.4,
                 "base": {{ "profile": {{ "points": [[0,60],[0,30],[30,0],[70,0],[100,30],[100,60]],
                   "bulges": [0,{q},0,{q},0], "material": "left", "width": 80,
                   "step": {{ "bends": 4 }} }} }} }}"#
        ))
        .unwrap();
        assert_eq!(flat_pattern(&profile).unwrap().bends.len(), 8);
        sound(&profile, "profile");
    }

    #[test]
    fn stepped_bends_refused_where_unsupported() {
        let unsupported = |spec: PartSpec, what: &str| match flat_pattern(&spec) {
            Err(SheetError::Unsupported(_)) => {}
            other => panic!("{what}: {:?}", other.map(|f| f.bends.len())),
        };
        let step = r#", "step": { "bends": 3 }"#;
        let corner = format!(
            r#", "flanges": [{{ "id": "f", "on": {{ "base": 2 }}, "angle": 90, "length": 40,
                 "datum": "outer", "position": "outside", "side": "up", "bend_radius": 20{step} }},
                {{ "id": "g", "on": {{ "base": 1 }}, "angle": 90, "length": 20,
                 "datum": "outer", "position": "outside", "side": "up" }}]"#
        );
        unsupported(part(&corner), "corner");
        // Clear of the corner: fine.
        let clear = corner.replace(
            r#""bend_radius": 20, "step""#,
            r#""bend_radius": 20, "width": { "offset_start": 20, "offset_end": 0 }, "step""#,
        );
        flat_pattern(&part(&clear)).unwrap();
        let tip = flange(&format!(r#", "tip_corners": {{ "round": {{ "radius": 3 }} }}{step}"#));
        unsupported(part(&tip), "tip corners");
        let on_it = format!(
            r#"{}, "face_cuts": [{{ "on": "f", "holes": [{{ "center": [50, 20], "diameter": 4 }}] }}]"#,
            flange(step)
        );
        unsupported(part(&on_it), "features on it");
        // A stepped fold on a strip whose line turns the strip's bend side.
        let strip = format!(
            r#"{}, "folds": [{{ "id": "x", "line": [[100, 80], [0, 80]], "angle": 45,
                 "location": "centerline", "side": "up", "bend_radius": 10{step} }}]"#,
            flange("").replace(r#", "bend_radius": 20"#, "")
        );
        sound(&part(&strip), "fold on a strip, away from its bend");
        let towards = strip.replace("[[100, 80], [0, 80]]", "[[0, 80], [100, 80]]");
        unsupported(part(&towards), "fold on a strip, towards its bend");
    }
}
