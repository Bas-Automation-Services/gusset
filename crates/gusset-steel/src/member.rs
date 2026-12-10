//! A member: a profile run along a length, its ends cut square, at saw
//! angles or by any plane, as an exact solid.
//!
//! The member's own frame: the section in x (across) and y (up), centred on
//! its bounding box, and z along the member: its axis (x = y = 0) runs from 0
//! at the start to its length at the end.

use crate::catalog::{profile, Shape};
use crate::section::{gauss, section, Edge, Section, P2};
use gusset_sheet::fold::{accuracy, Mass};
use gusset_sheet::SheetError;
use opengeometry::brep::{
    boundary, plane_boundary, projected_boundary, uv_line, BrepEnvelope, Builder, CurveGeometry,
    Frame3, Orientation, SurfaceGeometry, Use,
};
use opengeometry::exchange::export_step_in;
use opengeometry::math::Interval;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::f64::consts::TAU;

/// The steepest end cut, in degrees from square.
const STEEPEST: f64 = 89.0;

/// A member as written in `member.json`.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MemberSpec {
    pub id: String,
    pub profile: ProfileRef,
    /// mm, along the member's axis.
    pub length: f64,
    /// Square when left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub start_cut: Option<Cut>,
    /// Square when left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub end_cut: Option<Cut>,
}

/// A catalog profile by name (`"IPE 200"`), or a shape of its own.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(untagged)]
pub enum ProfileRef {
    Name(String),
    Shape(Shape),
}

/// An end cut: any plane in the member's frame, or a plane through the axis
/// at that end tilted by saw angles.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(untagged)]
pub enum Cut {
    Plane(CutPlane),
    Angles(SawAngles),
}

#[derive(Clone, Debug, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CutPlane {
    pub point: [f64; 3],
    /// Either way along the plane's normal.
    pub normal: [f64; 3],
}

/// Degrees from square. A positive angle makes the member longer at that
/// end towards +y (`web`: the cut seen in the web's plane) or +x (`flange`:
/// seen in the flange's plane).
#[derive(Clone, Debug, Default, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SawAngles {
    #[serde(default)]
    pub web: f64,
    #[serde(default)]
    pub flange: f64,
}

/// An end plane as z = z0 + g · (x, y).
#[derive(Clone, Copy, Debug, PartialEq)]
struct EndPlane {
    z0: f64,
    g: P2,
}

impl EndPlane {
    fn z(&self, p: P2) -> f64 {
        self.z0 + self.g[0] * p[0] + self.g[1] * p[1]
    }

    /// The tangent of its angle from square.
    fn slope(&self) -> f64 {
        self.g[0].hypot(self.g[1])
    }

    /// The plane's frame, its normal out of the member at the start
    /// (`out = -1`) or the end (`out = 1`).
    fn frame(&self, out: f64) -> Frame3 {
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

impl MemberSpec {
    pub fn shape(&self) -> Result<Shape, SheetError> {
        match &self.profile {
            ProfileRef::Shape(shape) => Ok(shape.clone()),
            ProfileRef::Name(name) => profile(name).map(|p| p.shape.clone()).ok_or_else(|| {
                SheetError::Invalid(format!("{}: no profile {name} in the catalog", self.id))
            }),
        }
    }

    /// The section and both end planes, or why they make no member.
    fn resolved(&self) -> Result<(Section, [EndPlane; 2]), SheetError> {
        let invalid = |m: String| Err(SheetError::Invalid(format!("{}: {m}", self.id)));
        if !(self.length > 0.0) {
            return invalid("the length must be positive".into());
        }
        let s = section(&self.shape()?);
        let mut planes = [EndPlane {
            z0: 0.0,
            g: [0.0; 2],
        }; 2];
        for (k, (cut, name)) in [(&self.start_cut, "start"), (&self.end_cut, "end")]
            .into_iter()
            .enumerate()
        {
            let at = [0.0, self.length][k];
            let sign = [-1.0, 1.0][k];
            planes[k] = match cut {
                None => EndPlane {
                    z0: at,
                    g: [0.0; 2],
                },
                Some(Cut::Angles(a)) => EndPlane {
                    z0: at,
                    g: [a.flange, a.web].map(|d| sign * d.to_radians().tan()),
                },
                Some(Cut::Plane(p)) => {
                    let n = p.normal;
                    if !(n[2].abs() > 1e-12 * n[0].hypot(n[1])) {
                        return invalid(format!("the {name} cut runs along the member"));
                    }
                    EndPlane {
                        z0: (n[0] * p.point[0] + n[1] * p.point[1]) / n[2] + p.point[2],
                        g: [-n[0] / n[2], -n[1] / n[2]],
                    }
                }
            };
            if !(planes[k].slope() <= STEEPEST.to_radians().tan()) {
                return invalid(format!(
                    "the {name} cut leans more than {STEEPEST} degrees from square"
                ));
            }
        }
        // The member's length along each line of the section must stay
        // positive: its least over the outline.
        let [start, end] = planes;
        let d = [end.g[0] - start.g[0], end.g[1] - start.g[1]];
        if !(end.z0 - start.z0 + lowest(&s.outer, d) > 1e-6) {
            return invalid("the end cuts meet inside the member".into());
        }
        Ok((s, planes))
    }
}

/// The least of d · p over a loop.
fn lowest(edges: &[Edge], d: P2) -> f64 {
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

/// Volume, surface area and centre of mass in closed form (the sides'
/// area integrated along the outline).
pub fn exact_mass(spec: &MemberSpec) -> Result<Mass, SheetError> {
    let (s, [start, end]) = spec.resolved()?;
    let [a, sx, sy, xx, yy, xy] = s.moments();
    // ∫ g · p dA and ∫ (g · p)² dA
    let lin = |g: P2| g[0] * sx + g[1] * sy;
    let quad = |g: P2| g[0] * g[0] * xx + 2.0 * g[0] * g[1] * xy + g[1] * g[1] * yy;
    let (h0, d) = (
        end.z0 - start.z0,
        [end.g[0] - start.g[0], end.g[1] - start.g[1]],
    );
    let volume = h0 * a + lin(d);
    let mx = h0 * sx + d[0] * xx + d[1] * xy;
    let my = h0 * sy + d[0] * xy + d[1] * yy;
    let squared = |p: EndPlane| p.z0 * p.z0 * a + 2.0 * p.z0 * lin(p.g) + quad(p.g);
    let mz = (squared(end) - squared(start)) / 2.0;
    let caps = a * ((1.0 + start.slope().powi(2)).sqrt() + (1.0 + end.slope().powi(2)).sqrt());
    let sides: f64 = s
        .outer
        .iter()
        .chain(s.holes.iter().flatten())
        .map(|e| {
            gauss()
                .iter()
                .map(|&(t, w)| {
                    let (p, dp) = e.at(t);
                    w * (end.z(p) - start.z(p)) * dp[0].hypot(dp[1])
                })
                .sum::<f64>()
        })
        .sum();
    Ok(Mass {
        volume,
        area: caps + sides,
        center_of_mass: [mx / volume, my / volume, mz / volume],
    })
}

pub fn step(spec: &MemberSpec) -> Result<String, SheetError> {
    let (text, _report) = export_step_in(&solid(spec)?, "millimetre", "millimetre")?;
    Ok(text)
}

/// The member as one closed shell: a side face per outline edge (a plane
/// for a line, a cylinder for an arc) and a plane at each end. A cut across
/// a cylinder at an angle is an ellipse.
pub fn solid(spec: &MemberSpec) -> Result<BrepEnvelope, SheetError> {
    let (s, planes) = spec.resolved()?;
    let mut b = Builder::new(spec.id.clone(), accuracy())?;
    // Enough to hold the section: the farthest any edge reaches from the axis.
    let reach = s
        .outer
        .iter()
        .map(|e| e.from[0].hypot(e.from[1]) + e.radius().unwrap_or(0.0))
        .fold(0.0, f64::max);
    let z_range = [
        planes[0].z0 - planes[0].slope() * reach,
        planes[1].z0 + planes[1].slope() * reach,
    ];
    let mut caps: Vec<[Vec<Use>; 2]> = Vec::new();
    for (k, edges) in std::iter::once(&s.outer).chain(&s.holes).enumerate() {
        let n = edges.len();
        let v: Vec<[u32; 2]> = edges
            .iter()
            .map(|e| planes.map(|pl| b.vertex([e.from[0], e.from[1], pl.z(e.from)])))
            .collect();
        let along: Vec<u32> = edges
            .iter()
            .map(|e| {
                let line = CurveGeometry::Line {
                    origin: [e.from[0], e.from[1], planes[0].z(e.from)],
                    direction: [0.0, 0.0, 1.0],
                };
                Ok(b.edge(
                    line,
                    span(0.0, planes[1].z(e.from) - planes[0].z(e.from))?,
                    false,
                ))
            })
            .collect::<Result<_, SheetError>>()?;
        // Each outline edge at both ends: (edge, from, to, sense).
        let mut rims: [Vec<(u32, u32, u32, Orientation)>; 2] = [Vec::new(), Vec::new()];
        for (j, e) in edges.iter().enumerate() {
            let next = (j + 1) % n;
            let (from, to) = (v[j], v[next]);
            let key = format!("side.{k}.{j}");
            match (e.arc, e.radius(), e.angles()) {
                (Some(arc), Some(r), Some((start, sweep))) => {
                    // Angles from 0 up, so the cylinder's chart holds them.
                    let start = if start.min(start + sweep) < 0.0 {
                        start + TAU
                    } else {
                        start
                    };
                    let (lo, hi) = (start.min(start + sweep), start.max(start + sweep));
                    let c = arc.center;
                    let cylinder = SurfaceGeometry::Cylinder {
                        frame: Frame3 {
                            origin: [c[0], c[1], 0.0],
                            x: [1.0, 0.0, 0.0],
                            y: [0.0, 1.0, 0.0],
                            z: [0.0, 0.0, 1.0],
                        },
                        radius: r,
                    };
                    let sense = if sweep > 0.0 {
                        Orientation::Forward
                    } else {
                        Orientation::Reverse
                    };
                    let at_angle = |t: f64| [c[0] + r * t.cos(), c[1] + r * t.sin()];
                    let mut rim = [0; 2];
                    let mut pcurves = Vec::new();
                    for end in 0..2 {
                        let pl = planes[end];
                        let (from, to) = (from[end], to[end]);
                        let (from, to, edge_sense) = if end == 0 {
                            (from, to, sense)
                        } else {
                            (to, from, flip(sense))
                        };
                        if pl.slope() < 1e-12 {
                            let circle = CurveGeometry::Circle {
                                frame: Frame3 {
                                    origin: [c[0], c[1], pl.z0],
                                    x: [1.0, 0.0, 0.0],
                                    y: [0.0, 1.0, 0.0],
                                    z: [0.0, 0.0, 1.0],
                                },
                                radius: r,
                            };
                            rim[end] = b.edge(circle, span(lo, hi)?, false);
                            pcurves.push(boundary(
                                rim[end],
                                from,
                                to,
                                edge_sense,
                                uv_line([0.0, pl.z0], [1.0, 0.0]),
                            ));
                        } else {
                            // t = θ - φ, φ the direction the plane rises in.
                            let (phi, k) = (pl.g[1].atan2(pl.g[0]), pl.slope());
                            let x = unit([phi.cos(), phi.sin(), k]);
                            let y = [-phi.sin(), phi.cos(), 0.0];
                            let ellipse = CurveGeometry::Ellipse {
                                frame: Frame3 {
                                    origin: [c[0], c[1], pl.z(c)],
                                    x,
                                    y,
                                    z: cross(x, y),
                                },
                                major_radius: r * (1.0 + k * k).sqrt(),
                                minor_radius: r,
                            };
                            rim[end] = b.edge(ellipse, span(lo - phi, hi - phi)?, false);
                            let hint = [lo, pl.z(at_angle(lo))];
                            pcurves.push(projected_boundary(
                                &b,
                                &cylinder,
                                rim[end],
                                from,
                                to,
                                edge_sense,
                                Some(hint),
                            )?);
                        }
                        rims[end].push((rim[end], v[j][end], v[next][end], sense));
                    }
                    let [bottom, top] = [pcurves.remove(0), pcurves.remove(0)];
                    let uses = vec![
                        bottom,
                        boundary(
                            along[next],
                            to[0],
                            to[1],
                            Orientation::Forward,
                            uv_line([start + sweep, planes[0].z(e.to)], [0.0, 1.0]),
                        ),
                        top,
                        boundary(
                            along[j],
                            from[1],
                            from[0],
                            Orientation::Reverse,
                            uv_line([start, planes[0].z(e.from)], [0.0, 1.0]),
                        ),
                    ];
                    let face = b.face(&key, cylinder, [[lo, hi], z_range], uses)?;
                    if !arc.ccw {
                        b.set_face_sense(face, Orientation::Reverse)?;
                    }
                }
                _ => {
                    let d = [e.to[0] - e.from[0], e.to[1] - e.from[1]];
                    let len = d[0].hypot(d[1]);
                    let x = [d[0] / len, d[1] / len, 0.0];
                    let frame = Frame3 {
                        origin: [e.from[0], e.from[1], 0.0],
                        x,
                        y: [0.0, 0.0, 1.0],
                        z: [x[1], -x[0], 0.0],
                    };
                    let mut rim = [0; 2];
                    for end in 0..2 {
                        let pl = planes[end];
                        let rise = pl.z(e.to) - pl.z(e.from);
                        let line = CurveGeometry::Line {
                            origin: [e.from[0], e.from[1], pl.z(e.from)],
                            direction: unit([d[0], d[1], rise]),
                        };
                        rim[end] = b.edge(line, span(0.0, len.hypot(rise))?, false);
                        rims[end].push((rim[end], from[end], to[end], Orientation::Forward));
                    }
                    let uses = vec![
                        plane_boundary(&b, frame, rim[0], from[0], to[0], Orientation::Forward)?,
                        plane_boundary(&b, frame, along[next], to[0], to[1], Orientation::Forward)?,
                        plane_boundary(&b, frame, rim[1], to[1], from[1], Orientation::Reverse)?,
                        plane_boundary(
                            &b,
                            frame,
                            along[j],
                            from[1],
                            from[0],
                            Orientation::Reverse,
                        )?,
                    ];
                    b.face(
                        &key,
                        SurfaceGeometry::Plane { frame },
                        [[0.0, len], z_range],
                        uses,
                    )?;
                }
            }
        }
        // The start seen from outside, so its loops run backwards.
        let (start, end) = (planes[0].frame(-1.0), planes[1].frame(1.0));
        let start_uses = rims[0]
            .iter()
            .rev()
            .map(|&(e, from, to, sense)| plane_boundary(&b, start, e, to, from, flip(sense)))
            .collect::<Result<_, _>>()?;
        let end_uses = rims[1]
            .iter()
            .map(|&(e, from, to, sense)| plane_boundary(&b, end, e, from, to, sense))
            .collect::<Result<_, _>>()?;
        caps.push([start_uses, end_uses]);
    }
    let mut caps = caps.into_iter();
    let [start_outer, end_outer] = caps.next().expect("an outer loop");
    let (start_holes, end_holes): (Vec<_>, Vec<_>) = caps.map(|[s, e]| (s, e)).unzip();
    for (key, out, outer, holes) in [
        ("start", -1.0, start_outer, start_holes),
        ("end", 1.0, end_outer, end_holes),
    ] {
        let pl = planes[usize::from(out > 0.0)];
        let size = 2.0 * reach * (1.0 + pl.slope().powi(2)).sqrt();
        let frame = pl.frame(out);
        b.face_with_holes(
            key,
            SurfaceGeometry::Plane { frame },
            [[-size, size]; 2],
            outer,
            holes,
        )?;
    }
    Ok(b.finish_solid()?)
}

fn span(lo: f64, hi: f64) -> Result<Interval, SheetError> {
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::catalog::catalog;
    use gusset_sheet::fold::mass;
    use std::f64::consts::PI;

    fn member(profile: &str, length: f64) -> MemberSpec {
        MemberSpec {
            id: profile.into(),
            profile: ProfileRef::Name(profile.into()),
            length,
            start_cut: None,
            end_cut: None,
        }
    }

    fn angles(web: f64, flange: f64) -> Option<Cut> {
        Some(Cut::Angles(SawAngles { web, flange }))
    }

    /// The solid's meshed volume, area and centre against the closed form.
    fn assert_mass_agrees(spec: &MemberSpec) {
        let brep = solid(spec).unwrap_or_else(|e| panic!("{}: {e}", spec.id));
        let exact = exact_mass(spec).unwrap();
        // Fine enough that the chord error stays under 1e-4 on a 10 mm bar.
        let meshed = mass(&brep, 2e-4).unwrap_or_else(|e| panic!("{}: {e}", spec.id));
        let rel = |a: f64, b: f64| (a - b).abs() / b;
        let id = &spec.id;
        assert!(
            rel(meshed.volume, exact.volume) < 1e-4,
            "{id}: volume {} vs {}",
            meshed.volume,
            exact.volume
        );
        assert!(
            rel(meshed.area, exact.area) < 1e-4,
            "{id}: area {} vs {}",
            meshed.area,
            exact.area
        );
        for k in 0..3 {
            let (m, e) = (meshed.center_of_mass[k], exact.center_of_mass[k]);
            assert!((m - e).abs() < 1e-3, "{id}: centre {k}: {m} vs {e}");
        }
    }

    #[test]
    fn every_catalog_profile_builds_a_valid_solid_of_its_exact_mass() {
        for p in catalog() {
            assert_mass_agrees(&member(&p.id, 1000.0));
        }
    }

    #[test]
    fn every_catalog_profile_cut_at_compound_angles_and_by_a_plane() {
        for p in catalog() {
            let mut spec = member(&p.id, 1000.0);
            spec.start_cut = angles(30.0, -15.0);
            spec.end_cut = Some(Cut::Plane(CutPlane {
                point: [10.0, 0.0, 1000.0],
                normal: [-0.3, 0.5, 1.0],
            }));
            assert_mass_agrees(&spec);
        }
    }

    #[test]
    fn a_round_bar_cut_at_an_angle_has_its_textbook_centre() {
        // Cut through the axis: the volume stays πr²L, the centre rises by
        // r² tan²a / 8L (the probe's formula).
        let (r, l, a) = (20.0, 300.0, 60f64.to_radians());
        let mut spec = member("RD40", l);
        spec.profile = ProfileRef::Shape(Shape::Circle { diameter: 2.0 * r });
        spec.end_cut = angles(60.0, 0.0);
        let m = exact_mass(&spec).unwrap();
        assert!((m.volume - PI * r * r * l).abs() < 1e-6 * m.volume);
        assert!(
            (m.center_of_mass[2] - (l / 2.0 + r * r * a.tan().powi(2) / (8.0 * l))).abs() < 1e-9
        );
        assert_mass_agrees(&spec);
    }

    #[test]
    fn a_positive_angle_makes_the_member_longer_towards_plus() {
        let mut spec = member("IPE 200", 1000.0);
        spec.end_cut = angles(10.0, 0.0);
        let (_, [_, end]) = spec.resolved().unwrap();
        assert!(end.z([0.0, 100.0]) > 1000.0 && end.z([50.0, 0.0]) == 1000.0);
        spec.start_cut = angles(0.0, 10.0);
        let (_, [start, _]) = spec.resolved().unwrap();
        assert!(start.z([50.0, 0.0]) < 0.0);
    }

    #[test]
    fn a_mitered_member_exports_ellipses_on_its_fillets() {
        let mut spec = member("IPE 200", 6000.0);
        spec.end_cut = angles(45.0, 0.0);
        let text = step(&spec).unwrap();
        assert_eq!(text.matches("MANIFOLD_SOLID_BREP").count(), 1);
        assert_eq!(text.matches("CYLINDRICAL_SURFACE").count(), 4);
        assert_eq!(text.matches("ELLIPSE(").count(), 4);
        assert!(!text.contains("B_SPLINE"));
    }

    #[test]
    fn a_member_exports_exact_planes_and_cylinders() {
        let text = step(&member("IPE 200", 6000.0)).unwrap();
        // Four root fillets; every other face a plane (12 sides and 2 ends).
        assert_eq!(text.matches("CYLINDRICAL_SURFACE").count(), 4);
        assert_eq!(text.matches("PLANE(").count(), 14);
        assert!(!text.contains("B_SPLINE"));
        let tube = step(&member("CHS 139.7x4", 1000.0)).unwrap();
        assert_eq!(tube.matches("CYLINDRICAL_SURFACE").count(), 4);
    }

    #[test]
    fn a_member_is_refused_without_a_length_or_a_known_profile() {
        assert!(matches!(
            solid(&member("IPE 200", 0.0)),
            Err(SheetError::Invalid(_))
        ));
        let e = solid(&member("IPE 201", 100.0)).unwrap_err();
        assert_eq!(
            e,
            SheetError::Invalid("IPE 201: no profile IPE 201 in the catalog".into())
        );
    }

    #[test]
    fn cuts_that_lean_too_far_or_meet_inside_are_refused() {
        let mut spec = member("IPE 200", 100.0);
        spec.end_cut = angles(89.5, 0.0);
        assert_eq!(
            solid(&spec).unwrap_err(),
            SheetError::Invalid(
                "IPE 200: the end cut leans more than 89 degrees from square".into()
            )
        );
        // Opposite angles cut parallel: 100 long on every line.
        spec.start_cut = angles(-45.0, 0.0);
        spec.end_cut = angles(45.0, 0.0);
        assert!(solid(&spec).is_ok());
        // The same angle at both ends: 100 longer at the top, so nothing
        // left at the bottom.
        spec.start_cut = angles(45.0, 0.0);
        assert_eq!(
            solid(&spec).unwrap_err(),
            SheetError::Invalid("IPE 200: the end cuts meet inside the member".into())
        );
        spec.end_cut = Some(Cut::Plane(CutPlane {
            point: [0.0; 3],
            normal: [1.0, 0.0, 0.0],
        }));
        assert_eq!(
            solid(&spec).unwrap_err(),
            SheetError::Invalid("IPE 200: the end cut runs along the member".into())
        );
    }

    #[test]
    fn a_member_reads_from_json_by_name_or_shape() {
        let by_name: MemberSpec = serde_json::from_str(
            r#"{ "id": "c", "profile": "HEA 200", "length": 3000,
                 "start_cut": { "web": 30 }, "end_cut": { "point": [0, 0, 3000], "normal": [0, 1, 2] } }"#,
        )
        .unwrap();
        assert_eq!(by_name.start_cut, angles(30.0, 0.0));
        assert!(matches!(by_name.end_cut, Some(Cut::Plane(_))));
        let by_shape: MemberSpec = serde_json::from_str(
            r#"{ "id": "c", "profile": { "kind": "rect", "width": 100, "height": 10 }, "length": 3000 }"#,
        )
        .unwrap();
        assert_eq!(
            by_shape.shape().unwrap(),
            Shape::Rect {
                width: 100.0,
                height: 10.0
            }
        );
        // 53.83 cm², as published to its rounding; symmetric cuts through
        // the axis keep the volume.
        assert!((exact_mass(&by_name).unwrap().volume / 3000.0 - 5383.0).abs() < 0.5);
        assert!(serde_json::from_str::<MemberSpec>(
            r#"{ "id": "c", "profile": "HEA 200", "length": 1, "end_cut": { "webb": 3 } }"#
        )
        .is_err());
    }
}
