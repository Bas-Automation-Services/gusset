//! A member: a profile run along a length, its ends cut square, at saw
//! angles or by any plane, coped and notched, drilled, as an exact solid.
//!
//! The member's own frame: the section in x (across) and y (up), centred on
//! its bounding box, and z along the member: its axis (x = y = 0) runs from 0
//! at the start to its length at the end.

use crate::build::{solid as build, EndPlane, Stack};
use crate::catalog::{profile, Shape};
use crate::curved::{Rolled, Turn};
use crate::holes::{resolve, Hole, HoleSpec};
use crate::prism::{as_section, Carrier, Carriers, Cutout, Region};
use crate::section::{gauss, lowest, section, Section, P2};
use gusset_sheet::fold::Mass;
use gusset_sheet::SheetError;
use opengeometry::brep::BrepEnvelope;
use opengeometry::exchange::export_step_in;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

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
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub holes: Vec<HoleSpec>,
    /// Copes and notches at the ends.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub notches: Vec<NotchSpec>,
    /// Rolled along an arc: the length is then the arc's along the axis.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rolled: Option<Rolled>,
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

#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum MemberEnd {
    Start,
    End,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum SectionSide {
    Top,
    Bottom,
    Left,
    Right,
}

/// A cope or notch: a rectangle of the section taken out at an end, for
/// `length` along the member's axis from that end. Its corners are sharp.
/// Give `from` and `depth` (a cope: everything within depth of that side of
/// the section) or `corners` (any rectangle, two opposite corners in the
/// section's x and y).
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct NotchSpec {
    pub end: MemberEnd,
    pub length: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub from: Option<SectionSide>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub depth: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub corners: Option<[[f64; 2]; 2]>,
}

/// A member resolved: its section and cutouts, the planes between its
/// prisms (the end planes first and last), each prism's region and the holes.
pub(crate) struct Model {
    pub section: Section,
    pub cuts: Vec<Cutout>,
    /// Which end each cut is at, and where along the axis its prism starts.
    pub cut_at: Vec<(MemberEnd, f64)>,
    pub planes: Vec<EndPlane>,
    pub regions: Vec<Region>,
    pub holes: Vec<Hole>,
}

impl Model {
    fn stack(&self) -> Stack<'_> {
        Stack {
            carriers: Carriers {
                section: &self.section,
                cuts: &self.cuts,
            },
            planes: self.planes.clone(),
            regions: self.regions.clone(),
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

    /// The two end planes, or why they make no member of this section.
    fn ends(&self, s: &Section) -> Result<[EndPlane; 2], String> {
        if !(self.length > 0.0) {
            return Err("the length must be positive".into());
        }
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
                        return Err(format!("the {name} cut runs along the member"));
                    }
                    EndPlane {
                        z0: (n[0] * p.point[0] + n[1] * p.point[1]) / n[2] + p.point[2],
                        g: [-n[0] / n[2], -n[1] / n[2]],
                    }
                }
            };
            if !(planes[k].slope() <= STEEPEST.to_radians().tan()) {
                return Err(format!(
                    "the {name} cut leans more than {STEEPEST} degrees from square"
                ));
            }
        }
        // The member's length along each line of the section must stay
        // positive: its least over the outline.
        let [start, end] = planes;
        let d = [end.g[0] - start.g[0], end.g[1] - start.g[1]];
        if !(end.z0 - start.z0 + lowest(&s.outer, d) > 1e-6) {
            return Err("the end cuts meet inside the member".into());
        }
        Ok(planes)
    }

    /// The rectangle each notch takes out, and where its prism starts.
    fn cutouts(
        &self,
        s: &Section,
        [start, end]: [EndPlane; 2],
    ) -> Result<Vec<(Cutout, MemberEnd, f64)>, String> {
        let reach = s
            .outer
            .iter()
            .map(|e| e.from[0].hypot(e.from[1]) + e.radius().unwrap_or(0.0))
            .fold(0.0, f64::max);
        let big = 2.0 * reach + 1.0;
        let [x0, y0] = [lowest(&s.outer, [1.0, 0.0]), lowest(&s.outer, [0.0, 1.0])];
        let [x1, y1] = [
            -lowest(&s.outer, [-1.0, 0.0]),
            -lowest(&s.outer, [0.0, -1.0]),
        ];
        let mut out = Vec::new();
        for (k, n) in self.notches.iter().enumerate() {
            let fail = |m: &str| Err(format!("notch {k}: {m}"));
            if !(n.length > 0.0) {
                return fail("the length must be positive");
            }
            let cut = match (n.from, n.depth, n.corners) {
                (Some(side), Some(d), None) if d > 0.0 => {
                    let (lo, hi) = match side {
                        SectionSide::Top => ([-big, y1 - d], [big, big]),
                        SectionSide::Bottom => ([-big, -big], [big, y0 + d]),
                        SectionSide::Left => ([-big, -big], [x0 + d, big]),
                        SectionSide::Right => ([x1 - d, -big], [big, big]),
                    };
                    Cutout { lo, hi }
                }
                (None, None, Some([a, b])) => Cutout {
                    lo: [a[0].min(b[0]), a[1].min(b[1])],
                    hi: [a[0].max(b[0]), a[1].max(b[1])],
                },
                _ => return fail("give from and a positive depth, or corners"),
            };
            let z = match n.end {
                MemberEnd::Start => n.length,
                MemberEnd::End => self.length - n.length,
            };
            // Its prism starts on a plane across the member clear of both ends.
            let beyond_start = z - (start.z0 - lowest(&s.outer, [-start.g[0], -start.g[1]]));
            let before_end = end.z0 + lowest(&s.outer, end.g) - z;
            if !(beyond_start > 1e-6 && before_end > 1e-6) {
                return fail("it reaches past the other end, or ends within an end cut");
            }
            out.push((cut, n.end, z));
        }
        Ok(out)
    }

    /// A rolled member's section and turn, or None for a straight one.
    pub(crate) fn rolled(&self) -> Result<Option<(Section, Turn)>, SheetError> {
        let Some(rolled) = &self.rolled else {
            return Ok(None);
        };
        let invalid = |m: String| SheetError::Invalid(format!("{}: {m}", self.id));
        if !(self.length > 0.0) {
            return Err(invalid("the length must be positive".into()));
        }
        if self.start_cut.is_some()
            || self.end_cut.is_some()
            || !self.holes.is_empty()
            || !self.notches.is_empty()
        {
            return Err(SheetError::Unsupported(format!(
                "{}: a rolled member has square ends and no holes or notches yet",
                self.id
            )));
        }
        let s = section(&self.shape()?);
        let turn = Turn::new(rolled, self.length, &s).map_err(invalid)?;
        Ok(Some((s, turn)))
    }

    pub(crate) fn resolved(&self) -> Result<Model, SheetError> {
        let section = section(&self.shape()?);
        let invalid = |m: String| SheetError::Invalid(format!("{}: {m}", self.id));
        let ends = self.ends(&section).map_err(invalid)?;
        let notched = self.cutouts(&section, ends).map_err(invalid)?;
        let mut steps: Vec<(f64, MemberEnd)> = notched.iter().map(|&(_, e, z)| (z, e)).collect();
        steps.sort_by(|a, b| a.0.total_cmp(&b.0));
        steps.dedup_by(|a, b| (a.0 - b.0).abs() < 1e-9 && a.1 == b.1);
        if steps.windows(2).any(|w| (w[0].0 - w[1].0).abs() < 1e-6) {
            return Err(invalid(
                "notches at both ends begin at the same place".into(),
            ));
        }
        let mut planes = vec![ends[0]];
        planes.extend(steps.iter().map(|&(z, _)| EndPlane { z0: z, g: [0.0; 2] }));
        planes.push(ends[1]);
        let cuts: Vec<Cutout> = notched.iter().map(|&(c, ..)| c).collect();
        let carriers = Carriers {
            section: &section,
            cuts: &cuts,
        };
        let mut regions = Vec::new();
        for w in planes.windows(2) {
            let mid = (w[0].z0 + w[1].z0) / 2.0;
            let active: Vec<usize> = notched
                .iter()
                .enumerate()
                .filter(|(_, &(_, e, z))| match e {
                    MemberEnd::Start => mid < z,
                    MemberEnd::End => mid > z,
                })
                .map(|(n, _)| n)
                .collect();
            regions.push(
                carriers
                    .without(&active)
                    .map_err(|m| invalid(format!("notches: {m}")))?,
            );
        }
        let holes = resolve(
            &self.holes,
            &section,
            |p| [ends[0].z(p), ends[1].z(p)],
            [ends[0].g, ends[1].g],
        )
        .map_err(invalid)?;
        for h in &holes {
            clear_of_notches(h, &carriers, &planes, &regions).map_err(invalid)?;
        }
        let cut_at = notched.iter().map(|&(_, e, z)| (e, z)).collect();
        Ok(Model {
            section,
            cuts,
            cut_at,
            planes,
            regions,
            holes,
        })
    }
}

/// Whether a hole's walls are whole in every prism it reaches.
fn clear_of_notches(
    h: &Hole,
    carriers: &Carriers,
    planes: &[EndPlane],
    regions: &[Region],
) -> Result<(), String> {
    let (lo, hi) = h.extent();
    for c in [h.entry, h.exit] {
        let carrier = Carrier::Side(c.edge.0, c.edge.1);
        let band = [lo[0], hi[0]].map(|q| {
            let s = c.g[0] * q;
            let p = [
                c.at[0] + q * h.lateral[0] + s * h.d[0],
                c.at[1] + q * h.lateral[1] + s * h.d[1],
            ];
            carriers.param_of(carrier, p)
        });
        let (ua, ub) = (band[0].min(band[1]), band[0].max(band[1]));
        for (i, region) in regions.iter().enumerate() {
            let (z0, z1) = (planes[i].z(c.at), planes[i + 1].z(c.at));
            if z1 <= h.z + lo[1] || z0 >= h.z + hi[1] {
                continue;
            }
            let whole = region
                .iter()
                .flatten()
                .any(|p| p.carrier == carrier && p.u[0] <= ua + 1e-9 && p.u[1] >= ub - 1e-9);
            if !whole {
                return Err(format!("a hole at {:.1} along runs into a notch", h.z));
            }
        }
    }
    Ok(())
}

/// Volume, surface area and centre of mass in closed form (the sides'
/// area integrated along the outline), prism by prism.
pub fn exact_mass(spec: &MemberSpec) -> Result<Mass, SheetError> {
    if let Some((s, turn)) = spec.rolled()? {
        return Ok(crate::curved::mass(&s, &turn));
    }
    let model = spec.resolved()?;
    let (mut volume, mut first, mut area) = (0.0, [0.0; 3], 0.0);
    let areas: Vec<f64> = model
        .regions
        .iter()
        .map(|r| as_section(r).moments()[0])
        .collect();
    for (i, region) in model.regions.iter().enumerate() {
        let s = as_section(region);
        let (lower, upper) = (model.planes[i], model.planes[i + 1]);
        let [a, sx, sy, xx, yy, xy] = s.moments();
        // ∫ g · p dA and ∫ (g · p)² dA
        let lin = |g: P2| g[0] * sx + g[1] * sy;
        let quad = |g: P2| g[0] * g[0] * xx + 2.0 * g[0] * g[1] * xy + g[1] * g[1] * yy;
        let (h0, d) = (
            upper.z0 - lower.z0,
            [upper.g[0] - lower.g[0], upper.g[1] - lower.g[1]],
        );
        volume += h0 * a + lin(d);
        let squared = |p: EndPlane| p.z0 * p.z0 * a + 2.0 * p.z0 * lin(p.g) + quad(p.g);
        first[0] += h0 * sx + d[0] * xx + d[1] * xy;
        first[1] += h0 * sy + d[0] * xy + d[1] * yy;
        first[2] += (squared(upper) - squared(lower)) / 2.0;
        area += s
            .outer
            .iter()
            .chain(s.holes.iter().flatten())
            .map(|e| {
                gauss()
                    .iter()
                    .map(|&(t, w)| {
                        let (p, dp) = e.at(t);
                        w * (upper.z(p) - lower.z(p)) * dp[0].hypot(dp[1])
                    })
                    .sum::<f64>()
            })
            .sum::<f64>();
        if i > 0 {
            area += (areas[i] - areas[i - 1]).abs();
        }
    }
    let n = model.regions.len();
    let lean = |p: EndPlane| (1.0 + p.slope().powi(2)).sqrt();
    area += areas[0] * lean(model.planes[0]) + areas[n - 1] * lean(model.planes[n]);
    for h in &model.holes {
        let (v, m) = h.moments();
        volume -= v;
        for i in 0..3 {
            first[i] -= m[i];
        }
        area += h.area_change();
    }
    Ok(Mass {
        volume,
        area,
        center_of_mass: first.map(|m| m / volume),
    })
}

pub fn step(spec: &MemberSpec) -> Result<String, SheetError> {
    let (text, _report) = export_step_in(&solid(spec)?, "millimetre", "millimetre")?;
    Ok(text)
}

/// The member as one closed shell, built face by face.
pub fn solid(spec: &MemberSpec) -> Result<BrepEnvelope, SheetError> {
    if let Some((s, turn)) = spec.rolled()? {
        return crate::curved::solid(&spec.id, &s, &turn);
    }
    let model = spec.resolved()?;
    build(&spec.id, &model.stack(), &model.holes)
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
            holes: Vec::new(),
            notches: Vec::new(),
            rolled: None,
        }
    }

    fn angles(web: f64, flange: f64) -> Option<Cut> {
        Some(Cut::Angles(SawAngles { web, flange }))
    }

    /// The solid's meshed volume, area and centre against the closed form.
    fn assert_mass_agrees(spec: &MemberSpec) {
        let brep = solid(spec).unwrap_or_else(|e| panic!("{}: {e}", spec.id));
        let exact = exact_mass(spec).unwrap();
        // A chord at deflection d loses about 2/3 d per length of round:
        // keep that under 1e-4 of the section.
        let sec = section(&spec.shape().unwrap());
        let rounds: f64 = std::iter::once(&sec.outer)
            .chain(&sec.holes)
            .flatten()
            .filter(|e| e.arc.is_some())
            .map(|e| e.length())
            .sum();
        let area = sec.props().area;
        let deflection = (0.75e-4 * area / rounds.max(1e-9)).clamp(1e-4, 1e-2);
        // A rolled member's rounds sweep far: no finer than 1e-3, and the
        // centre moves with the chords along the sweep by up to a few.
        let (deflection, swept) = if spec.rolled.is_some() {
            (deflection.max(1e-3), 8.0)
        } else {
            (deflection, 1.5)
        };
        let tol = 1e-4f64.max(deflection * rounds / area);
        let meshed = mass(&brep, deflection).unwrap_or_else(|e| panic!("{}: {e}", spec.id));
        let rel = |a: f64, b: f64| (a - b).abs() / b;
        let id = &spec.id;
        assert!(
            rel(meshed.volume, exact.volume) < tol,
            "{id}: volume {} vs {}",
            meshed.volume,
            exact.volume
        );
        assert!(
            rel(meshed.area, exact.area) < tol,
            "{id}: area {} vs {}",
            meshed.area,
            exact.area
        );
        // A rolled member's centre lies far from where the mesh loses its
        // bit of volume: allow that loss times the distance.
        let far = exact
            .center_of_mass
            .iter()
            .map(|c| c * c)
            .sum::<f64>()
            .sqrt();
        let off = if spec.rolled.is_some() {
            2.0 * tol * far
        } else {
            0.0
        };
        for k in 0..3 {
            let (m, e) = (meshed.center_of_mass[k], exact.center_of_mass[k]);
            assert!(
                (m - e).abs() < 1e-3f64.max(swept * deflection).max(off),
                "{id}: centre {k}: {m} vs {e}"
            );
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
        let [_, end] = spec.ends(&section(&spec.shape().unwrap())).unwrap();
        assert!(end.z([0.0, 100.0]) > 1000.0 && end.z([50.0, 0.0]) == 1000.0);
        spec.start_cut = angles(0.0, 10.0);
        let [start, _] = spec.ends(&section(&spec.shape().unwrap())).unwrap();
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

    fn hole(on: &str, at: [f64; 2], diameter: f64) -> HoleSpec {
        serde_json::from_value(serde_json::json!({ "on": on, "at": at, "diameter": diameter }))
            .unwrap()
    }

    #[test]
    fn a_hole_through_a_flat_bar_takes_its_cylinder() {
        let mut spec = member("FL100x10", 500.0);
        spec.holes = vec![hole("top", [250.0, 0.0], 20.0)];
        let m = exact_mass(&spec).unwrap();
        assert!((m.volume - (100.0 * 10.0 * 500.0 - PI * 100.0 * 10.0)).abs() < 1e-6);
        assert_mass_agrees(&spec);
    }

    #[test]
    fn bolt_holes_in_the_web_and_both_flanges() {
        let mut spec = member("IPE 200", 1000.0);
        let group: HoleSpec = serde_json::from_str(
            r#"{ "on": "web", "at": [60, -40], "diameter": 22, "pitch": [70, 80], "count": [2, 2] }"#,
        )
        .unwrap();
        spec.holes = vec![
            group,
            hole("top_flange", [500.0, 30.0], 18.0),
            hole("top_flange", [500.0, -30.0], 18.0),
            hole("bottom_flange", [900.0, 30.0], 18.0),
        ];
        assert_mass_agrees(&spec);
        let text = step(&spec).unwrap();
        // Four fillets, and each of the seven holes as two half cylinders.
        assert_eq!(text.matches("CYLINDRICAL_SURFACE").count(), 4 + 14);
        assert!(!text.contains("B_SPLINE"));
        // Drilled from the other side, the same holes.
        let mut right = spec.clone();
        right.holes[0] = serde_json::from_str(
            r#"{ "on": "right", "at": [60, -40], "diameter": 22, "pitch": [70, 80], "count": [2, 2] }"#,
        )
        .unwrap();
        let (a, b) = (exact_mass(&spec).unwrap(), exact_mass(&right).unwrap());
        assert!((a.volume - b.volume).abs() < 1e-6 * a.volume);
    }

    #[test]
    fn a_hole_through_a_sloped_flange_leaves_an_ellipse() {
        let mut spec = member("IPN 200", 600.0);
        spec.holes = vec![hole("top_flange", [300.0, 25.0], 13.0)];
        assert_mass_agrees(&spec);
        let text = step(&spec).unwrap();
        assert_eq!(text.matches("ELLIPSE(").count(), 2);
        assert!(!text.contains("B_SPLINE"));
    }

    #[test]
    fn holes_in_a_box_section_and_next_to_cut_ends() {
        let mut spec = member("SHS 100x100x5", 800.0);
        spec.start_cut = angles(0.0, 30.0);
        spec.end_cut = angles(45.0, 0.0);
        spec.holes = vec![
            hole("top", [400.0, 0.0], 30.0),
            hole("right", [200.0, 10.0], 17.0),
        ];
        assert_mass_agrees(&spec);
    }

    #[test]
    fn holes_that_meet_a_round_leave_their_wall_or_overlap_are_refused() {
        let refused = |holes: Vec<HoleSpec>, why: &str| {
            let mut spec = member("IPE 200", 1000.0);
            spec.holes = holes;
            match solid(&spec) {
                Err(SheetError::Invalid(m)) => assert!(m.contains(why), "{m}"),
                other => panic!("{why}: {other:?}"),
            }
        };
        refused(vec![hole("web", [500.0, 85.0], 22.0)], "a round");
        // Out through the root fillet; partly over it; past the flange's tip.
        refused(vec![hole("top_flange", [500.0, 10.0], 18.0)], "a round");
        refused(
            vec![hole("top_flange", [500.0, 20.0], 18.0)],
            "runs off its wall",
        );
        refused(
            vec![hole("top_flange", [500.0, 45.0], 18.0)],
            "runs off its wall",
        );
        refused(vec![hole("web", [5.0, 0.0], 22.0)], "runs past an end");
        refused(
            vec![
                hole("web", [500.0, 0.0], 22.0),
                hole("web", [515.0, 0.0], 22.0),
            ],
            "overlap",
        );
        refused(vec![hole("web", [500.0, 0.0], 0.0)], "diameter");
        let mut tube = member("CHS 139.7x4", 1000.0);
        tube.holes = vec![hole("top", [500.0, 0.0], 18.0)];
        assert!(matches!(solid(&tube), Err(SheetError::Invalid(m)) if m.contains("a round")));
    }

    fn slot(on: &str, at: [f64; 2], diameter: f64, slot: [f64; 2]) -> HoleSpec {
        let json = serde_json::json!({ "on": on, "at": at, "diameter": diameter, "slot": slot });
        serde_json::from_value(json).unwrap()
    }

    #[test]
    fn a_slot_through_a_flat_bar_takes_its_obround() {
        let mut spec = member("FL100x10", 500.0);
        spec.holes = vec![slot("top", [250.0, 10.0], 18.0, [40.0, 0.0])];
        let m = exact_mass(&spec).unwrap();
        let obround = PI * 81.0 + 18.0 * 40.0;
        assert!((m.volume - (100.0 * 10.0 * 500.0 - obround * 10.0)).abs() < 1e-6);
        assert_mass_agrees(&spec);
        let text = step(&spec).unwrap();
        assert_eq!(text.matches("CYLINDRICAL_SURFACE").count(), 2);
    }

    #[test]
    fn slots_along_across_and_aslant_in_an_i_section() {
        let mut spec = member("IPN 200", 1000.0);
        spec.start_cut = angles(20.0, 0.0);
        spec.holes = vec![
            slot("web", [300.0, 0.0], 17.0, [0.0, 40.0]),
            slot("top_flange", [500.0, 28.0], 11.0, [30.0, 0.0]),
            slot("bottom_flange", [700.0, -28.0], 11.0, [20.0, 3.0]),
        ];
        assert_mass_agrees(&spec);
        let mut past = member("IPE 200", 1000.0);
        past.holes = vec![slot("web", [30.0, 0.0], 22.0, [50.0, 0.0])];
        assert!(matches!(solid(&past), Err(SheetError::Invalid(m)) if m.contains("past an end")));
        past.holes = vec![slot("web", [500.0, 0.0], 22.0, [0.0, 150.0])];
        assert!(
            matches!(solid(&past), Err(SheetError::Invalid(m)) if m.contains("runs off its wall"))
        );
    }

    fn notch(json: serde_json::Value) -> NotchSpec {
        serde_json::from_value(json).unwrap()
    }

    #[test]
    fn a_cope_into_the_web_takes_the_section_above_it() {
        let mut spec = member("IPE 200", 1000.0);
        spec.notches = vec![notch(
            serde_json::json!({ "end": "end", "length": 120, "from": "top", "depth": 30 }),
        )];
        assert_mass_agrees(&spec);
        // Above y = 70: the flange, the fillets and the web up to the flange.
        let above = 100.0 * 8.5 + 2.0 * 144.0 * (1.0 - PI / 4.0) + 5.6 * (91.5 - 70.0);
        let full = exact_mass(&member("IPE 200", 1000.0)).unwrap().volume;
        let coped = exact_mass(&spec).unwrap().volume;
        assert!((full - coped - 120.0 * above).abs() < 1e-6 * full);
        assert!(!step(&spec).unwrap().contains("B_SPLINE"));
    }

    #[test]
    fn copes_top_and_bottom_with_bolts_in_the_coped_web() {
        let mut spec = member("IPE 300", 2000.0);
        spec.notches = vec![
            notch(serde_json::json!({ "end": "end", "length": 100, "from": "top", "depth": 40 })),
            notch(
                serde_json::json!({ "end": "end", "length": 100, "from": "bottom", "depth": 40 }),
            ),
            notch(serde_json::json!({ "end": "start", "length": 80, "from": "top", "depth": 35 })),
        ];
        spec.holes = vec![serde_json::from_value(serde_json::json!({
            "on": "web", "at": [1950, -70], "diameter": 22, "pitch": [0, 70], "count": [1, 3]
        }))
        .unwrap()];
        assert_mass_agrees(&spec);
        // A bolt reaching up into the cope is refused.
        spec.holes = vec![hole("web", [1950.0, 100.0], 22.0)];
        assert!(matches!(solid(&spec), Err(SheetError::Invalid(m)) if m.contains("notch")));
    }

    #[test]
    fn a_flange_notch_next_to_an_angled_end() {
        let mut spec = member("HEA 200", 1500.0);
        spec.start_cut = angles(10.0, 0.0);
        spec.end_cut = angles(0.0, -15.0);
        spec.notches = vec![
            notch(
                serde_json::json!({ "end": "start", "length": 150, "corners": [[30, 60], [200, 200]] }),
            ),
            notch(
                serde_json::json!({ "end": "end", "length": 200, "corners": [[-200, -200], [-40, -70]] }),
            ),
        ];
        assert_mass_agrees(&spec);
    }

    #[test]
    fn a_notch_opens_a_box_section() {
        let mut spec = member("SHS 100x100x5", 800.0);
        spec.notches = vec![notch(
            serde_json::json!({ "end": "end", "length": 60, "corners": [[0, 0], [100, 100]] }),
        )];
        assert_mass_agrees(&spec);
        let quarter = exact_mass(&member("SHS 100x100x5", 800.0)).unwrap().volume / 800.0 / 4.0;
        let lost = exact_mass(&member("SHS 100x100x5", 800.0)).unwrap().volume
            - exact_mass(&spec).unwrap().volume;
        assert!((lost - 60.0 * quarter).abs() < 1e-6 * lost);
    }

    #[test]
    fn a_cope_along_the_flange_underside() {
        // The rectangle's side lies on the underside: the flange goes, the
        // fillets stay.
        let mut spec = member("IPE 200", 600.0);
        spec.notches = vec![notch(
            serde_json::json!({ "end": "start", "length": 90, "from": "top", "depth": 8.5 }),
        )];
        assert_mass_agrees(&spec);
        let full = exact_mass(&member("IPE 200", 600.0)).unwrap().volume;
        assert!((full - exact_mass(&spec).unwrap().volume - 90.0 * 850.0).abs() < 1e-6 * full);
    }

    #[test]
    fn notches_that_split_the_member_or_meet_are_refused() {
        let refused = |notches: Vec<serde_json::Value>, why: &str| {
            let mut spec = member("IPE 200", 1000.0);
            spec.notches = notches.into_iter().map(notch).collect();
            match solid(&spec) {
                Err(SheetError::Invalid(m)) => assert!(m.contains(why), "{m}"),
                other => panic!("{why}: {other:?}"),
            }
        };
        refused(
            vec![
                serde_json::json!({ "end": "end", "length": 100, "corners": [[-10, -60], [10, 60]] }),
            ],
            "in two",
        );
        refused(
            vec![serde_json::json!({ "end": "end", "length": 1000, "from": "top", "depth": 30 })],
            "reaches past",
        );
        refused(
            vec![
                serde_json::json!({ "end": "start", "length": 500, "from": "top", "depth": 30 }),
                serde_json::json!({ "end": "end", "length": 500, "from": "bottom", "depth": 30 }),
            ],
            "same place",
        );
        refused(
            vec![serde_json::json!({ "end": "end", "length": 100, "from": "top" })],
            "depth",
        );
        refused(
            vec![serde_json::json!({ "end": "end", "length": 100, "from": "top", "depth": 300 })],
            "whole section",
        );
    }

    fn rolled(profile: &str, length: f64, radius: f64, centre: &str) -> MemberSpec {
        let mut spec = member(profile, length);
        spec.rolled = Some(
            serde_json::from_value(serde_json::json!({ "radius": radius, "centre": centre }))
                .unwrap(),
        );
        spec
    }

    #[test]
    fn a_profile_of_every_category_rolled_about_either_axis() {
        let mut seen = std::collections::BTreeSet::new();
        for p in catalog().iter().filter(|p| seen.insert(p.category.clone())) {
            assert_mass_agrees(&rolled(&p.id, 2000.0, 3000.0, "-y"));
            assert_mass_agrees(&rolled(&p.id, 1500.0, 2500.0, "+x"));
        }
        assert_eq!(seen.len(), 16);
    }

    #[test]
    fn a_rolled_flat_bar_is_a_ring_sector() {
        // A 100 x 10 bar rolled on edge round a 1000 radius through its
        // middle: a ring from 950 to 1050, its centroid at 2/3 (r2³-r1³)/(r2²-r1²) sin(θ/2)/(θ/2).
        let spec = rolled("FL100x10", 1000.0 * PI / 2.0, 1000.0, "-x");
        let m = exact_mass(&spec).unwrap();
        let (r1, r2, th) = (950.0f64, 1050.0f64, PI / 2.0);
        assert!((m.volume - 10.0 * th / 2.0 * (r2 * r2 - r1 * r1)).abs() < 1e-6 * m.volume);
        let rc = 2.0 / 3.0 * (r2.powi(3) - r1.powi(3)) / (r2 * r2 - r1 * r1);
        // From the centre of turning, along the bisector of the quarter.
        let c = [-1000.0, 0.0];
        let d = ((m.center_of_mass[0] - c[0]).powi(2) + m.center_of_mass[2].powi(2)).sqrt();
        assert!(
            (d - rc * (th / 2.0).sin() / (th / 2.0)).abs() < 1e-9 * rc,
            "{d}"
        );
        assert_mass_agrees(&spec);
        let text = step(&spec).unwrap();
        assert!(!text.contains("B_SPLINE"));
    }

    #[test]
    fn rolled_members_are_refused_too_tight_or_cut() {
        let tight = rolled("IPE 200", 1000.0, 90.0, "-y");
        assert!(
            matches!(solid(&tight), Err(SheetError::Invalid(m)) if m.contains("inside the section"))
        );
        let mut cut = rolled("IPE 200", 1000.0, 5000.0, "-y");
        cut.holes = vec![hole("web", [500.0, 0.0], 22.0)];
        assert!(matches!(solid(&cut), Err(SheetError::Unsupported(_))));
        let full = rolled("IPE 200", 40000.0, 5000.0, "-y");
        assert!(matches!(solid(&full), Err(SheetError::Invalid(m)) if m.contains("full circle")));
    }
}
