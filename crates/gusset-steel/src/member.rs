//! A member: a profile run along a length, as an exact solid.
//!
//! The member's own frame: the section in x (across) and y (up), centred on
//! its bounding box, and z along the member from 0 at its start to its
//! length at its end.

use crate::catalog::{profile, Shape};
use crate::section::{section, Edge, Section};
use gusset_sheet::fold::{accuracy, Mass};
use gusset_sheet::SheetError;
use opengeometry::brep::{
    boundary, plane_boundary, uv_line, BrepEnvelope, Builder, CurveGeometry, Frame3, Orientation,
    SurfaceGeometry, Use,
};
use opengeometry::exchange::export_step_in;
use opengeometry::math::Interval;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

/// A member as written in `member.json`.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MemberSpec {
    pub id: String,
    pub profile: ProfileRef,
    /// mm, along the member.
    pub length: f64,
}

/// A catalog profile by name (`"IPE 200"`), or a shape of its own.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(untagged)]
pub enum ProfileRef {
    Name(String),
    Shape(Shape),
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

    fn section(&self) -> Result<Section, SheetError> {
        if !(self.length > 0.0) {
            return Err(SheetError::Invalid(format!(
                "{}: the length must be positive",
                self.id
            )));
        }
        Ok(section(&self.shape()?))
    }
}

/// Volume, surface area and centre of mass in closed form.
pub fn exact_mass(spec: &MemberSpec) -> Result<Mass, SheetError> {
    let s = spec.section()?;
    let p = s.props();
    let rim: f64 = s.holes.iter().flatten().map(Edge::length).sum::<f64>() + p.perimeter;
    Ok(Mass {
        volume: p.area * spec.length,
        area: 2.0 * p.area + rim * spec.length,
        center_of_mass: [p.centroid[0], p.centroid[1], spec.length / 2.0],
    })
}

pub fn step(spec: &MemberSpec) -> Result<String, SheetError> {
    let (text, _report) = export_step_in(&solid(spec)?, "millimetre", "millimetre")?;
    Ok(text)
}

/// The member as one closed shell: a side face per outline edge (a plane
/// for a line, a cylinder for an arc) and a plane at each end.
pub fn solid(spec: &MemberSpec) -> Result<BrepEnvelope, SheetError> {
    let s = spec.section()?;
    let l = spec.length;
    let mut b = Builder::new(spec.id.clone(), accuracy())?;
    let loops: Vec<&Vec<Edge>> = std::iter::once(&s.outer).chain(&s.holes).collect();
    // Per loop: its vertices at both ends, the edge along the member at each
    // vertex, and each outline edge at both ends.
    let mut ends: Vec<[Vec<Use>; 2]> = Vec::new();
    for (k, edges) in loops.iter().enumerate() {
        let n = edges.len();
        let v: Vec<[u32; 2]> = edges
            .iter()
            .map(|e| [0.0, l].map(|z| b.vertex([e.from[0], e.from[1], z])))
            .collect();
        let along: Vec<u32> = edges
            .iter()
            .map(|e| {
                let line = CurveGeometry::Line {
                    origin: [e.from[0], e.from[1], 0.0],
                    direction: [0.0, 0.0, 1.0],
                };
                Ok(b.edge(line, span(0.0, l)?, false))
            })
            .collect::<Result<_, SheetError>>()?;
        let mut rims: [Vec<(u32, u32, u32, Orientation)>; 2] = [Vec::new(), Vec::new()];
        for (j, e) in edges.iter().enumerate() {
            let next = (j + 1) % n;
            let (from, to) = (v[j], v[next]);
            let key = format!("side.{k}.{j}");
            match (e.arc, e.radius(), e.angles()) {
                (Some(arc), Some(r), Some((start, sweep))) => {
                    let (lo, hi) = (start.min(start + sweep), start.max(start + sweep));
                    let frame = |z: f64| Frame3 {
                        origin: [arc.center[0], arc.center[1], z],
                        x: [1.0, 0.0, 0.0],
                        y: [0.0, 1.0, 0.0],
                        z: [0.0, 0.0, 1.0],
                    };
                    let sense = if sweep > 0.0 {
                        Orientation::Forward
                    } else {
                        Orientation::Reverse
                    };
                    let mut rim = [0; 2];
                    for end in 0..2 {
                        let circle = CurveGeometry::Circle {
                            frame: frame([0.0, l][end]),
                            radius: r,
                        };
                        rim[end] = b.edge(circle, span(lo, hi)?, false);
                        rims[end].push((rim[end], from[end], to[end], sense));
                    }
                    let uses = vec![
                        boundary(
                            rim[0],
                            from[0],
                            to[0],
                            sense,
                            uv_line([0.0, 0.0], [1.0, 0.0]),
                        ),
                        boundary(
                            along[next],
                            to[0],
                            to[1],
                            Orientation::Forward,
                            uv_line([start + sweep, 0.0], [0.0, 1.0]),
                        ),
                        boundary(
                            rim[1],
                            to[1],
                            from[1],
                            flip(sense),
                            uv_line([0.0, l], [1.0, 0.0]),
                        ),
                        boundary(
                            along[j],
                            from[1],
                            from[0],
                            Orientation::Reverse,
                            uv_line([start, 0.0], [0.0, 1.0]),
                        ),
                    ];
                    let face = b.face(
                        &key,
                        SurfaceGeometry::Cylinder {
                            frame: frame(0.0),
                            radius: r,
                        },
                        [[lo, hi], [0.0, l]],
                        uses,
                    )?;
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
                        let line = CurveGeometry::Line {
                            origin: [e.from[0], e.from[1], [0.0, l][end]],
                            direction: x,
                        };
                        rim[end] = b.edge(line, span(0.0, len)?, false);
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
                        [[0.0, len], [0.0, l]],
                        uses,
                    )?;
                }
            }
        }
        // The end faces: the start seen from below, so its loops run backwards.
        let (start, end) = (end_frame(0.0, -1.0), end_frame(l, 1.0));
        let start_uses = rims[0]
            .iter()
            .rev()
            .map(|&(e, from, to, sense)| plane_boundary(&b, start, e, to, from, flip(sense)))
            .collect::<Result<_, _>>()?;
        let end_uses = rims[1]
            .iter()
            .map(|&(e, from, to, sense)| plane_boundary(&b, end, e, from, to, sense))
            .collect::<Result<_, _>>()?;
        ends.push([start_uses, end_uses]);
    }
    // Enough to hold the section: the farthest any edge reaches from its middle.
    let reach = s
        .outer
        .iter()
        .map(|e| e.from[0].hypot(e.from[1]) + e.radius().unwrap_or(0.0))
        .fold(0.0, f64::max);
    let bounds = [[-2.0 * reach, 2.0 * reach]; 2];
    let mut ends = ends.into_iter();
    let [start_outer, end_outer] = ends.next().expect("an outer loop");
    let (start_holes, end_holes): (Vec<_>, Vec<_>) = ends.map(|[s, e]| (s, e)).unzip();
    b.face_with_holes(
        "start",
        SurfaceGeometry::Plane {
            frame: end_frame(0.0, -1.0),
        },
        bounds,
        start_outer,
        start_holes,
    )?;
    b.face_with_holes(
        "end",
        SurfaceGeometry::Plane {
            frame: end_frame(l, 1.0),
        },
        bounds,
        end_outer,
        end_holes,
    )?;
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

/// The plane at `z`, its normal along z by `sign`.
fn end_frame(z: f64, sign: f64) -> Frame3 {
    Frame3 {
        origin: [0.0, 0.0, z],
        x: [1.0, 0.0, 0.0],
        y: [0.0, sign, 0.0],
        z: [0.0, 0.0, sign],
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::catalog::catalog;
    use gusset_sheet::fold::mass;

    fn member(profile: &str, length: f64) -> MemberSpec {
        MemberSpec {
            id: profile.into(),
            profile: ProfileRef::Name(profile.into()),
            length,
        }
    }

    #[test]
    fn every_catalog_profile_builds_a_valid_solid_of_its_exact_mass() {
        for p in catalog() {
            let spec = member(&p.id, 1000.0);
            let brep = solid(&spec).unwrap_or_else(|e| panic!("{}: {e}", p.id));
            let exact = exact_mass(&spec).unwrap();
            // Fine enough that the chord error stays under 1e-4 on a 10 mm bar.
            let meshed = mass(&brep, 2e-4).unwrap();
            let rel = |a: f64, b: f64| (a - b).abs() / b;
            assert!(
                rel(meshed.volume, exact.volume) < 1e-4,
                "{}: volume {} vs {}",
                p.id,
                meshed.volume,
                exact.volume
            );
            assert!(
                rel(meshed.area, exact.area) < 1e-4,
                "{}: area {} vs {}",
                p.id,
                meshed.area,
                exact.area
            );
            for k in 0..3 {
                assert!(
                    (meshed.center_of_mass[k] - exact.center_of_mass[k]).abs() < 1e-3,
                    "{}: centre",
                    p.id
                );
            }
        }
    }

    #[test]
    fn a_member_exports_exact_planes_and_cylinders() {
        let text = step(&member("IPE 200", 6000.0)).unwrap();
        assert_eq!(text.matches("MANIFOLD_SOLID_BREP").count(), 1);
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
    fn a_member_reads_from_json_by_name_or_shape() {
        let by_name: MemberSpec =
            serde_json::from_str(r#"{ "id": "c", "profile": "HEA 200", "length": 3000 }"#).unwrap();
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
        // 53.83 cm², as published to its rounding.
        assert!((exact_mass(&by_name).unwrap().volume / 3000.0 - 5383.0).abs() < 0.5);
    }
}
