//! Named planes, lines and points that instances are placed by.
//!
//! Every plane is a frame: an origin, an x and y axis in the plane and its
//! normal z. `XY`, `XZ` and `YZ` are built in, their normals along +Z, +Y and
//! +X (x, y, normal cyclic: XZ's x is +Z, YZ's x is +Y). A line `P/Q` is
//! where planes P and Q meet, running along `normal P x normal Q`. A point
//! `P/Q/R` is where three planes meet.

use gusset_sheet::SheetError;
use opengeometry::brep::Frame3;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

pub type V3 = [f64; 3];

/// A position: coordinates in mm, or a point's name (`"A/1/floor"`).
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(untagged)]
pub enum Point {
    At(V3),
    Named(String),
}

/// A named plane, made in one of three ways (exactly one given). Planes may
/// only use planes listed before them.
#[derive(Clone, Debug, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PlaneSpec {
    /// Not `XY`, `XZ` or `YZ`, and without `/`.
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub offset: Option<Offset>,
    /// Through three points: the origin at the first, x towards the second,
    /// y on the side of the third.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub through: Option<[Point; 3]>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rotate: Option<Rotate>,
}

/// A structural grid: named lines across X and Y and levels along Z, each at
/// its coordinate (mm). Each is a plane offset from `YZ`, `XZ` or `XY`, made
/// before the listed planes.
#[derive(Clone, Debug, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Grid {
    /// Planes square to X (offsets of `YZ`), e.g. `{ "A": 0, "B": 4000 }`.
    #[serde(default)]
    pub x: BTreeMap<String, f64>,
    /// Planes square to Y (offsets of `XZ`).
    #[serde(default)]
    pub y: BTreeMap<String, f64>,
    /// Levels (offsets of `XY`).
    #[serde(default)]
    pub z: BTreeMap<String, f64>,
}

impl Grid {
    /// Each grid name with its coordinate, for expressions.
    pub fn values(&self) -> BTreeMap<String, f64> {
        [&self.x, &self.y, &self.z]
            .into_iter()
            .flat_map(|lines| lines.iter().map(|(k, &v)| (k.clone(), v)))
            .collect()
    }

    /// The grid as offset planes.
    pub fn planes(&self) -> Vec<PlaneSpec> {
        [("YZ", &self.x), ("XZ", &self.y), ("XY", &self.z)]
            .into_iter()
            .flat_map(|(from, lines)| {
                lines.iter().map(move |(name, &by)| PlaneSpec {
                    name: name.clone(),
                    offset: Some(Offset {
                        from: from.into(),
                        by,
                    }),
                    through: None,
                    rotate: None,
                })
            })
            .collect()
    }
}

/// A parallel plane `by` mm along the normal of `from`, its axes the same.
#[derive(Clone, Debug, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Offset {
    pub from: String,
    pub by: f64,
}

/// Plane `from` turned `angle` degrees about a line lying in it
/// (right-handed about the line's direction), axes and origin with it.
#[derive(Clone, Debug, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Rotate {
    pub from: String,
    /// A line `P/Q`.
    pub about: String,
    pub angle: f64,
}

pub(crate) fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub(crate) fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn add_scaled(a: V3, b: V3, s: f64) -> V3 {
    [a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]]
}

fn length(a: V3) -> f64 {
    dot(a, a).sqrt()
}

fn invalid(message: String) -> SheetError {
    SheetError::Invalid(message)
}

const BUILT_IN: [(&str, V3, V3); 3] = [
    ("XY", [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
    ("XZ", [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]),
    ("YZ", [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
];

/// Rodrigues: `v` turned `angle` radians about the unit axis `k`.
fn turned(v: V3, k: V3, angle: f64) -> V3 {
    let (s, c) = angle.sin_cos();
    let kxv = cross(k, v);
    let along = dot(k, v) * (1.0 - c);
    std::array::from_fn(|i| v[i] * c + kxv[i] * s + k[i] * along)
}

/// The resolved planes of an assembly, built in ones included.
#[derive(Clone, Debug)]
pub struct Planes {
    frames: BTreeMap<String, Frame3>,
}

impl Planes {
    pub fn new(specs: &[PlaneSpec]) -> Result<Self, SheetError> {
        let mut planes = Self {
            frames: BTreeMap::new(),
        };
        for (name, x, z) in BUILT_IN {
            planes
                .frames
                .insert(name.into(), Frame3::from_axis([0.0; 3], z, x)?);
        }
        for spec in specs {
            if spec.name.contains('/') || planes.frames.contains_key(&spec.name) {
                return Err(invalid(format!(
                    "plane `{}`: a name must be new and without `/`",
                    spec.name
                )));
            }
            let frame = planes.make(spec)?;
            planes.frames.insert(spec.name.clone(), frame);
        }
        Ok(planes)
    }

    fn make(&self, spec: &PlaneSpec) -> Result<Frame3, SheetError> {
        let name = &spec.name;
        match (&spec.offset, &spec.through, &spec.rotate) {
            (Some(o), None, None) => {
                let f = self.plane(&o.from)?;
                Ok(Frame3::from_axis(
                    add_scaled(f.origin, f.z, o.by),
                    f.z,
                    f.x,
                )?)
            }
            (None, Some(points), None) => {
                let [a, b, c] = [0, 1, 2].map(|i| self.point(&points[i]));
                let (a, b, c) = (a?, b?, c?);
                let x = sub(b, a);
                let z = cross(x, sub(c, a));
                if length(z) <= 1e-9 * length(x) * length(sub(c, a)) {
                    return Err(invalid(format!(
                        "plane `{name}`: its three points are in line"
                    )));
                }
                Ok(Frame3::from_axis(a, z, x)?)
            }
            (None, None, Some(r)) => {
                let f = self.plane(&r.from)?;
                let (p, k) = self.line(&r.about)?;
                let off = dot(sub(p, f.origin), f.z);
                if dot(k, f.z).abs() > 1e-12 || off.abs() > 1e-9 * (1.0 + length(p)) {
                    return Err(invalid(format!(
                        "plane `{name}`: line `{}` doesn't lie in plane `{}`",
                        r.about, r.from
                    )));
                }
                let a = r.angle.to_radians();
                let origin = add_scaled(p, turned(sub(f.origin, p), k, a), 1.0);
                Ok(Frame3::from_axis(
                    origin,
                    turned(f.z, k, a),
                    turned(f.x, k, a),
                )?)
            }
            _ => Err(invalid(format!(
                "plane `{name}`: give exactly one of offset, through and rotate"
            ))),
        }
    }

    pub fn plane(&self, name: &str) -> Result<&Frame3, SheetError> {
        self.frames
            .get(name)
            .ok_or_else(|| invalid(format!("no plane `{name}` (yet)")))
    }

    /// A line `P/Q`: a point on it (nearest the world origin) and its
    /// direction, `normal P x normal Q`.
    pub fn line(&self, name: &str) -> Result<(V3, V3), SheetError> {
        let names: Vec<&str> = name.split('/').collect();
        let [p, q] = names[..] else {
            return Err(invalid(format!("`{name}` is not a line `P/Q`")));
        };
        let (p, q) = (self.plane(p)?, self.plane(q)?);
        let d = cross(p.z, q.z);
        if length(d) <= 1e-12 {
            return Err(invalid(format!("line `{name}`: its planes are parallel")));
        }
        let d = d.map(|v| v / length(d));
        let rhs = [dot(p.z, p.origin), dot(q.z, q.origin), 0.0];
        Ok((solve([p.z, q.z, d], rhs).unwrap(), d))
    }

    pub fn point(&self, point: &Point) -> Result<V3, SheetError> {
        let name = match point {
            Point::At(v) => return Ok(*v),
            Point::Named(name) => name,
        };
        let names: Vec<&str> = name.split('/').collect();
        let [p, q, r] = names[..] else {
            return Err(invalid(format!("`{name}` is not a point `P/Q/R`")));
        };
        let planes = [self.plane(p)?, self.plane(q)?, self.plane(r)?];
        let normals = planes.map(|f| f.z);
        let rhs = planes.map(|f| dot(f.z, f.origin));
        solve(normals, rhs).ok_or_else(|| {
            invalid(format!(
                "point `{name}`: its planes don't meet in one point"
            ))
        })
    }
}

/// Rows `n` times p = `rhs`, by Cramer's rule; None when the rows are (near)
/// dependent.
fn solve(n: [V3; 3], rhs: V3) -> Option<V3> {
    let det = dot(n[0], cross(n[1], n[2]));
    if det.abs() <= 1e-12 {
        return None;
    }
    let p = add_scaled(
        add_scaled(
            cross(n[1], n[2]).map(|v| v * rhs[0]),
            cross(n[2], n[0]),
            rhs[1],
        ),
        cross(n[0], n[1]),
        rhs[2],
    );
    Some(p.map(|v| v / det))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn spec(json: &str) -> Vec<PlaneSpec> {
        serde_json::from_str(json).unwrap()
    }

    fn near(a: V3, b: V3) -> bool {
        length(sub(a, b)) < 1e-12
    }

    #[test]
    fn built_in_planes_have_their_normals_along_the_missing_axis() {
        let planes = Planes::new(&[]).unwrap();
        assert_eq!(planes.plane("XY").unwrap().z, [0.0, 0.0, 1.0]);
        assert_eq!(planes.plane("XZ").unwrap().z, [0.0, 1.0, 0.0]);
        assert_eq!(planes.plane("YZ").unwrap().z, [1.0, 0.0, 0.0]);
    }

    #[test]
    fn offset_planes_meet_in_the_grid_point() {
        let planes = Planes::new(&spec(
            r#"[{ "name": "A", "offset": { "from": "YZ", "by": 4000 } },
                { "name": "1", "offset": { "from": "XZ", "by": -500 } },
                { "name": "deck", "offset": { "from": "XY", "by": 3000 } }]"#,
        ))
        .unwrap();
        let p = planes.point(&Point::Named("A/1/deck".into())).unwrap();
        assert_eq!(p, [4000.0, -500.0, 3000.0]);
        let (on, along) = planes.line("A/deck").unwrap();
        assert_eq!(along, [0.0, -1.0, 0.0]);
        assert_eq!((on[0], on[2]), (4000.0, 3000.0));
    }

    #[test]
    fn a_plane_through_three_points_takes_x_to_the_second_and_y_to_the_third() {
        let planes = Planes::new(&spec(
            r#"[{ "name": "roof", "through": [[0, 0, 3000], [4000, 0, 3000], [0, 3000, 7000]] }]"#,
        ))
        .unwrap();
        let roof = planes.plane("roof").unwrap();
        assert!(near(roof.x, [1.0, 0.0, 0.0]));
        assert!(near(roof.y, [0.0, 0.6, 0.8]));
        assert!(near(roof.z, [0.0, -0.8, 0.6]));
    }

    #[test]
    fn a_plane_turned_about_a_line_in_it() {
        let planes = Planes::new(&spec(
            r#"[{ "name": "A", "offset": { "from": "YZ", "by": 100 } },
                { "name": "brace", "rotate": { "from": "A", "about": "A/XY", "angle": 90 } }]"#,
        ))
        .unwrap();
        // A/XY runs along +X x +Z = -Y; turning A's normal +X a quarter
        // right-handed about -Y gives +Z: brace is the floor, through x = 100.
        let brace = planes.plane("brace").unwrap();
        assert!(near(brace.z, [0.0, 0.0, 1.0]));
        assert!(near(brace.x, [0.0, 1.0, 0.0]));
        assert!(brace.origin[2].abs() < 1e-12 && (brace.origin[0] - 100.0).abs() < 1e-12);
    }

    #[test]
    fn refuses_bad_planes() {
        let err = |json: &str| match Planes::new(&spec(json)) {
            Err(SheetError::Invalid(m)) => m,
            other => panic!("{other:?}"),
        };
        assert!(err(r#"[{ "name": "XY", "offset": { "from": "XY", "by": 1 } }]"#).contains("new"));
        assert!(err(r#"[{ "name": "a/b", "offset": { "from": "XY", "by": 1 } }]"#).contains("new"));
        assert!(err(r#"[{ "name": "p", "offset": { "from": "q", "by": 1 } }]"#).contains("`q`"));
        assert!(err(r#"[{ "name": "p" }]"#).contains("exactly one"));
        assert!(
            err(r#"[{ "name": "p", "through": [[0,0,0],[1,0,0],[2,0,0]] }]"#).contains("in line")
        );
        assert!(err(
            r#"[{ "name": "p", "rotate": { "from": "XY", "about": "YZ/XZ", "angle": 9 } }]"#
        )
        .contains("doesn't lie"));
        assert!(err(
            r#"[{ "name": "p", "rotate": { "from": "XY", "about": "XY/XY", "angle": 9 } }]"#
        )
        .contains("parallel"));
        let planes = Planes::new(&[]).unwrap();
        assert!(planes.point(&Point::Named("XY/XY/YZ".into())).is_err());
        assert!(planes.point(&Point::Named("XY/YZ".into())).is_err());
    }
}
