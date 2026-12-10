//! Shop output for a member: a DSTV NC1 file and a cut list row.
//!
//! NC1 (DSTV "Standard description for the numerical control of pieces in
//! steel construction"): an ST header (profile, length, saw angles), AK
//! outer contours per face and BO holes, in millimetres to two decimals, x
//! along the part from its first material. The faces: `v` the front (the
//! part seen across x, y up from the section's bottom), `o` the top and `u`
//! the bottom (seen down and up y, y across from the section's left). A
//! face's contour is the part's outline there: the end cuts where they meet
//! that face's extremes, and the copes and notches that reach it. Faces
//! combine by intersection, as in other NC1 writers.

use crate::build::EndPlane;
use crate::catalog::Shape;
use crate::member::{MemberEnd, MemberSpec};
use crate::prism::{Carriers, Cutout};
use crate::section::{lowest, Edge, Section, P2};
use gusset_sheet::SheetError;
use serde::Serialize;

/// Steel, kg/m³.
pub const STEEL_DENSITY: f64 = 7850.0;

/// What the NC1 header says beyond the geometry.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct NcHeader {
    pub order: String,
    pub drawing: String,
    pub phase: String,
    pub piece: String,
    pub grade: String,
    pub quantity: u32,
}

/// One row of a cut list.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct CutRow {
    pub id: String,
    pub profile: String,
    /// The stock length it is cut from: first to last material, mm.
    pub length: f64,
    /// Saw angles, degrees from square: [web start, web end, flange start,
    /// flange end].
    pub angles: [f64; 4],
    pub mass: f64,
    /// Its whole surface, m².
    pub surface: f64,
    pub holes: usize,
    pub notches: usize,
}

/// The section's box and the member's first material along its axis.
struct Frame {
    lo: P2,
    hi: P2,
    first: f64,
    last: f64,
}

fn frame(section: &Section, [start, end]: [EndPlane; 2]) -> Frame {
    let lo = [
        lowest(&section.outer, [1.0, 0.0]),
        lowest(&section.outer, [0.0, 1.0]),
    ];
    let hi = [
        -lowest(&section.outer, [-1.0, 0.0]),
        -lowest(&section.outer, [0.0, -1.0]),
    ];
    let corners = [
        [lo[0], lo[1]],
        [lo[0], hi[1]],
        [hi[0], lo[1]],
        [hi[0], hi[1]],
    ];
    let first = corners
        .iter()
        .map(|&p| start.z(p))
        .fold(f64::INFINITY, f64::min);
    let last = corners
        .iter()
        .map(|&p| end.z(p))
        .fold(f64::NEG_INFINITY, f64::max);
    Frame {
        lo,
        hi,
        first,
        last,
    }
}

fn saw_angles([start, end]: [EndPlane; 2]) -> [f64; 4] {
    // A positive angle makes that end longer towards +y or +x.
    let deg = |g: f64| g.atan().to_degrees();
    [
        deg(-start.g[1]),
        deg(end.g[1]),
        deg(-start.g[0]),
        deg(end.g[0]),
    ]
}

pub fn cut_row(spec: &MemberSpec) -> Result<CutRow, SheetError> {
    if let Some((s, turn)) = spec.rolled()? {
        let m = crate::member::exact_mass(spec)?;
        return Ok(CutRow {
            id: spec.id.clone(),
            profile: profile_name(spec),
            length: turn.centroid_length(&s),
            angles: [0.0; 4],
            mass: m.volume * STEEL_DENSITY * 1e-9,
            surface: m.area * 1e-6,
            holes: 0,
            notches: 0,
        });
    }
    let model = spec.resolved()?;
    let ends = [model.planes[0], model.planes[model.planes.len() - 1]];
    let f = frame(&model.section, ends);
    let m = crate::member::exact_mass(spec)?;
    Ok(CutRow {
        id: spec.id.clone(),
        profile: profile_name(spec),
        length: f.last - f.first,
        angles: saw_angles(ends),
        mass: m.volume * STEEL_DENSITY * 1e-9,
        surface: m.area * 1e-6,
        holes: model.holes.len(),
        notches: model.cuts.len(),
    })
}

fn profile_name(spec: &MemberSpec) -> String {
    match &spec.profile {
        crate::member::ProfileRef::Name(n) => {
            crate::catalog::profile(n).map_or(n.clone(), |p| p.id.clone())
        }
        crate::member::ProfileRef::Shape(_) => "SO".into(),
    }
}

fn code(shape: &Shape) -> &'static str {
    match shape {
        Shape::I { .. } => "I",
        Shape::U { .. } => "U",
        Shape::Angle { .. } => "L",
        Shape::RectHollow { .. } => "M",
        Shape::CircHollow { .. } => "RO",
        Shape::Circle { .. } => "RU",
        Shape::Rect { .. } => "B",
    }
}

/// [flange thickness, web thickness, radius] for the header.
fn thicknesses(shape: &Shape) -> [f64; 3] {
    match *shape {
        Shape::I {
            flange_thickness,
            web_thickness,
            fillet_radius,
            ..
        } => [flange_thickness, web_thickness, fillet_radius],
        Shape::U {
            flange_thickness,
            web_thickness,
            inner_fillet_radius,
            ..
        } => [flange_thickness, web_thickness, inner_fillet_radius],
        Shape::Angle {
            thickness,
            inner_fillet_radius,
            ..
        } => [thickness, thickness, inner_fillet_radius],
        Shape::RectHollow {
            wall_thickness,
            outer_corner_radius,
            ..
        } => [wall_thickness, wall_thickness, outer_corner_radius],
        Shape::CircHollow { wall_thickness, .. } => [wall_thickness, wall_thickness, 0.0],
        Shape::Rect { height, .. } => [height, height, 0.0],
        Shape::Circle { .. } => [0.0; 3],
    }
}

fn f2(v: f64) -> String {
    let r = (v * 100.0).round() / 100.0;
    format!("{:.2}", if r == 0.0 { 0.0 } else { r })
}

fn text(s: &str) -> String {
    format!("  {}", if s.trim().is_empty() { "-" } else { s.trim() })
}

fn number(v: f64) -> String {
    format!("  {:>8}", f2(v))
}

fn point(face: char, x: f64, y: f64, r: f64) -> String {
    format!("  {face}{:>10}{:>10}{:>10}", f2(x), f2(y), f2(r))
}

/// The member as an NC1 file (CRLF lines).
pub fn nc1(spec: &MemberSpec, header: &NcHeader) -> Result<String, SheetError> {
    let shape = spec.shape()?;
    if spec.rolled.is_some() {
        // A rolled member: its stock length along the centroid line, and
        // no contour (NC1 faces are flat).
        let row = cut_row(spec)?;
        let section = crate::section::section(&shape);
        let square = [
            EndPlane {
                z0: 0.0,
                g: [0.0; 2],
            },
            EndPlane {
                z0: row.length,
                g: [0.0; 2],
            },
        ];
        let mut lines = st(
            spec,
            header,
            &shape,
            &section,
            &frame(&section, square),
            [0.0; 4],
        );
        lines.push("** rolled member: the length is along the centroid line; no contour".into());
        lines.push("EN".into());
        return Ok(lines.join(
            "
",
        ) + "
");
    }
    let model = spec.resolved()?;
    let ends = [model.planes[0], model.planes[model.planes.len() - 1]];
    let f = frame(&model.section, ends);
    let mut lines = st(spec, header, &shape, &model.section, &f, saw_angles(ends));
    let faces: &[char] = match shape {
        Shape::I { .. } | Shape::U { .. } | Shape::RectHollow { .. } => &['v', 'o', 'u'],
        Shape::Angle { .. } => &['v', 'u'],
        _ => &['v'],
    };
    for &face in faces {
        let outline = contour(&model, &f, ends, face)
            .map_err(|m| SheetError::Invalid(format!("{}: NC1 contour on {face}: {m}", spec.id)))?;
        lines.push("AK".into());
        for e in outline.iter().chain(outline.first()) {
            lines.push(point(face, e.from[0] - f.first, e.from[1], 0.0));
        }
    }
    let mut holes = Vec::new();
    for h in &model.holes {
        let face = match h.d {
            [x, _] if x > 0.5 => 'v',
            [x, _] if x < -0.5 => 'h',
            [_, y] if y < -0.5 => 'o',
            _ => 'u',
        };
        let across = if matches!(face, 'v' | 'h') {
            h.entry.at[1] - f.lo[1]
        } else {
            h.entry.at[0] - f.lo[0]
        };
        match h.footprint.as_slice() {
            [e, _] => {
                let d = 2.0 * e.radius().unwrap_or(0.0);
                holes.push(point(face, h.z - f.first, across, d));
            }
            _ => lines.push(format!(
                "** slot at {} along on {face}: not encoded",
                f2(h.z - f.first)
            )),
        }
    }
    if !holes.is_empty() {
        lines.push("BO".into());
        lines.extend(holes);
    }
    lines.push("EN".into());
    Ok(lines.join("\r\n") + "\r\n")
}

/// The ST header.
fn st(
    spec: &MemberSpec,
    header: &NcHeader,
    shape: &Shape,
    section: &Section,
    f: &Frame,
    angles: [f64; 4],
) -> Vec<String> {
    let props = section.props();
    let [tf, tw, radius] = thicknesses(shape);
    let quantity = header.quantity.max(1).to_string();
    let mut lines = vec![
        "ST".to_string(),
        text(&header.order),
        text(&header.drawing),
        text(&header.phase),
        text(&header.piece),
        text(&header.grade),
        text(&quantity),
        text(&profile_name(spec)),
        text(code(shape)),
        number(f.last - f.first),
        number(f.hi[1] - f.lo[1]),
        number(f.hi[0] - f.lo[0]),
        number(tf),
        number(tw),
        number(radius),
        number(props.area * STEEL_DENSITY * 1e-6),
        number(props.perimeter / 1000.0),
    ];
    lines.extend(angles.map(number));
    lines.extend(["-", "-", "-", "-"].map(text));
    lines
}

/// The part's outline on a face, in (along the member, across the face).
fn contour(
    model: &crate::member::Model,
    f: &Frame,
    [start, end]: [EndPlane; 2],
    face: char,
) -> Result<Vec<Edge>, String> {
    // Across the face, and where on the section's other axis the face lies.
    let (axis, other, at) = match face {
        'v' => (1, 0, None),
        'o' => (0, 1, Some(f.hi[1])),
        _ => (0, 1, Some(f.lo[1])),
    };
    let width = f.hi[axis] - f.lo[axis];
    // An end plane's z at `t` across the face: on the face's own height, or
    // at the extreme of the section across the view.
    let z_at = |pl: EndPlane, t: f64, low: bool| {
        let mut p = [0.0; 2];
        p[axis] = f.lo[axis] + t;
        match at {
            Some(y) => {
                p[other] = y;
                pl.z(p)
            }
            None => {
                let zs = [f.lo[other], f.hi[other]].map(|v| {
                    p[other] = v;
                    pl.z(p)
                });
                if low {
                    zs[0].min(zs[1])
                } else {
                    zs[0].max(zs[1])
                }
            }
        }
    };
    let corners = [
        [z_at(start, 0.0, true), 0.0],
        [z_at(end, 0.0, false), 0.0],
        [z_at(end, width, false), width],
        [z_at(start, width, true), width],
    ];
    let outer: Vec<Edge> = (0..4)
        .map(|i| Edge {
            from: corners[i],
            to: corners[(i + 1) % 4],
            arc: None,
        })
        .collect();
    let base = Section {
        outer,
        holes: Vec::new(),
    };
    // The notches that reach this face: across the whole section at their
    // heights for the front, through the face's own height for top and bottom.
    let big = 1e3 * (f.last - f.first + width + 1.0);
    let mut cuts = Vec::new();
    for (c, &(e, z)) in model.cuts.iter().zip(&model.cut_at) {
        let reaches = match at {
            None => c.lo[other] <= f.lo[other] && c.hi[other] >= f.hi[other],
            Some(y) => c.lo[other] < y && c.hi[other] >= y || c.lo[other] <= y && c.hi[other] > y,
        };
        if !reaches {
            continue;
        }
        let (z0, z1) = match e {
            MemberEnd::Start => (-big, z),
            MemberEnd::End => (z, big),
        };
        cuts.push(Cutout {
            lo: [z0, (c.lo[axis] - f.lo[axis]).max(-big)],
            hi: [z1, (c.hi[axis] - f.lo[axis]).min(big)],
        });
    }
    let active: Vec<usize> = (0..cuts.len()).collect();
    let region = Carriers {
        section: &base,
        cuts: &cuts,
    }
    .without(&active)?;
    Ok(region[0].iter().map(|p| p.edge).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn spec(json: &str) -> MemberSpec {
        serde_json::from_str(json).unwrap()
    }

    fn header() -> NcHeader {
        NcHeader {
            order: "24-017".into(),
            piece: "B1".into(),
            grade: "S355".into(),
            quantity: 2,
            ..Default::default()
        }
    }

    #[test]
    fn a_coped_beam_with_an_angled_end_and_bolts() {
        let beam = spec(
            r#"{ "id": "B1", "profile": "IPE 200", "length": 1000,
                 "end_cut": { "web": 30 },
                 "notches": [{ "end": "start", "length": 120, "from": "top", "depth": 30 }],
                 "holes": [{ "on": "web", "at": [60, -40], "diameter": 22, "pitch": [0, 70], "count": [1, 2] },
                           { "on": "bottom_flange", "at": [500, 30], "diameter": 18 },
                           { "on": "web", "at": [500, 0], "diameter": 14, "slot": [20, 0] }] }"#,
        );
        let text = nc1(&beam, &header()).unwrap();
        let lines: Vec<&str> = text.split("\r\n").collect();
        assert_eq!(
            &lines[..10],
            &[
                "ST",
                "  24-017",
                "  -",
                "  -",
                "  B1",
                "  S355",
                "  2",
                "  IPE200",
                "  I",
                "   1057.74"
            ]
        );
        // Height, width, tf, tw, r, kg/m.
        assert_eq!(
            &lines[10..16],
            &[
                "    200.00",
                "    100.00",
                "      8.50",
                "      5.60",
                "     12.00",
                "     22.36"
            ]
        );
        // Saw angles: web start, web end, flange start, flange end.
        assert_eq!(
            &lines[17..21],
            &["      0.00", "     30.00", "      0.00", "      0.00"]
        );
        let ak = |face: char| -> Vec<String> {
            let at = lines.iter().position(|l| *l == "AK").unwrap();
            lines[at..]
                .iter()
                .skip(1)
                .take_while(|l| l.starts_with("  "))
                .filter(|l| l.trim_start().starts_with(face))
                .map(|l| l.to_string())
                .collect()
        };
        let v = ak('v');
        // The front: the cope's corner at 120 along, 170 up; the end leaning
        // 30 degrees, longer at the top.
        assert!(v.contains(&point('v', 120.0, 170.0, 0.0)), "{v:?}");
        assert!(v.contains(&point('v', 0.0, 0.0, 0.0)));
        assert!(
            v.contains(&point(
                'v',
                1000.0 + 100.0 * 30f64.to_radians().tan(),
                200.0,
                0.0
            )),
            "{v:?}"
        );
        assert!(text.contains(&point('v', 60.0, 60.0, 22.0)));
        assert!(text.contains(&point('v', 60.0, 130.0, 22.0)));
        assert!(text.contains(&point('u', 500.0, 80.0, 18.0)));
        assert!(text.contains("** slot at 500.00 along on v: not encoded"));
        assert!(text.ends_with("EN\r\n"));
    }

    #[test]
    fn a_cut_row_gives_stock_length_angles_and_mass() {
        let beam = spec(
            r#"{ "id": "R1", "profile": "HEA 200", "length": 3000, "start_cut": { "flange": 45 } }"#,
        );
        let row = cut_row(&beam).unwrap();
        assert_eq!(row.profile, "HEA200");
        // 45 degrees across a 200 wide flange: 100 longer at the start.
        assert!((row.length - 3100.0).abs() < 1e-9);
        assert_eq!(row.angles, [0.0, 0.0, 45.0, 0.0]);
        // 5383 mm² at 7850 kg/m³: 42.3 kg/m; the plane cut through the axis keeps the volume.
        assert!((row.mass - 5383.0e-6 * 3.0 * 7850.0).abs() < 0.05);
    }

    #[test]
    fn a_rolled_angle_is_cut_to_its_centroid_line() {
        // L 100x100x10 rolled round 2000 towards -y: its centroid lies 21.78
        // nearer the centre than its axis, so 1000 along the axis is 0.5 rad
        // of 1978.22.
        let angle = spec(
            r#"{ "id": "A1", "profile": "L100x100x10", "length": 1000, "rolled": { "radius": 2000, "centre": "-y" } }"#,
        );
        let c = crate::section::section(&angle.shape().unwrap())
            .props()
            .centroid;
        let row = cut_row(&angle).unwrap();
        assert!((row.length - (2000.0 + c[1]) * 0.5).abs() < 1e-9);
        let text = nc1(&angle, &header()).unwrap();
        assert!(text.contains(&number(row.length)));
        assert!(text.contains("** rolled member"));
        assert!(!text.contains("AK"));
    }
}
