//! Assemblies: sheet metal parts placed by transform, written as one STEP
//! with a product structure (each part once, every instance placed) and
//! counted in a parts list.

use gusset_sheet::fold::{exact_mass, fold, Mass};
use gusset_sheet::params::{eval, part_from_value};
use gusset_sheet::spec::PartSpec;
use gusset_sheet::SheetError;
use opengeometry::brep::Frame3;
use opengeometry::exchange::{export_step_assembly_in, StepInstance, StepPart};
use schemars::JsonSchema;
use serde::de::Error as _;
use serde::{Deserialize, Deserializer, Serialize};
use serde_json::Value;
use std::collections::BTreeMap;
use std::path::Path;

pub mod planes;
use planes::{cross, dot, sub, Planes, Point, V3};
pub use planes::{Grid, PlaneSpec};

/// An assembly as written in `assembly.json`.
#[derive(Clone, Debug, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AssemblySpec {
    pub id: String,
    /// The parts, inline or from a file. Instances name them by their `id`.
    pub parts: Vec<PartEntry>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub grid: Option<Grid>,
    /// Named planes to place instances by (`XY`, `XZ` and `YZ` are built in).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub planes: Vec<PlaneSpec>,
    pub instances: Vec<InstanceSpec>,
}

#[derive(Clone, Debug, Serialize, JsonSchema)]
#[serde(untagged)]
pub enum PartEntry {
    /// A part spec in its own file, relative to the assembly file.
    File { file: String },
    /// Kept as JSON until its parameters are known.
    Inline(#[schemars(schema_with = "part_schema")] Value),
}

fn part_schema(_: &mut schemars::SchemaGenerator) -> schemars::Schema {
    schemars::json_schema!({ "$ref": "part.schema.json" })
}

// By hand rather than untagged, so a mistake in an inline part reports the
// part's own error instead of "matched no variant".
impl<'de> Deserialize<'de> for PartEntry {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        #[derive(Deserialize)]
        #[serde(deny_unknown_fields)]
        struct File {
            file: String,
        }
        let value = serde_json::Value::deserialize(deserializer)?;
        if value.get("file").is_some() {
            let File { file } = File::deserialize(value).map_err(D::Error::custom)?;
            return Ok(Self::File { file });
        }
        part_from_value(value.clone(), &BTreeMap::new()).map_err(D::Error::custom)?;
        Ok(Self::Inline(value))
    }
}

/// One placed copy of a part: the part's own axes put at `origin` (or
/// `at`), its x axis along `x` and its z axis (the base's normal) along `z`.
/// `on` a plane, z is the plane's normal and x the plane's x. Unset: the
/// assembly's (or the plane's) origin and axes.
#[derive(Clone, Debug, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct InstanceSpec {
    /// The `id` of the part placed.
    pub part: String,
    /// Default `<part>:<n>`, numbered per part from 1 in file order.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    /// A named plane: sets z (so no `z`), and x unless `x` or `toward`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub on: Option<String>,
    /// Coordinates in mm or a point's name; `at` is the same.
    #[serde(default, alias = "at", skip_serializing_if = "Option::is_none")]
    pub origin: Option<Point>,
    /// Square to z.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub x: Option<V3>,
    /// x points at this point, seen along z (instead of `x`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub toward: Option<Point>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub z: Option<V3>,
    /// Values for the part's `params`: numbers, or expressions over the
    /// grid's names (`"B-A-7"`). Each set of values makes its own part.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub params: BTreeMap<String, Param>,
}

#[derive(Clone, Debug, Deserialize, Serialize, JsonSchema)]
#[serde(untagged)]
pub enum Param {
    Number(f64),
    Expression(String),
}

/// An assembly with its files read and its instances checked.
#[derive(Clone, Debug)]
pub struct Assembly {
    pub id: String,
    /// Each part once per set of parameter values, named `id[w=793]` when
    /// they differ from its defaults.
    pub parts: Vec<PartSpec>,
    pub planes: Planes,
    pub instances: Vec<Instance>,
}

#[derive(Clone, Debug)]
pub struct Instance {
    pub name: String,
    /// Index into `Assembly::parts`.
    pub part: usize,
    pub frame: Frame3,
}

/// One line of the parts list, in the order the parts are first placed.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct BomLine {
    pub item: usize,
    pub part: String,
    pub quantity: usize,
}

/// Reads an assembly file; part files are found next to it.
pub fn load(path: &Path) -> Result<Assembly, SheetError> {
    let spec: AssemblySpec = read_json(path)?;
    spec.resolve(path.parent().unwrap_or(Path::new("")))
}

fn read_json<T: for<'de> Deserialize<'de>>(path: &Path) -> Result<T, SheetError> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| SheetError::Invalid(format!("{}: {e}", path.display())))?;
    serde_json::from_str(&text).map_err(|e| SheetError::Invalid(format!("{}: {e}", path.display())))
}

impl AssemblySpec {
    /// Reads the part files (relative to `dir`) and checks the instances.
    pub fn resolve(&self, dir: &Path) -> Result<Assembly, SheetError> {
        let templates = self
            .parts
            .iter()
            .map(|entry| match entry {
                PartEntry::Inline(value) => Ok(value.clone()),
                PartEntry::File { file } => read_json(&dir.join(file)),
            })
            .collect::<Result<Vec<Value>, _>>()?;
        let defaults = templates
            .iter()
            .map(|t| part_from_value(t.clone(), &BTreeMap::new()))
            .collect::<Result<Vec<PartSpec>, _>>()?;
        if let Some(id) = repeated(defaults.iter().map(|p| p.id.as_str())) {
            return Err(SheetError::Invalid(format!("part `{id}` is listed twice")));
        }
        let grid = self.grid.clone().unwrap_or_default();
        let mut specs = grid.planes();
        specs.extend(self.planes.iter().cloned());
        let planes = Planes::new(&specs)?;
        let values = grid.values();
        let mut variants = Variants::default();
        let mut placed = vec![0; defaults.len()];
        let instances = self
            .instances
            .iter()
            .map(|spec| {
                let template =
                    defaults
                        .iter()
                        .position(|p| p.id == spec.part)
                        .ok_or_else(|| {
                            SheetError::Invalid(format!(
                                "an instance places unknown part `{}`",
                                spec.part
                            ))
                        })?;
                placed[template] += 1;
                let name = spec
                    .name
                    .clone()
                    .unwrap_or_else(|| format!("{}:{}", spec.part, placed[template]));
                let in_instance = |e: SheetError| match e {
                    SheetError::Invalid(m) => {
                        SheetError::Invalid(format!("instance `{name}`: {m}"))
                    }
                    e => e,
                };
                let params = given(spec, &defaults[template], &values).map_err(in_instance)?;
                let frame = frame(spec, &planes).map_err(in_instance)?;
                let part = variants.index(template, params);
                Ok(Instance { name, part, frame })
            })
            .collect::<Result<Vec<_>, SheetError>>()?;
        if let Some(name) = repeated(instances.iter().map(|i| i.name.as_str())) {
            return Err(SheetError::Invalid(format!(
                "two instances are named `{name}`"
            )));
        }
        for (template, part) in defaults.iter().enumerate() {
            if placed[template] == 0 {
                variants.index(template, part.params.clone());
            }
        }
        let (parts, renumber) = variants.build(&templates, &defaults)?;
        let instances = instances
            .into_iter()
            .map(|i| Instance {
                part: renumber[i.part],
                ..i
            })
            .collect();
        Ok(Assembly {
            id: self.id.clone(),
            parts,
            planes,
            instances,
        })
    }
}

/// An instance's parameters: the part's defaults with its own values over them.
fn given(
    spec: &InstanceSpec,
    part: &PartSpec,
    grid: &BTreeMap<String, f64>,
) -> Result<BTreeMap<String, f64>, SheetError> {
    let mut params = part.params.clone();
    for (name, value) in &spec.params {
        let v = match value {
            Param::Number(v) => *v,
            Param::Expression(text) => {
                let text = text.strip_prefix('=').unwrap_or(text);
                eval(text, |n| grid.get(n).copied()).map_err(|e| {
                    SheetError::Invalid(format!("parameter `{name}` = `{text}`: {e}"))
                })?
            }
        };
        *params.get_mut(name).ok_or_else(|| {
            SheetError::Invalid(format!("part `{}` has no parameter `{name}`", part.id))
        })? = v;
    }
    Ok(params)
}

/// The parts as placed: one per part and set of parameter values.
#[derive(Default)]
struct Variants(Vec<(usize, BTreeMap<String, f64>)>);

impl Variants {
    fn index(&mut self, template: usize, params: BTreeMap<String, f64>) -> usize {
        let key = (template, params);
        self.0.iter().position(|v| *v == key).unwrap_or_else(|| {
            self.0.push(key);
            self.0.len() - 1
        })
    }

    /// The parts in the order they are listed (variants in the order first
    /// placed), and where each variant went.
    fn build(
        mut self,
        templates: &[Value],
        defaults: &[PartSpec],
    ) -> Result<(Vec<PartSpec>, Vec<usize>), SheetError> {
        let mut order: Vec<usize> = (0..self.0.len()).collect();
        order.sort_by_key(|&i| self.0[i].0);
        let mut renumber = vec![0; order.len()];
        for (new, &old) in order.iter().enumerate() {
            renumber[old] = new;
        }
        let parts = order
            .iter()
            .map(|&i| {
                let (template, params) = std::mem::take(&mut self.0[i]);
                let base = &defaults[template];
                if params == base.params {
                    return Ok(base.clone());
                }
                let mut part = part_from_value(templates[template].clone(), &params)?;
                let changed = params
                    .iter()
                    .filter(|(k, v)| base.params[*k] != **v)
                    .map(|(k, v)| format!("{k}={v}"))
                    .collect::<Vec<_>>();
                part.id = format!("{}[{}]", base.id, changed.join(","));
                Ok(part)
            })
            .collect::<Result<Vec<_>, SheetError>>()?;
        Ok((parts, renumber))
    }
}

fn repeated<'a>(names: impl Iterator<Item = &'a str>) -> Option<&'a str> {
    let mut seen = std::collections::BTreeSet::new();
    names.into_iter().find(|name| !seen.insert(*name))
}

fn frame(spec: &InstanceSpec, planes: &Planes) -> Result<Frame3, SheetError> {
    let invalid = |m: &str| Err(SheetError::Invalid(m.into()));
    let plane = spec.on.as_deref().map(|on| planes.plane(on)).transpose()?;
    if plane.is_some() && spec.z.is_some() {
        return invalid("`on` sets z: give one of them");
    }
    if spec.toward.is_some() && spec.x.is_some() {
        return invalid("give one of `x` and `toward`");
    }
    let origin = match &spec.origin {
        Some(p) => planes.point(p)?,
        None => plane.map_or([0.0; 3], |f| f.origin),
    };
    let z = spec.z.or(plane.map(|f| f.z)).unwrap_or([0.0, 0.0, 1.0]);
    let x = match &spec.toward {
        // Along z the component of the way there that is square to z.
        Some(p) => {
            let d = sub(planes.point(p)?, origin);
            let x = cross(cross(z, d), z);
            if dot(x, x).sqrt() <= 1e-9 * dot(d, d).sqrt() {
                return invalid("`toward` lies along z from the origin");
            }
            x
        }
        None => spec.x.or(plane.map(|f| f.x)).unwrap_or([1.0, 0.0, 0.0]),
    };
    let length = |v: V3| dot(v, v).sqrt();
    if dot(x, z).abs() > 1e-9 * length(x) * length(z) {
        return invalid("x and z are not square");
    }
    Ok(Frame3::from_axis(origin, z, x)?)
}

impl Assembly {
    /// The parts list: each part once, with how many times it is placed.
    pub fn bom(&self) -> Vec<BomLine> {
        let mut lines: Vec<BomLine> = Vec::new();
        for instance in &self.instances {
            let part = &self.parts[instance.part].id;
            match lines.iter_mut().find(|line| &line.part == part) {
                Some(line) => line.quantity += 1,
                None => lines.push(BomLine {
                    item: lines.len() + 1,
                    part: part.clone(),
                    quantity: 1,
                }),
            }
        }
        lines
    }

    /// Volume, area and centre of mass of every instance together (mm),
    /// from each part's exact mass.
    pub fn mass(&self) -> Result<Mass, SheetError> {
        let parts = self
            .parts
            .iter()
            .map(exact_mass)
            .collect::<Result<Vec<_>, _>>()?;
        let mut total = Mass {
            volume: 0.0,
            area: 0.0,
            center_of_mass: [0.0; 3],
        };
        for instance in &self.instances {
            let m = &parts[instance.part];
            let f = &instance.frame;
            let c = m.center_of_mass;
            total.volume += m.volume;
            total.area += m.area;
            for i in 0..3 {
                let placed = f.origin[i] + c[0] * f.x[i] + c[1] * f.y[i] + c[2] * f.z[i];
                total.center_of_mass[i] += m.volume * placed;
            }
        }
        total.center_of_mass = total.center_of_mass.map(|v| v / total.volume);
        Ok(total)
    }

    /// The assembly as STEP (AP214, millimetres): each placed part folded
    /// and written once, each instance placed. Unplaced parts are left out.
    pub fn step(&self) -> Result<String, SheetError> {
        let mut used: Vec<usize> = self.instances.iter().map(|i| i.part).collect();
        used.sort_unstable();
        used.dedup();
        let breps = used
            .iter()
            .map(|&part| fold(&self.parts[part]))
            .collect::<Result<Vec<_>, _>>()?;
        let parts = used
            .iter()
            .zip(&breps)
            .map(|(&part, brep)| StepPart {
                name: &self.parts[part].id,
                brep,
            })
            .collect::<Vec<_>>();
        let instances = self
            .instances
            .iter()
            .map(|i| StepInstance {
                name: &i.name,
                part: used.binary_search(&i.part).unwrap(),
                placement: i.frame,
            })
            .collect::<Vec<_>>();
        let (text, _report) =
            export_step_assembly_in(&self.id, &parts, &instances, "millimetre", "millimetre")?;
        Ok(text)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SCHEMA: &str = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../schema/assembly.schema.json"
    );

    fn testdata(name: &str) -> std::path::PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("src/testdata")
            .join(name)
    }

    fn frame_with(edit: impl FnOnce(&mut serde_json::Value)) -> Result<Assembly, SheetError> {
        let text = std::fs::read_to_string(testdata("frame.json")).unwrap();
        let mut value: serde_json::Value = serde_json::from_str(&text).unwrap();
        edit(&mut value);
        let spec: AssemblySpec =
            serde_json::from_value(value).map_err(|e| SheetError::Invalid(e.to_string()))?;
        spec.resolve(&testdata(""))
    }

    fn invalid(result: Result<Assembly, SheetError>) -> String {
        match result {
            Err(SheetError::Invalid(message)) => message,
            other => panic!("expected invalid, got {other:?}"),
        }
    }

    /// The committed JSON Schema matches the types. Regenerate with
    /// `UPDATE_SCHEMA=1 cargo test -p gusset-asm`.
    #[test]
    fn json_schema_is_current() {
        let schema =
            serde_json::to_string_pretty(&schemars::schema_for!(AssemblySpec)).unwrap() + "\n";
        if std::env::var("UPDATE_SCHEMA").is_ok() {
            std::fs::write(SCHEMA, &schema).unwrap();
        }
        let committed = std::fs::read_to_string(SCHEMA)
            .unwrap_or_default()
            .replace("\r\n", "\n");
        assert_eq!(
            committed, schema,
            "schema out of date: rerun with UPDATE_SCHEMA=1"
        );
    }

    #[test]
    fn loads_inline_and_file_parts_and_names_instances_per_part() {
        let assembly = load(&testdata("frame.json")).unwrap();
        let ids: Vec<_> = assembly.parts.iter().map(|p| p.id.as_str()).collect();
        assert_eq!(ids, ["plate", "post"]);
        let names: Vec<_> = assembly.instances.iter().map(|i| i.name.as_str()).collect();
        assert_eq!(names, ["plate:1", "plate:2", "upright"]);
        let upright = &assembly.instances[2];
        assert_eq!(upright.part, 1);
        assert_eq!(upright.frame.origin, [30.0, 10.0, 3.0]);
        // z along -Y and x along X stand the post's y axis up.
        assert_eq!(upright.frame.y, [0.0, 0.0, 1.0]);
    }

    #[test]
    fn the_parts_list_counts_each_part_once() {
        let bom = load(&testdata("frame.json")).unwrap().bom();
        assert_eq!(
            bom,
            [
                BomLine {
                    item: 1,
                    part: "plate".into(),
                    quantity: 2
                },
                BomLine {
                    item: 2,
                    part: "post".into(),
                    quantity: 1
                },
            ]
        );
    }

    #[test]
    fn mass_adds_up_the_placed_instances() {
        let assembly = load(&testdata("frame.json")).unwrap();
        let plate = exact_mass(&assembly.parts[0]).unwrap();
        let post = exact_mass(&assembly.parts[1]).unwrap();
        let m = assembly.mass().unwrap();
        assert!((m.volume - (2.0 * plate.volume + post.volume)).abs() < 1e-9 * m.volume);
        // The two plates sit 200 apart on z and the post stands up between them.
        let c = post.center_of_mass;
        let post_centre = [30.0 + c[0], 10.0 - c[2], 3.0 + c[1]];
        let plates_z = 2.0 * plate.center_of_mass[2] + 200.0;
        let z = (plate.volume * plates_z + post.volume * post_centre[2]) / m.volume;
        assert!(
            (m.center_of_mass[2] - z).abs() < 1e-9,
            "{:?}",
            m.center_of_mass
        );
    }

    #[test]
    fn step_writes_each_part_once_and_every_instance() {
        let step = load(&testdata("frame.json")).unwrap().step().unwrap();
        assert_eq!(step.matches("MANIFOLD_SOLID_BREP").count(), 2);
        assert_eq!(step.matches("NEXT_ASSEMBLY_USAGE_OCCURRENCE").count(), 3);
        assert!(step.contains("PRODUCT('frame','frame'"));
        assert!(step.contains("NEXT_ASSEMBLY_USAGE_OCCURRENCE('upright','upright'"));
        assert!(step.contains("SI_UNIT(.MILLI.,.METRE.)"));
    }

    #[test]
    fn an_unplaced_part_stays_out_of_the_step() {
        let assembly = frame_with(|v| v["instances"].as_array_mut().unwrap().truncate(2)).unwrap();
        let step = assembly.step().unwrap();
        assert_eq!(step.matches("MANIFOLD_SOLID_BREP").count(), 1);
        assert_eq!(step.matches("PRODUCT(").count(), 2);
    }

    #[test]
    fn rejects_an_unknown_part_twin_names_and_skew_axes() {
        assert!(
            invalid(frame_with(|v| v["instances"][0]["part"] = "beam".into())).contains("`beam`")
        );
        assert!(
            invalid(frame_with(|v| v["instances"][1]["name"] = "plate:1".into()))
                .contains("`plate:1`")
        );
        assert!(invalid(frame_with(
            |v| v["instances"][2]["x"] = serde_json::json!([1, 1, 0])
        ))
        .contains("not square"));
        assert!(invalid(frame_with(|v| v["parts"][1] = v["parts"][0].clone())).contains("`plate`"));
    }

    fn on_planes(instances: serde_json::Value) -> Result<Assembly, SheetError> {
        frame_with(|v| {
            v["planes"] = serde_json::json!([
                { "name": "A", "offset": { "from": "YZ", "by": 0 } },
                { "name": "B", "offset": { "from": "A", "by": 4000 } },
                { "name": "1", "offset": { "from": "XZ", "by": 0 } },
                { "name": "deck", "offset": { "from": "XY", "by": 3000 } }
            ]);
            v["instances"] = instances;
        })
    }

    #[test]
    fn instances_go_on_planes_at_named_points_and_toward_others() {
        let assembly = on_planes(serde_json::json!([
            { "part": "plate", "on": "deck", "at": "B/1/deck", "toward": "A/1/deck" },
            { "part": "post", "on": "A", "at": [0, 50, 3] }
        ]))
        .unwrap();
        let plate = &assembly.instances[0].frame;
        assert_eq!(plate.origin, [4000.0, 0.0, 3000.0]);
        assert_eq!((plate.x, plate.z), ([-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]));
        // On A (normal +X, x +Y): the post's base faces along X.
        let post = &assembly.instances[1].frame;
        assert_eq!(post.origin, [0.0, 50.0, 3.0]);
        assert_eq!((post.x, post.z), ([0.0, 1.0, 0.0], [1.0, 0.0, 0.0]));
    }

    #[test]
    fn a_grid_names_lines_and_levels_that_planes_build_on() {
        let assembly = frame_with(|v| {
            v["grid"] = serde_json::json!({
                "x": { "A": 0, "B": 4000 }, "y": { "1": 0, "2": 3000 }, "z": { "deck": 1000 }
            });
            v["planes"] =
                serde_json::json!([{ "name": "top", "offset": { "from": "deck", "by": 500 } }]);
            v["instances"] = serde_json::json!([{ "part": "plate", "on": "top", "at": "B/2/top" }]);
        })
        .unwrap();
        assert_eq!(assembly.instances[0].frame.origin, [4000.0, 3000.0, 1500.0]);
        let clash = frame_with(|v| {
            v["grid"] = serde_json::json!({ "x": { "A": 0 }, "y": { "A": 10 } });
        });
        assert!(invalid(clash).contains("`A`"));
    }

    #[test]
    fn refuses_conflicting_placements() {
        let err = |i: serde_json::Value| invalid(on_planes(serde_json::json!([i])));
        assert!(
            err(serde_json::json!({ "part": "plate", "on": "A", "z": [0, 0, 1] }))
                .contains("`on` sets z")
        );
        assert!(
            err(serde_json::json!({ "part": "plate", "x": [1, 0, 0], "toward": "B/1/deck" }))
                .contains("one of `x`")
        );
        assert!(err(serde_json::json!({ "part": "plate", "on": "deck", "at": "A/1/deck", "toward": [0, 0, 5000] }))
            .contains("along z"));
        assert!(err(serde_json::json!({ "part": "plate", "on": "roof" })).contains("`roof`"));
        assert!(err(serde_json::json!({ "part": "plate", "at": "A/B/deck" })).contains("meet"));
    }

    #[test]
    fn a_mistake_in_an_inline_part_names_the_field() {
        let message = invalid(frame_with(|v| v["parts"][0]["thicknes"] = 3.into()));
        assert!(message.contains("thicknes"), "{message}");
    }

    const BAYS: &str = r#"{ "id": "bays",
        "parts": [{ "id": "shelf", "thickness": 1.5, "bend_radius": 1.5, "k_factor": 0.4,
                    "params": { "w": 800, "d": 400 },
                    "base": { "outline": [[0,0],["=w",0],["=w","=d"],[0,"=d"]] } }],
        "grid": { "x": { "A": 0, "B": 800, "C": 1400 }, "y": { "front": 0 }, "z": { "top": 0 } },
        "instances": [
            { "part": "shelf", "on": "top", "at": "A/front/top" },
            { "part": "shelf", "on": "top", "at": "B/front/top", "params": { "w": "C-B" } },
            { "part": "shelf", "on": "top", "at": "B/front/top", "params": { "w": "=C - B", "d": 400 } },
            { "part": "shelf", "on": "top", "at": "A/front/top", "params": { "w": 800 } }] }"#;

    fn bays(edit: impl FnOnce(&mut serde_json::Value)) -> Result<Assembly, SheetError> {
        let mut value: serde_json::Value = serde_json::from_str(BAYS).unwrap();
        edit(&mut value);
        let spec: AssemblySpec =
            serde_json::from_value(value).map_err(|e| SheetError::Invalid(e.to_string()))?;
        spec.resolve(Path::new(""))
    }

    #[test]
    fn grid_values_size_the_parts() {
        let asm = bays(|_| {}).unwrap();
        let ids: Vec<&str> = asm.parts.iter().map(|p| p.id.as_str()).collect();
        assert_eq!(ids, ["shelf", "shelf[w=600]"]);
        assert_eq!(
            asm.instances.iter().map(|i| i.part).collect::<Vec<_>>(),
            [0, 1, 1, 0]
        );
        assert_eq!(asm.instances[1].name, "shelf:2");
        let quantities: Vec<usize> = asm.bom().iter().map(|l| l.quantity).collect();
        assert_eq!(quantities, [2, 2]);
        let volume = 1.5 * 400.0 * (2.0 * 800.0 + 2.0 * 600.0);
        assert!((asm.mass().unwrap().volume - volume).abs() < 1e-6);
        let step = asm.step().unwrap();
        assert_eq!(step.matches("NEXT_ASSEMBLY_USAGE_OCCURRENCE").count(), 4);
        assert!(step.contains("'shelf[w=600]'"));
    }

    #[test]
    fn a_wrong_parameter_names_the_instance() {
        let message = invalid(bays(|v| v["instances"][1]["params"]["h"] = 1.into()));
        assert_eq!(
            message,
            "instance `shelf:2`: part `shelf` has no parameter `h`"
        );
        let message = invalid(bays(|v| v["instances"][1]["params"]["w"] = "D-B".into()));
        assert_eq!(
            message,
            "instance `shelf:2`: parameter `w` = `D-B`: unknown name `D`"
        );
    }
}
