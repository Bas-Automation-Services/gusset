//! A part summed up for a program or an agent, and the guard around the kernel.
//! Every failure is the kernel's message, verbatim.

use gusset_sheet::flat::{flat_pattern, FlatPattern};
use gusset_sheet::fold::exact_mass;
use gusset_sheet::spec::PartSpec;
use gusset_sheet::{check, clash};
use serde_json::{json, Value};

/// Runs the kernel, turning a panic into an error instead of a request that
/// never answers.
pub fn guarded<T>(f: impl FnOnce() -> Result<T, String>) -> Result<T, String> {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(f))
        .unwrap_or_else(|_| Err("kernel: Gusset panicked on this part (a bug in Gusset)".into()))
}

fn round(v: f64) -> f64 {
    (v * 1e4).round() / 1e4
}

/// The part summed up: flat pattern, folded mass, bend table and shop checks.
pub fn summary(spec: &PartSpec) -> Result<Value, String> {
    let flat = flat_pattern(spec).map_err(|e| e.to_string())?;
    let mass = exact_mass(spec).map_err(|e| with_clashes(spec, e.to_string()))?;

    let [lo, hi] = flat.bounds();
    let min_box = flat.min_box();
    Ok(json!({
        "id": spec.id,
        "units": "mm, mm2, mm3, degrees",
        "flat": {
            "width": round(hi[0] - lo[0]),
            "height": round(hi[1] - lo[1]),
            "min": lo.map(round),
            "max": hi.map(round),
            "area": round(flat.area()),
            "min_box": {
                "length": round(min_box.length),
                "width": round(min_box.width),
                "angle": round(min_box.angle),
            },
            "cut_length": round(flat.cut_length()),
            "cut_length_outer": round(flat.cut_length_outer()),
            "cut_length_inner": round(flat.cut_length_inner()),
            "pierces": flat.pierces(),
            "bend_count": flat.bend_count(),
            "holes": flat.holes.len(),
            "cutouts": flat.cutouts.len(),
            "punches": flat.punches.len(),
        },
        "folded": {
            "volume": round(mass.volume),
            "area": round(mass.area),
            "center_of_mass": mass.center_of_mass.map(round),
        },
        "bends": bends(&flat),
        "checks": findings(spec)?,
    }))
}

/// Shop-check findings with the default rules, each with its message.
pub fn findings(spec: &PartSpec) -> Result<Vec<Value>, String> {
    let found = check::check(spec, &Default::default()).map_err(|e| e.to_string())?;
    Ok(found
        .iter()
        .map(|f| {
            let mut v = serde_json::to_value(f).unwrap();
            v["message"] = f.to_string().into();
            v
        })
        .collect())
}

/// The bend table, in the flat pattern's order.
fn bends(flat: &FlatPattern) -> Vec<Value> {
    flat.bends
        .iter()
        .map(|b| {
            let [p, q] = b.line;
            json!({
                "feature": b.flange,
                "order": b.order,
                "direction": if b.up { "up" } else { "down" },
                "angle": round(b.angle),
                "inner_radius": round(b.inner_radius),
                "k_factor": b.k_factor,
                "length": round((q[0] - p[0]).hypot(q[1] - p[1])),
                "note": b.note(),
            })
        })
        .collect()
}

/// A failed fold's message, with every place the part folds into itself that
/// it doesn't already name.
fn with_clashes(spec: &PartSpec, message: String) -> String {
    let more: Vec<String> = clash::clashes(spec)
        .unwrap_or_default()
        .iter()
        .map(|c| c.to_string())
        .filter(|c| !message.contains(c.as_str()))
        .collect();
    if more.is_empty() {
        return message;
    }
    format!(
        "{message}\nAlso folds into itself:\n- {}",
        more.join("\n- ")
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_panic_comes_back_as_an_error() {
        let r: Result<(), String> = guarded(|| panic!("boom"));
        assert!(r.unwrap_err().starts_with("kernel:"));
    }
}
