//! The profile catalog: EN and BS sections by name, each a shape with its
//! dimensions in millimetres (see `NOTICE.md` for where they come from).

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::sync::OnceLock;

/// A cross-section shape and its dimensions (mm). Slopes are in percent.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Shape {
    /// A symmetric double T: IPE, IPN, HEA, HEB, HEM, UB, UC.
    I {
        height: f64,
        flange_width: f64,
        web_thickness: f64,
        /// On a sloped flange, measured a quarter of the width from the tip.
        flange_thickness: f64,
        #[serde(default)]
        fillet_radius: f64,
        #[serde(default)]
        toe_radius: f64,
        #[serde(default)]
        flange_slope: f64,
    },
    /// A channel, its web on the left and its flanges to the right: UPN, UPE, PFC.
    U {
        height: f64,
        flange_width: f64,
        web_thickness: f64,
        flange_thickness: f64,
        #[serde(default)]
        inner_fillet_radius: f64,
        #[serde(default)]
        outer_fillet_radius: f64,
        #[serde(default)]
        flange_slope: f64,
        /// Where a sloped flange's thickness is measured, from its tip
        /// (default half the width).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        flange_thickness_at: Option<f64>,
    },
    /// An angle, its corner at the bottom left.
    Angle {
        leg_width: f64,
        leg_height: f64,
        thickness: f64,
        #[serde(default)]
        outer_fillet_radius: f64,
        #[serde(default)]
        inner_fillet_radius: f64,
        #[serde(default)]
        toe_radius: f64,
    },
    /// A rectangular or square hollow section (RHS, SHS).
    RectHollow {
        height: f64,
        width: f64,
        wall_thickness: f64,
        /// The inner corners are rounded by this less the wall thickness.
        #[serde(default)]
        outer_corner_radius: f64,
    },
    /// A circular hollow section (CHS).
    CircHollow {
        outer_diameter: f64,
        wall_thickness: f64,
    },
    /// A flat or square bar.
    Rect { width: f64, height: f64 },
    /// A round bar.
    Circle { diameter: f64 },
}

/// A catalog profile.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
pub struct Profile {
    /// `IPE200`.
    pub id: String,
    /// `IPE 200`.
    pub name: String,
    pub category: String,
    pub shape: Shape,
}

/// Every profile in the catalog.
pub fn catalog() -> &'static [Profile] {
    static CATALOG: OnceLock<Vec<Profile>> = OnceLock::new();
    CATALOG.get_or_init(|| {
        serde_json::from_str(include_str!("../data/catalog.json")).expect("catalog.json parses")
    })
}

/// A profile by its id or name, case and spaces ignored: `IPE200`, `ipe 200`,
/// `FL20x5`, `Flat 20x5`.
pub fn profile(name: &str) -> Option<&'static Profile> {
    let key = |s: &str| s.replace(' ', "").to_ascii_lowercase();
    let wanted = key(name);
    catalog()
        .iter()
        .find(|p| key(&p.id) == wanted || key(&p.name) == wanted)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_profile_is_found_by_id_and_name() {
        assert_eq!(catalog().len(), 383);
        for p in catalog() {
            assert_eq!(profile(&p.id), Some(p));
            assert_eq!(profile(&p.name.to_lowercase()), Some(p), "{}", p.name);
        }
        assert!(profile("IPE 201").is_none());
    }
}
