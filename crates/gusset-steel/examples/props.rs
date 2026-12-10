//! Prints each named profile's section properties in cm units:
//! `cargo run -p gusset-steel --example props -- IPE200 UPN200`.

use gusset_steel::catalog::profile;
use gusset_steel::section::section;

fn main() {
    for name in std::env::args().skip(1) {
        let Some(p) = profile(&name) else {
            eprintln!("{name}: not in the catalog");
            continue;
        };
        let s = section(&p.shape).props();
        println!(
            "{}: A {:.2} cm2, Iy {:.1} cm4, Iz {:.1} cm4, centroid [{:.2}, {:.2}] mm, {:.2} kg/m, {:.3} m2/m",
            p.name,
            s.area / 1e2,
            s.i_x / 1e4,
            s.i_y / 1e4,
            s.centroid[0],
            s.centroid[1],
            s.area * 7.85e-3,
            s.perimeter / 1e3
        );
    }
}
