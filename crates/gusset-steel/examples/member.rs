//! Writes a member's STEP and prints its exact mass:
//! `cargo run -p gusset-steel --example member -- "IPE 200" 6000 ipe200.stp`.

use gusset_steel::member::{exact_mass, step, MemberSpec, ProfileRef};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [profile, length, out] = &args[..] else {
        eprintln!("usage: member <profile> <length mm> <out.stp>");
        std::process::exit(2);
    };
    let spec = MemberSpec {
        id: profile.replace(' ', ""),
        profile: ProfileRef::Name(profile.clone()),
        length: length.parse().expect("a length in mm"),
    };
    let m = exact_mass(&spec).unwrap_or_else(|e| panic!("{e}"));
    std::fs::write(out, step(&spec).unwrap_or_else(|e| panic!("{e}"))).expect("written");
    println!(
        "{}: volume {:.1} mm3 ({:.2} kg at 7850 kg/m3), area {:.1} mm2, centre {:?}",
        spec.id,
        m.volume,
        m.volume * 7.85e-6,
        m.area,
        m.center_of_mass
    );
}
