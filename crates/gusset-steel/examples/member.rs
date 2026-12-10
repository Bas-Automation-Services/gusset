//! Writes a member's STEP and prints its exact mass, from a member.json or
//! a profile and length (square ends):
//! `cargo run -p gusset-steel --example member -- member.json out.stp`
//! `cargo run -p gusset-steel --example member -- "IPE 200" 6000 out.stp`.

use gusset_steel::member::{exact_mass, step, MemberSpec, ProfileRef};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (spec, out) = match &args[..] {
        [file, out] => {
            let text = std::fs::read_to_string(file).expect("a readable member.json");
            let spec: MemberSpec = serde_json::from_str(&text).unwrap_or_else(|e| panic!("{e}"));
            (spec, out)
        }
        [profile, length, out] => (
            MemberSpec {
                id: profile.replace(' ', ""),
                profile: ProfileRef::Name(profile.clone()),
                length: length.parse().expect("a length in mm"),
                start_cut: None,
                end_cut: None,
                holes: Vec::new(),
                notches: Vec::new(),
                rolled: None,
            },
            out,
        ),
        _ => {
            eprintln!("usage: member <member.json> <out.stp> | <profile> <length mm> <out.stp>");
            std::process::exit(2);
        }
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
