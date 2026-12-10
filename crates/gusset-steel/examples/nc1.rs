//! Prints a member's NC1 file and cut list row:
//! `cargo run -p gusset-steel --example nc1 -- member.json`.

use gusset_steel::member::MemberSpec;
use gusset_steel::nc1::{cut_row, nc1, NcHeader};

fn main() {
    let file = std::env::args().nth(1).expect("usage: nc1 <member.json>");
    let text = std::fs::read_to_string(file).expect("a readable member.json");
    let spec: MemberSpec = serde_json::from_str(&text).unwrap_or_else(|e| panic!("{e}"));
    let header = NcHeader {
        piece: spec.id.clone(),
        quantity: 1,
        ..Default::default()
    };
    print!("{}", nc1(&spec, &header).unwrap_or_else(|e| panic!("{e}")));
    println!("{:?}", cut_row(&spec).unwrap_or_else(|e| panic!("{e}")));
}
