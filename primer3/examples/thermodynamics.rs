//! Thermodynamic analysis: hairpin, homodimer, and heterodimer calculations.

fn main() {
    let seq = "CCCCCATCCGATCAGGGGG";
    println!("Sequence: {seq}\n");

    // Hairpin analysis
    let hairpin = primer3::calc_hairpin(seq).unwrap();
    println!("Hairpin:");
    println!("  Tm = {:.2} C", hairpin.tm());
    println!("  dG = {:.0} cal/mol", hairpin.dg());
    println!("  dH = {:.0} cal/mol", hairpin.dh());
    println!("  dS = {:.2} cal/mol/K", hairpin.ds());
    println!();

    // Homodimer analysis
    let homodimer = primer3::calc_homodimer(seq).unwrap();
    println!("Homodimer:");
    println!("  Tm = {:.2} C", homodimer.tm());
    println!("  dG = {:.0} cal/mol", homodimer.dg());
    println!();

    // Heterodimer analysis with a second sequence
    let seq2 = "AGTCTAGTCTATCGATCG";
    let heterodimer = primer3::calc_heterodimer(seq, seq2).unwrap();
    println!("Heterodimer ({seq} + {seq2}):");
    println!("  Tm = {:.2} C", heterodimer.tm());
    println!("  dG = {:.0} cal/mol", heterodimer.dg());
}
