//! Design primers for a template sequence with a target region.

fn main() {
    // pUC19 fragment (~500bp)
    let template = "\
        GCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCGGGTACCGAGCTCGA\
        ATTCGTAATCATGGTCATAGCTGTTTCCTGTGTGAAATTGTTATCCGCTCA\
        CAATTCCACACAACATACGAGCCGGAAGCATAAAGTGTAAAGCCTGGGGTGC\
        CTAATGAGTGAGCTAACTCACATTAATTGCGTTGCGCTCACTGCCCGCTTT\
        CCAGTCGGGAAACCTGTCGTGCCAGCTGCATTAATGAATCGGCCAACGCGC\
        GGGGAGAGGCGGTTTGCGTATTGGGCGCTCTTCCGCTTCCTCGCTCACTGA\
        CTCGCTGCGCTCGGTCGTTCGGCTGCGGCGAGCGGTATCAGCTCACTCAAA\
        GGCGGTAATACGGTTATCCACAGAATCAGGGGATAACGCAGGAAAGAACATG\
        TGAGCAAAAGGCCAGCAAAAGGCCAGGAACCGTAAAAAGGCCGCGTTGCTGG\
        CGTTTTTCCATAGGCTCCGCCCCCCTGACGAGCATCACAAAAATCGACGCTC";

    let seq_args = primer3::SequenceArgs::builder()
        .sequence_id("pUC19_fragment")
        .sequence(template)
        .target(200, 50) // target region at position 200, 50bp long
        .build()
        .unwrap();

    let settings = primer3::PrimerSettings::builder()
        .primer_opt_tm(60.0)
        .primer_min_tm(57.0)
        .primer_max_tm(63.0)
        .product_size_range(75, 300)
        .num_return(5)
        .build()
        .unwrap();

    let result = primer3::design_primers(&seq_args, &settings, None, None).unwrap();

    println!("Found {} primer pairs\n", result.num_pairs());

    for (i, pair) in result.pairs().iter().enumerate() {
        let left = pair.left();
        let right = pair.right();
        let left_range = left.position_on_template();
        let right_range = right.position_on_template();

        println!("Pair {i}:");
        println!(
            "  Left:  {} ({}..{}, Tm={:.1}C, GC={:.0}%)",
            left.sequence(),
            left_range.start,
            left_range.end,
            left.tm(),
            left.gc_content(),
        );
        println!(
            "  Right: {} ({}..{}, Tm={:.1}C, GC={:.0}%)",
            right.sequence(),
            right_range.start,
            right_range.end,
            right.tm(),
            right.gc_content(),
        );
        println!("  Product: {}bp, penalty={:.3}", pair.product_size(), pair.pair_penalty(),);
        println!();
    }
}
