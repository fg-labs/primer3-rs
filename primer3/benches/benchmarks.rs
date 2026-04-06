use criterion::{Criterion, black_box, criterion_group, criterion_main};

fn bench_calc_tm(c: &mut Criterion) {
    c.bench_function("calc_tm (M13 forward)", |b| {
        b.iter(|| primer3::calc_tm(black_box("GTAAAACGACGGCCAGT")).unwrap());
    });

    c.bench_function("calc_tm (20bp GC-rich)", |b| {
        b.iter(|| primer3::calc_tm(black_box("GCGCGCGCGCGCGCGCGCGC")).unwrap());
    });
}

fn bench_calc_hairpin(c: &mut Criterion) {
    c.bench_function("calc_hairpin (19bp)", |b| {
        b.iter(|| primer3::calc_hairpin(black_box("CCCCCATCCGATCAGGGGG")).unwrap());
    });
}

fn bench_calc_homodimer(c: &mut Criterion) {
    c.bench_function("calc_homodimer (18bp)", |b| {
        b.iter(|| primer3::calc_homodimer(black_box("AGTCTAGTCTATCGATCG")).unwrap());
    });
}

fn bench_calc_heterodimer(c: &mut Criterion) {
    c.bench_function("calc_heterodimer (10bp+10bp)", |b| {
        b.iter(|| {
            primer3::calc_heterodimer(black_box("AAAAAAAAAA"), black_box("TTTTTTTTTT")).unwrap()
        });
    });
}

fn bench_design_primers(c: &mut Criterion) {
    let template = "GCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCGGGTACCGAGCTCGA\
        ATTCGTAATCATGGTCATAGCTGTTTCCTGTGTGAAATTGTTATCCGCTCA\
        CAATTCCACACAACATACGAGCCGGAAGCATAAAGTGTAAAGCCTGGGGTGC\
        CTAATGAGTGAGCTAACTCACATTAATTGCGTTGCGCTCACTGCCCGCTTT\
        CCAGTCGGGAAACCTGTCGTGCCAGCTGCATTAATGAATCGGCCAACGCGC\
        GGGGAGAGGCGGTTTGCGTATTGGGCGCTCTTCCGCTTCCTCGCTCACTGA\
        CTCGCTGCGCTCGGTCGTTCGGCTGCGGCGAGCGGTATCAGCTCACTCAAA\
        GGCGGTAATACGGTTATCCACAGAATCAGGGGATAACGCAGGAAAGAACATG\
        TGAGCAAAAGGCCAGCAAAAGGCCAGGAACCGTAAAAAGGCCGCGTTGCTGG\
        CGTTTTTCCATAGGCTCCGCCCCCCTGACGAGCATCACAAAAATCGACGCTC";

    let seq_args =
        primer3::SequenceArgs::builder().sequence(template).target(200, 50).build().unwrap();

    let settings = primer3::PrimerSettings::builder()
        .primer_opt_tm(60.0)
        .primer_min_tm(57.0)
        .primer_max_tm(63.0)
        .product_size_range(75, 300)
        .num_return(5)
        .build()
        .unwrap();

    c.bench_function("design_primers (500bp, 1 target)", |b| {
        b.iter(|| {
            primer3::design_primers(black_box(&seq_args), black_box(&settings), None, None).unwrap()
        });
    });
}

criterion_group!(
    benches,
    bench_calc_tm,
    bench_calc_hairpin,
    bench_calc_homodimer,
    bench_calc_heterodimer,
    bench_design_primers
);
criterion_main!(benches);
