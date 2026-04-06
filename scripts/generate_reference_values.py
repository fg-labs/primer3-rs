#!/usr/bin/env python3
"""Generate reference values from primer3-py for cross-validation with primer3-rs.

Outputs a JSON file that the Rust integration tests read to validate agreement.
Requires: pip install primer3-py

Usage:
    python scripts/generate_reference_values.py > primer3/tests/reference_values.json
    python scripts/generate_reference_values.py --check primer3/tests/reference_values.json
"""

import argparse
import json
import math
import sys

import primer3


def tm_tests():
    """Tm calculations across methods, salt corrections, and conditions."""
    cases = []

    # Basic sequences with default params
    basic_seqs = [
        ("M13_forward", "GTAAAACGACGGCCAGT"),
        ("M13_reverse", "CAGGAAACAGCTATGAC"),
        ("T7_promoter", "TAATACGACTCACTATAGGG"),
        ("SP6_promoter", "ATTTAGGTGACACTATAG"),
        ("GC_rich_20mer", "GCGCGCGCGCGCGCGCGCGC"),
        ("AT_rich_19mer", "AAAAAAAAAAAAAAAAAAA"),
        ("balanced_20mer", "ATCGATCGATCGATCGATCG"),
        ("short_10mer", "ATCGATCGAT"),
        ("long_40mer", "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG"),
    ]

    for name, seq in basic_seqs:
        tm = primer3.calc_tm(seq)
        cases.append({"name": name, "seq": seq, "params": "default", "expected_tm": tm})

    # Tm method x salt correction combinations
    # Note: primer3-py only exposes breslauer and santalucia Tm methods
    # (santalucia_2004 is not available in primer3-py)
    tm_methods = [
        ("breslauer", "breslauer"),
        ("santalucia", "santalucia"),
    ]
    salt_methods = [
        ("schildkraut", "schildkraut"),
        ("santalucia", "santalucia"),
        ("owczarzy", "owczarzy"),
    ]

    test_seq = "GTAAAACGACGGCCAGT"
    for tm_name, tm_method in tm_methods:
        for salt_name, salt_method in salt_methods:
            tm = primer3.calc_tm(
                test_seq,
                tm_method=tm_method,
                salt_corrections_method=salt_method,
            )
            cases.append({
                "name": f"method_{tm_name}_salt_{salt_name}",
                "seq": test_seq,
                "params": {"tm_method": tm_name, "salt_correction": salt_name},
                "expected_tm": tm,
            })

    # Custom salt/buffer concentrations
    custom_conditions = [
        ("high_mv", {"mv_conc": 200.0}),
        ("low_mv", {"mv_conc": 10.0}),
        ("high_dv", {"dv_conc": 5.0}),
        ("high_dntp", {"dntp_conc": 2.0}),
        ("high_dna", {"dna_conc": 500.0}),
        ("dmso_5pct", {"dmso_conc": 5.0, "dmso_fact": 0.6}),
        ("formamide_1M", {"formamide_conc": 1.0}),
        ("combined", {"mv_conc": 100.0, "dv_conc": 3.0, "dntp_conc": 1.0, "dna_conc": 200.0}),
    ]

    for cond_name, kwargs in custom_conditions:
        tm = primer3.calc_tm(test_seq, **kwargs)
        cases.append({
            "name": f"conditions_{cond_name}",
            "seq": test_seq,
            "params": {"conditions": kwargs},
            "expected_tm": tm,
        })

    return cases


def thermo_tests():
    """Hairpin, homodimer, heterodimer, and end stability calculations."""
    cases = []

    # Hairpin tests
    hairpin_seqs = [
        ("strong_hairpin", "CCCCCATCCGATCAGGGGG"),
        ("palindrome", "AATTAATTAATT"),
        ("no_structure", "AAAAAAAAAA"),
        ("gc_hairpin", "GCGCGCATATATGCGCGC"),
    ]
    for name, seq in hairpin_seqs:
        r = primer3.calc_hairpin(seq)
        cases.append({
            "type": "hairpin",
            "name": name,
            "seq1": seq,
            "expected": {
                "structure_found": r.structure_found,
                "tm": r.tm, "dg": r.dg, "dh": r.dh, "ds": r.ds,
            },
        })

    # Hairpin with structure output
    r = primer3.calc_hairpin("CCCCCATCCGATCAGGGGG", output_structure=True)
    cases.append({
        "type": "hairpin_structure",
        "name": "strong_hairpin_with_structure",
        "seq1": "CCCCCATCCGATCAGGGGG",
        "expected": {
            "structure_found": r.structure_found,
            "tm": r.tm, "dg": r.dg, "dh": r.dh, "ds": r.ds,
            "ascii_structure": r.ascii_structure,
        },
    })

    # Hairpin with custom conditions
    r = primer3.calc_hairpin(
        "CCCCCATCCGATCAGGGGG",
        mv_conc=100.0,
        dv_conc=3.0,
        temp_c=25.0,
    )
    cases.append({
        "type": "hairpin",
        "name": "custom_conditions",
        "seq1": "CCCCCATCCGATCAGGGGG",
        "params": {"mv_conc": 100.0, "dv_conc": 3.0, "temp_c": 25.0},
        "expected": {
            "structure_found": r.structure_found,
            "tm": r.tm, "dg": r.dg, "dh": r.dh, "ds": r.ds,
        },
    })

    # Homodimer tests
    homodimer_seqs = [
        ("self_comp", "AGTCTAGTCTATCGATCG"),
        ("poly_a", "AAAAAAAAAA"),
        ("gc_rich", "GCGCGCGCGCGCGCGCGCGC"),
        ("no_dimer", "ATCGATCGAT"),
    ]
    for name, seq in homodimer_seqs:
        r = primer3.calc_homodimer(seq)
        cases.append({
            "type": "homodimer",
            "name": name,
            "seq1": seq,
            "expected": {
                "structure_found": r.structure_found,
                "tm": r.tm, "dg": r.dg, "dh": r.dh, "ds": r.ds,
            },
        })

    # Heterodimer tests
    heterodimer_pairs = [
        ("comp_10", "AAAAAAAAAA", "TTTTTTTTTT"),
        ("partial_comp", "ATCGATCGATCG", "CGATCGATCGAT"),
        ("no_comp", "AAAAAAAAAA", "AAAAAAAAAA"),
        ("gc_at_mix", "GCGCGCGCGC", "ATATATATAT"),
    ]
    for name, seq1, seq2 in heterodimer_pairs:
        r = primer3.calc_heterodimer(seq1, seq2)
        cases.append({
            "type": "heterodimer",
            "name": name,
            "seq1": seq1,
            "seq2": seq2,
            "expected": {
                "structure_found": r.structure_found,
                "tm": r.tm, "dg": r.dg, "dh": r.dh, "ds": r.ds,
            },
        })

    # End stability tests
    end_stability_pairs = [
        ("at_end", "AGCTATTTTTTTTTTT", "CATGATTTTTTTTTTTTTT"),
        ("gc_end", "AGCTAGCGCGCGCGCG", "CATGATGCGCGCGCGCGCG"),
        ("mixed", "ATCGATCGATCG", "CGATCGATCGAT"),
    ]
    for name, seq1, seq2 in end_stability_pairs:
        r = primer3.calc_end_stability(seq1, seq2)
        cases.append({
            "type": "end_stability",
            "name": name,
            "seq1": seq1,
            "seq2": seq2,
            "expected": {
                "structure_found": r.structure_found,
                "tm": r.tm, "dg": r.dg, "dh": r.dh, "ds": r.ds,
            },
        })

    return cases


def design_tests():
    """Primer design with various settings and sequence configurations."""
    cases = []

    template = (
        "GCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCGGGTACCGAGCTCGA"
        "ATTCGTAATCATGGTCATAGCTGTTTCCTGTGTGAAATTGTTATCCGCTCA"
        "CAATTCCACACAACATACGAGCCGGAAGCATAAAGTGTAAAGCCTGGGGTGC"
        "CTAATGAGTGAGCTAACTCACATTAATTGCGTTGCGCTCACTGCCCGCTTT"
        "CCAGTCGGGAAACCTGTCGTGCCAGCTGCATTAATGAATCGGCCAACGCGC"
        "GGGGAGAGGCGGTTTGCGTATTGGGCGCTCTTCCGCTTCCTCGCTCACTGA"
        "CTCGCTGCGCTCGGTCGTTCGGCTGCGGCGAGCGGTATCAGCTCACTCAAA"
        "GGCGGTAATACGGTTATCCACAGAATCAGGGGATAACGCAGGAAAGAACATG"
        "TGAGCAAAAGGCCAGCAAAAGGCCAGGAACCGTAAAAAGGCCGCGTTGCTGG"
        "CGTTTTTCCATAGGCTCCGCCCCCCTGACGAGCATCACAAAAATCGACGCTC"
    )

    # Test 1: Basic design (same as existing validation)
    result = primer3.design_primers(
        {
            "SEQUENCE_ID": "pUC19_fragment",
            "SEQUENCE_TEMPLATE": template,
            "SEQUENCE_TARGET": [200, 50],
        },
        {
            "PRIMER_OPT_TM": 60.0,
            "PRIMER_MIN_TM": 57.0,
            "PRIMER_MAX_TM": 63.0,
            "PRIMER_PRODUCT_SIZE_RANGE": [[75, 300]],
            "PRIMER_NUM_RETURN": 5,
        },
    )
    pairs = []
    for i in range(result.get("PRIMER_PAIR_NUM_RETURNED", 0)):
        pairs.append({
            "left_seq": result[f"PRIMER_LEFT_{i}_SEQUENCE"],
            "right_seq": result[f"PRIMER_RIGHT_{i}_SEQUENCE"],
            "left_tm": result[f"PRIMER_LEFT_{i}_TM"],
            "right_tm": result[f"PRIMER_RIGHT_{i}_TM"],
            "left_pos": list(result[f"PRIMER_LEFT_{i}"]),
            "right_pos": list(result[f"PRIMER_RIGHT_{i}"]),
            "product_size": result[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"],
            "pair_penalty": result[f"PRIMER_PAIR_{i}_PENALTY"],
        })
    cases.append({
        "name": "basic_design",
        "num_pairs": result.get("PRIMER_PAIR_NUM_RETURNED", 0),
        "pairs": pairs,
    })

    # Test 2: Pick left primer only
    result = primer3.design_primers(
        {
            "SEQUENCE_TEMPLATE": template,
            "SEQUENCE_TARGET": [200, 50],
        },
        {
            "PRIMER_TASK": "pick_left_only",
            "PRIMER_PICK_LEFT_PRIMER": 1,
            "PRIMER_PICK_RIGHT_PRIMER": 0,
            "PRIMER_OPT_TM": 60.0,
            "PRIMER_MIN_TM": 57.0,
            "PRIMER_MAX_TM": 63.0,
            "PRIMER_PRODUCT_SIZE_RANGE": [[75, 300]],
            "PRIMER_NUM_RETURN": 3,
        },
    )
    left_primers = []
    for i in range(result.get("PRIMER_LEFT_NUM_RETURNED", 0)):
        left_primers.append({
            "seq": result[f"PRIMER_LEFT_{i}_SEQUENCE"],
            "tm": result[f"PRIMER_LEFT_{i}_TM"],
            "pos": list(result[f"PRIMER_LEFT_{i}"]),
            "gc": result[f"PRIMER_LEFT_{i}_GC_PERCENT"],
        })
    cases.append({
        "name": "pick_left_only",
        "num_left": result.get("PRIMER_LEFT_NUM_RETURNED", 0),
        "left_primers": left_primers,
    })

    # Test 3: Pick right primer only
    result = primer3.design_primers(
        {
            "SEQUENCE_TEMPLATE": template,
            "SEQUENCE_TARGET": [200, 50],
        },
        {
            "PRIMER_TASK": "pick_right_only",
            "PRIMER_PICK_LEFT_PRIMER": 0,
            "PRIMER_PICK_RIGHT_PRIMER": 1,
            "PRIMER_OPT_TM": 60.0,
            "PRIMER_MIN_TM": 57.0,
            "PRIMER_MAX_TM": 63.0,
            "PRIMER_PRODUCT_SIZE_RANGE": [[75, 300]],
            "PRIMER_NUM_RETURN": 3,
        },
    )
    right_primers = []
    for i in range(result.get("PRIMER_RIGHT_NUM_RETURNED", 0)):
        right_primers.append({
            "seq": result[f"PRIMER_RIGHT_{i}_SEQUENCE"],
            "tm": result[f"PRIMER_RIGHT_{i}_TM"],
            "pos": list(result[f"PRIMER_RIGHT_{i}"]),
            "gc": result[f"PRIMER_RIGHT_{i}_GC_PERCENT"],
        })
    cases.append({
        "name": "pick_right_only",
        "num_right": result.get("PRIMER_RIGHT_NUM_RETURNED", 0),
        "right_primers": right_primers,
    })

    # Test 4: Design with excluded region
    result = primer3.design_primers(
        {
            "SEQUENCE_TEMPLATE": template,
            "SEQUENCE_TARGET": [200, 50],
            "SEQUENCE_EXCLUDED_REGION": [[100, 40]],
        },
        {
            "PRIMER_OPT_TM": 60.0,
            "PRIMER_MIN_TM": 57.0,
            "PRIMER_MAX_TM": 63.0,
            "PRIMER_PRODUCT_SIZE_RANGE": [[75, 300]],
            "PRIMER_NUM_RETURN": 3,
        },
    )
    pairs = []
    for i in range(result.get("PRIMER_PAIR_NUM_RETURNED", 0)):
        pairs.append({
            "left_seq": result[f"PRIMER_LEFT_{i}_SEQUENCE"],
            "right_seq": result[f"PRIMER_RIGHT_{i}_SEQUENCE"],
            "left_pos": list(result[f"PRIMER_LEFT_{i}"]),
            "right_pos": list(result[f"PRIMER_RIGHT_{i}"]),
            "product_size": result[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"],
        })
    cases.append({
        "name": "excluded_region",
        "num_pairs": result.get("PRIMER_PAIR_NUM_RETURNED", 0),
        "pairs": pairs,
    })

    # Test 5: Design with included region
    result = primer3.design_primers(
        {
            "SEQUENCE_TEMPLATE": template,
            "SEQUENCE_INCLUDED_REGION": [50, 350],
        },
        {
            "PRIMER_OPT_TM": 60.0,
            "PRIMER_MIN_TM": 57.0,
            "PRIMER_MAX_TM": 63.0,
            "PRIMER_PRODUCT_SIZE_RANGE": [[75, 200]],
            "PRIMER_NUM_RETURN": 3,
        },
    )
    pairs = []
    for i in range(result.get("PRIMER_PAIR_NUM_RETURNED", 0)):
        pairs.append({
            "left_seq": result[f"PRIMER_LEFT_{i}_SEQUENCE"],
            "right_seq": result[f"PRIMER_RIGHT_{i}_SEQUENCE"],
            "left_pos": list(result[f"PRIMER_LEFT_{i}"]),
            "right_pos": list(result[f"PRIMER_RIGHT_{i}"]),
            "product_size": result[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"],
        })
    cases.append({
        "name": "included_region",
        "num_pairs": result.get("PRIMER_PAIR_NUM_RETURNED", 0),
        "pairs": pairs,
    })

    # Test 6: Tight GC constraints
    result = primer3.design_primers(
        {
            "SEQUENCE_TEMPLATE": template,
            "SEQUENCE_TARGET": [200, 50],
        },
        {
            "PRIMER_OPT_TM": 60.0,
            "PRIMER_MIN_TM": 57.0,
            "PRIMER_MAX_TM": 63.0,
            "PRIMER_MIN_GC": 45.0,
            "PRIMER_MAX_GC": 55.0,
            "PRIMER_PRODUCT_SIZE_RANGE": [[75, 300]],
            "PRIMER_NUM_RETURN": 3,
        },
    )
    pairs = []
    for i in range(result.get("PRIMER_PAIR_NUM_RETURNED", 0)):
        pairs.append({
            "left_seq": result[f"PRIMER_LEFT_{i}_SEQUENCE"],
            "right_seq": result[f"PRIMER_RIGHT_{i}_SEQUENCE"],
            "left_gc": result[f"PRIMER_LEFT_{i}_GC_PERCENT"],
            "right_gc": result[f"PRIMER_RIGHT_{i}_GC_PERCENT"],
        })
    cases.append({
        "name": "gc_constraints",
        "num_pairs": result.get("PRIMER_PAIR_NUM_RETURNED", 0),
        "pairs": pairs,
    })

    # Test 7: Check primers mode
    result = primer3.design_primers(
        {
            "SEQUENCE_TEMPLATE": template,
            "SEQUENCE_PRIMER": "CCTGGGGTGCCTAATGAGTG",
            "SEQUENCE_PRIMER_REVCOMP": "TACCGCCTTTGAGTGAGCTG",
        },
        {
            "PRIMER_TASK": "check_primers",
            "PRIMER_OPT_TM": 60.0,
            "PRIMER_MIN_TM": 57.0,
            "PRIMER_MAX_TM": 63.0,
            "PRIMER_PRODUCT_SIZE_RANGE": [[75, 300]],
        },
    )
    if result.get("PRIMER_PAIR_NUM_RETURNED", 0) > 0:
        cases.append({
            "name": "check_primers",
            "num_pairs": result["PRIMER_PAIR_NUM_RETURNED"],
            "left_tm": result["PRIMER_LEFT_0_TM"],
            "right_tm": result["PRIMER_RIGHT_0_TM"],
            "product_size": result["PRIMER_PAIR_0_PRODUCT_SIZE"],
            "pair_penalty": result["PRIMER_PAIR_0_PENALTY"],
        })

    # Test 8: Different Tm method in design
    result = primer3.design_primers(
        {
            "SEQUENCE_TEMPLATE": template,
            "SEQUENCE_TARGET": [200, 50],
        },
        {
            "PRIMER_TM_FORMULA": 0,  # breslauer
            "PRIMER_SALT_CORRECTIONS": 0,  # schildkraut
            "PRIMER_OPT_TM": 60.0,
            "PRIMER_MIN_TM": 55.0,
            "PRIMER_MAX_TM": 65.0,
            "PRIMER_PRODUCT_SIZE_RANGE": [[75, 300]],
            "PRIMER_NUM_RETURN": 3,
        },
    )
    pairs = []
    for i in range(result.get("PRIMER_PAIR_NUM_RETURNED", 0)):
        pairs.append({
            "left_seq": result[f"PRIMER_LEFT_{i}_SEQUENCE"],
            "right_seq": result[f"PRIMER_RIGHT_{i}_SEQUENCE"],
            "left_tm": result[f"PRIMER_LEFT_{i}_TM"],
            "right_tm": result[f"PRIMER_RIGHT_{i}_TM"],
            "product_size": result[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"],
        })
    cases.append({
        "name": "breslauer_schildkraut",
        "num_pairs": result.get("PRIMER_PAIR_NUM_RETURNED", 0),
        "pairs": pairs,
    })

    # Test 9: Custom primer size range
    result = primer3.design_primers(
        {
            "SEQUENCE_TEMPLATE": template,
            "SEQUENCE_TARGET": [200, 50],
        },
        {
            "PRIMER_OPT_TM": 60.0,
            "PRIMER_MIN_TM": 57.0,
            "PRIMER_MAX_TM": 63.0,
            "PRIMER_OPT_SIZE": 22,
            "PRIMER_MIN_SIZE": 20,
            "PRIMER_MAX_SIZE": 25,
            "PRIMER_PRODUCT_SIZE_RANGE": [[75, 300]],
            "PRIMER_NUM_RETURN": 3,
        },
    )
    pairs = []
    for i in range(result.get("PRIMER_PAIR_NUM_RETURNED", 0)):
        left_seq = result[f"PRIMER_LEFT_{i}_SEQUENCE"]
        right_seq = result[f"PRIMER_RIGHT_{i}_SEQUENCE"]
        pairs.append({
            "left_seq": left_seq,
            "right_seq": right_seq,
            "left_len": len(left_seq),
            "right_len": len(right_seq),
            "left_tm": result[f"PRIMER_LEFT_{i}_TM"],
            "right_tm": result[f"PRIMER_RIGHT_{i}_TM"],
        })
    cases.append({
        "name": "custom_size_range",
        "num_pairs": result.get("PRIMER_PAIR_NUM_RETURNED", 0),
        "pairs": pairs,
    })

    return cases


def _compare(path, a, b, diffs, rel_tol=1e-9, abs_tol=1e-9):
    """Recursively compare two JSON values. Floats use math.isclose; other types exact."""
    if isinstance(a, float) or isinstance(b, float):
        if not (isinstance(a, (int, float)) and isinstance(b, (int, float))):
            diffs.append(f"{path}: type mismatch ({type(a).__name__} vs {type(b).__name__})")
        elif not math.isclose(float(a), float(b), rel_tol=rel_tol, abs_tol=abs_tol):
            diffs.append(f"{path}: {a!r} != {b!r}")
    elif isinstance(a, dict) and isinstance(b, dict):
        keys = set(a) | set(b)
        for k in sorted(keys):
            if k not in a:
                diffs.append(f"{path}.{k}: missing in expected")
            elif k not in b:
                diffs.append(f"{path}.{k}: missing in actual")
            else:
                _compare(f"{path}.{k}", a[k], b[k], diffs, rel_tol, abs_tol)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            diffs.append(f"{path}: length {len(a)} != {len(b)}")
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                _compare(f"{path}[{i}]", x, y, diffs, rel_tol, abs_tol)
    else:
        if a != b:
            diffs.append(f"{path}: {a!r} != {b!r}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check",
        metavar="PATH",
        help="Compare freshly generated values against an existing reference JSON "
        "file using tolerant float comparison, instead of writing to stdout.",
    )
    args = parser.parse_args()

    data = {
        "generator": "primer3-py",
        "primer3_py_version": primer3.__version__,
        "tm_tests": tm_tests(),
        "thermo_tests": thermo_tests(),
        "design_tests": design_tests(),
    }

    if args.check:
        with open(args.check) as fh:
            expected = json.load(fh)
        # Ignore generator metadata version drift.
        for key in ("primer3_py_version",):
            expected.pop(key, None)
            data.pop(key, None)
        diffs = []
        _compare("", expected, data, diffs)
        if diffs:
            print(f"Reference values mismatch ({len(diffs)} differences):", file=sys.stderr)
            for d in diffs:
                print(f"  {d}", file=sys.stderr)
            sys.exit(1)
        print(f"Reference values match {args.check} (within tolerance)", file=sys.stderr)
        return

    json.dump(data, sys.stdout, indent=2)
    print()  # trailing newline


if __name__ == "__main__":
    main()
