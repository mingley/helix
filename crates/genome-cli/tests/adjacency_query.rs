use serde_json::{json, Value};
use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

fn fixture() -> Value {
    let classes = [
        "cds",
        "exon_outside_cds",
        "transcript_span_outside_exon",
        "outside_transcript_span",
    ];
    let states: Vec<_> = classes
        .iter()
        .flat_map(|class| [false, true].map(|masked| json!({"class": class, "masked": masked})))
        .collect();
    let names = (1..=22)
        .map(|n| format!("chr{n}"))
        .chain(["chrX", "chrY", "chrM"].map(str::to_owned));
    let mut total = vec![[0u64; 25]; 64];
    let mut chromosomes = Vec::new();
    for (i, name) in names.enumerate() {
        // Tuples are (endpoint state, base), with A,C,G,T,N numbered 0..4.
        let positions: &[(usize, usize)] = match i {
            0 => &[(0, 1), (0, 2), (1, 4), (0, 0), (0, 1)],
            1 => &[(1, 1), (1, 0), (1, 2), (1, 2)],
            _ => &[(0, 0)],
        };
        let mut counts = vec![[0u64; 25]; 64];
        for pair in positions.windows(2) {
            let (left, a) = pair[0];
            let (right, b) = pair[1];
            counts[8 * left + right][5 * a + b] += 1;
            total[8 * left + right][5 * a + b] += 1;
        }
        let endpoint = |(state, base): (usize, usize)| json!({"state": state, "base": base});
        chromosomes.push(json!({
            "name": name, "length": positions.len(), "counts": counts,
            "first": endpoint(positions[0]), "last": endpoint(positions[positions.len() - 1]),
        }));
    }
    json!({
        "schema_version": 1, "operation": "atlas_adjacency", "base_order": "ACGTN",
        "reference": {"format": "UCSC twoBit", "format_version": 0, "declared_assembly": "GRCh38",
            "byte_order": "big", "file_bytes": 1000, "sha256": "a".repeat(64)},
        "atlas": {"assembly": "GRCh38/hg38", "annotation": "ncbiRefSeqCurated",
            "coordinate_system": "zero-based half-open",
            "manifest_sha256": "b".repeat(64), "catalog_sha256": "c".repeat(64)},
        "state_order": states, "chromosomes": chromosomes, "total": total,
    })
}

fn invoke(report: &Path, flags: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_helix"))
        .args(["adjacency-query", "--report"])
        .arg(report)
        .args(flags)
        .output()
        .unwrap()
}

fn query(report: &Path, flags: &[&str]) -> Value {
    let output = invoke(report, flags);
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    serde_json::from_slice(&output.stdout).unwrap()
}

#[test]
fn offline_query_pools_marginals_and_retains_unknown_edges() {
    let dir = tempfile::tempdir().unwrap();
    let report = dir.path().join("counts.json");
    let input = fixture();
    let bytes = serde_json::to_vec(&input).unwrap();
    fs::write(&report, &bytes).unwrap();

    let all = query(&report, &[]);
    assert_eq!(all["physical_edges"], 7);
    assert_eq!(all["called_edges"], 5);
    assert_eq!(all["pair_counts"].as_object().unwrap().len(), 25);
    assert_eq!(all["pair_counts"]["CG"], 1);
    assert_eq!(all["pair_counts"]["GN"], 1);
    assert!(all["called_pair"].is_null());
    assert_eq!(all["atlas"], input["atlas"]);
    assert_eq!(all["reference"], input["reference"]);
    assert_eq!(all["report_sha256"], genome_data::sha256(&bytes));

    let cg = query(&report, &["--pair", "CG"]);
    assert_eq!(cg["pair_counts"], json!({"CG": 1}));
    assert_eq!(
        cg["called_pair"],
        json!({"observed":1, "left_marginal":2, "right_marginal":3,
               "observed_expected":{"numerator":"5","denominator":"6"}})
    );
    let masked = query(&report, &["--chromosome", "chr2", "--pair", "CG"]);
    assert_eq!(
        masked["called_pair"]["observed_expected"],
        json!({"numerator":"0","denominator":"1"})
    );

    let unknown = query(
        &report,
        &[
            "--left",
            "cds/unmasked",
            "--right",
            "cds/masked",
            "--pair",
            "GN",
        ],
    );
    assert_eq!(unknown["physical_edges"], 1);
    assert_eq!(unknown["called_edges"], 0);
    assert_eq!(unknown["pair_counts"], json!({"GN":1}));
    assert!(unknown["called_pair"].is_null());
    assert_eq!(unknown["filters"]["right"], "cds/masked");

    let single = query(&report, &["--chromosome", "chr3", "--pair", "AA"]);
    assert_eq!(single["physical_edges"], 0);
    assert_eq!(single["called_pair"]["observed"], 0);
    assert!(single["called_pair"]["observed_expected"].is_null());
}

#[test]
fn offline_query_rejects_invalid_filters_and_matrices() {
    let dir = tempfile::tempdir().unwrap();
    let report = dir.path().join("counts.json");
    let mut input = fixture();
    fs::write(&report, serde_json::to_vec(&input).unwrap()).unwrap();
    for flags in [
        ["--pair", "A"],
        ["--pair", "RZ"],
        ["--left", "cds"],
        ["--right", "missing/masked"],
        ["--chromosome", "chrZ"],
    ] {
        let output = invoke(&report, &flags);
        assert!(!output.status.success());
        assert!(output.stdout.is_empty());
    }
    input["total"].as_array_mut().unwrap().pop();
    fs::write(&report, serde_json::to_vec(&input).unwrap()).unwrap();
    assert!(!invoke(&report, &[]).status.success());
}
