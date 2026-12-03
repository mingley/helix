//! Query retained chromosome adjacency counts with no reference download.
use anyhow::{ensure, Context, Result};
use genome_atlas::{
    adjacency::{AtlasAdjacency, CalledPairTable},
    AnnotationClass,
};
use genome_data::{sha256, twobit::PAIR_BASE_ORDER};
use serde::Deserialize;
use serde_json::{json, Value};
use std::{
    collections::BTreeMap,
    fs,
    io::{self, Write},
    path::PathBuf,
};

const QUERY_HELP: &str = "Classes are cds, exon_outside_cds, transcript_span_outside_exon and \
outside_transcript_span. MASK is masked or unmasked. Omitted filters pool counts.\n\n\
physical_edges includes all adjacent positions. called_edges counts edges with A/C/G/T at both \
ends. For a called pair AB, observed_expected is count(AB) times called_edges divided by the \
product of the left A and right B marginals. A zero marginal gives null.\n\n\
Examples\n  helix adjacency-query --pair CG\n  helix adjacency-query --chromosome chr19 \
--left cds/unmasked --right cds/unmasked --pair CG";

#[derive(clap::Args)]
#[command(after_help = QUERY_HELP)]
pub struct QueryArgs {
    /// Retained atlas-adjacency JSON. The default path is relative to the repository root.
    #[arg(long, default_value = "research/atlas-adjacency/counts.json")]
    report: PathBuf,
    /// Literal primary chromosome name (for example chr19 or chrM).
    #[arg(long)]
    chromosome: Option<String>,
    /// State of the first position in a forward pair.
    #[arg(long, value_name = "CLASS/MASK", value_parser = state_index)]
    left: Option<usize>,
    /// State of the next genomic position.
    #[arg(long, value_name = "CLASS/MASK", value_parser = state_index)]
    right: Option<usize>,
    /// One ordered pair of uppercase A/C/G/T/N. Omit to return all 25 counts.
    #[arg(long, value_name = "BASES", value_parser = pair_index)]
    pair: Option<usize>,
}

fn state_index(value: &str) -> Result<usize, String> {
    let (class, mask) = value
        .split_once('/')
        .ok_or_else(|| format!("expected CLASS/masked or CLASS/unmasked, received {value}"))?;
    let class = AnnotationClass::ALL
        .iter()
        .find(|c| c.name() == class)
        .ok_or_else(|| format!("unknown annotation class {class}"))?;
    let bit = match mask {
        "unmasked" => 0,
        "masked" => 1,
        _ => return Err(format!("unknown mask {mask}, expected masked or unmasked")),
    };
    Ok(2 * class.index() + bit)
}

fn state_label(index: usize) -> String {
    let mask = ["unmasked", "masked"][index % 2];
    format!("{}/{mask}", AnnotationClass::ALL[index / 2].name())
}

fn pair_index(value: &str) -> Result<usize, String> {
    let bases = PAIR_BASE_ORDER.as_bytes();
    let (a, b) = match value.as_bytes() {
        [a, b] => (
            bases.iter().position(|base| base == a),
            bases.iter().position(|base| base == b),
        ),
        _ => (None, None),
    };
    match (a, b) {
        (Some(a), Some(b)) => Ok(a * bases.len() + b),
        _ => Err(format!(
            "expected two uppercase A/C/G/T/N bases, received {value}"
        )),
    }
}

fn pair_label(index: usize) -> String {
    let bases = PAIR_BASE_ORDER.as_bytes();
    let a = char::from(bases[index / bases.len()]);
    let b = char::from(bases[index % bases.len()]);
    format!("{a}{b}")
}

#[derive(Deserialize)]
struct Input {
    schema_version: u32,
    operation: String,
    reference: Value,
    #[serde(flatten)]
    adjacency: AtlasAdjacency,
}

fn selected_counts(input: &AtlasAdjacency, args: &QueryArgs) -> Result<[u64; 25]> {
    let matrix = match &args.chromosome {
        Some(name) => {
            let chromosome = input
                .chromosomes
                .iter()
                .find(|c| &c.name == name)
                .with_context(|| format!("unknown primary chromosome {name}"))?;
            &chromosome.pairs.counts
        }
        None => &input.total,
    };
    let states = input.state_order.len();
    let mut pooled = [0u64; 25];
    for (row_index, row) in matrix.iter().enumerate() {
        if args.left.is_some_and(|s| s != row_index / states)
            || args.right.is_some_and(|s| s != row_index % states)
        {
            continue;
        }
        for (sum, &n) in pooled.iter_mut().zip(row) {
            *sum = sum
                .checked_add(n)
                .context("pooled pair count exceeds u64")?;
        }
    }
    Ok(pooled)
}

pub fn run(args: &QueryArgs) -> Result<()> {
    let bytes = fs::read(&args.report).with_context(|| {
        format!(
            "read {} (run from the repository root or pass --report PATH)",
            args.report.display()
        )
    })?;
    let input: Input = serde_json::from_slice(&bytes)
        .with_context(|| format!("decode adjacency report {}", args.report.display()))?;
    ensure!(
        input.schema_version == 1 && input.operation == "atlas_adjacency",
        "expected a schema v1 atlas_adjacency report"
    );
    let digest = input.reference["sha256"].as_str().unwrap_or_default();
    ensure!(
        digest.len() == 64 && digest.bytes().all(|b| b.is_ascii_hexdigit()),
        "expected a reference SHA-256 digest"
    );
    input.adjacency.validate()?;
    let counts = selected_counts(&input.adjacency, args)?;
    let edges = counts
        .iter()
        .try_fold(0u64, |sum, &n| sum.checked_add(n))
        .context("selected edge count exceeds u64")?;
    let table = CalledPairTable::new(&counts)?;
    let pair_counts: BTreeMap<_, _> = counts
        .iter()
        .enumerate()
        .filter(|(i, _)| args.pair.is_none_or(|p| p == *i))
        .map(|(i, n)| (pair_label(i), n))
        .collect();
    let called_pair = args.pair.and_then(|index| {
        let (a, b) = (index / 5, index % 5);
        if a >= 4 || b >= 4 {
            return None;
        }
        let ratio = table.ratio(a, b).map(|(n, d)| {
            json!({
                "numerator": n.to_string(),
                "denominator": d.to_string()
            })
        });
        Some(json!({
            "observed": counts[index],
            "left_marginal": table.left[a],
            "right_marginal": table.right[b],
            "observed_expected": ratio
        }))
    });
    let result = json!({
        "schema_version": 1,
        "operation": "adjacency_query",
        "report_sha256": sha256(&bytes),
        "reference": input.reference,
        "atlas": input.adjacency.atlas,
        "filters": {
            "chromosome": args.chromosome, "left": args.left.map(state_label),
            "right": args.right.map(state_label), "pair": args.pair.map(pair_label)
        },
        "physical_edges": edges,
        "called_edges": table.called_edges,
        "pair_counts": pair_counts,
        "called_pair": called_pair
    });
    let mut output = io::BufWriter::new(io::stdout().lock());
    serde_json::to_writer_pretty(&mut output, &result)?;
    output.write_all(b"\n")?;
    output.flush()?;
    Ok(())
}
