//! Shared configuration reader for generate-readouts and YAML migration.
use crate::yaml::{self, Node};
use upl_code::orthogonal::{preset, Request};

fn count_of(n: &Node, what: &str) -> Result<usize, String> {
    match n.as_int() {
        Some(i) if i >= 1 => Ok(i as usize),
        _ => Err(format!(
            "barcode_generation.{what} must be a whole number of at least 1"
        )),
    }
}

/// The request of a 0.7.0 `barcode_generation` block (`spec/encoding.md` 11). `gc_limits` are
/// percentages: `[lo, hi]` becomes the fractions `lo / 100`, `hi / 100`, whose counts are
/// `floor(lo / 100 * length)` and `ceil(hi / 100 * length)` as in 0.7.0.
pub fn from_config(text: &str) -> Result<Request, String> {
    let root = yaml::parse(text).map_err(|e| format!("line {}: {}", e.line, e.message))?;
    let Some(bg) = root
        .get("barcode_generation")
        .filter(|b| b.as_map().is_some())
    else {
        return Err("the YAML has no `barcode_generation` mapping".into());
    };

    for (key, k, _) in bg.entries() {
        if ![
            "strategy",
            "num_barcodes",
            "length",
            "alphabet",
            "gc_limits",
            "prevent_patterns",
            "k_constraint",
            "library_name",
            "name",
        ]
        .contains(&key.as_str())
        {
            eprintln!(
                "warning: line {}: barcode_generation.{key} is not read by 0.7.0 and is ignored",
                k.line
            );
        }
    }
    let r = request(bg)?;
    if r.gc.is_some() && bg.get("strategy").and_then(Node::as_str) == Some("max_size") {
        eprintln!("note: barcode_generation.gc_limits: 0.7.0 ignored the GC limits with max_size; they apply here");
    }
    Ok(r)
}

fn request(bg: &Node) -> Result<Request, String> {
    let strategy = bg
        .get("strategy")
        .and_then(Node::as_str)
        .unwrap_or("max_orthogonality")
        .to_string();
    let count = bg
        .get("num_barcodes")
        .filter(|n| !n.is_null())
        .map(|n| count_of(n, "num_barcodes"))
        .transpose()?;
    let length = bg
        .get("length")
        .filter(|n| !n.is_null())
        .map(|n| count_of(n, "length"))
        .transpose()?;
    let k = bg
        .get("k_constraint")
        .filter(|n| !n.is_null())
        .map(|n| count_of(n, "k_constraint"))
        .transpose()?;
    let alphabet = match bg.get("alphabet").filter(|n| !n.is_null()) {
        None => "ACT".to_string(),
        Some(a) => a
            .as_str()
            .ok_or("barcode_generation.alphabet must be a string such as ACT")?
            .to_string(),
    };
    let gc = match bg.get("gc_limits").filter(|n| !n.is_null()) {
        None => None,
        Some(g) => match g
            .as_seq()
            .map(|s| s.iter().map(Node::as_number).collect::<Vec<_>>())
        {
            Some(v) if v.len() == 2 && v.iter().all(Option::is_some) => {
                // 0.7.0 read them with int().
                let lo = v[0].unwrap().trunc();
                let hi = v[1].unwrap().trunc();
                if !(0.0..=100.0).contains(&lo) || !(0.0..=100.0).contains(&hi) || lo > hi {
                    return Err("barcode_generation.gc_limits must be [low, high] percentages from 0 to 100".into());
                }
                Some((lo / 100.0, hi / 100.0))
            }
            _ => {
                return Err("barcode_generation.gc_limits must be a two-element list".into());
            }
        },
    };
    let forbid: Vec<String> = match bg.get("prevent_patterns").filter(|n| !n.is_null()) {
        None => Vec::new(),
        Some(p) => p
            .as_seq()
            .ok_or("barcode_generation.prevent_patterns must be a list")?
            .iter()
            .map(Node::key_text)
            .map(|s| s.trim().to_string())
            .filter(|s| !s.is_empty())
            .collect(),
    };
    match strategy.as_str() {
        "max_orthogonality" => {
            let (Some(count), Some(length)) = (count, length) else {
                return Err("strategy max_orthogonality needs num_barcodes and length".into());
            };
            Ok(Request {
                count: Some(count),
                length,
                alphabet,
                k: None,
                gc,
                forbid,
                rc_free: true,
            })
        }
        "max_size" => {
            let (Some(k), Some(length)) = (k, length) else {
                return Err("strategy max_size needs k_constraint and length".into());
            };
            Ok(Request {
                count,
                length,
                alphabet,
                k: Some(k),
                gc,
                forbid,
                rc_free: true,
            })
        }
        "pcr" | "sequencing" => preset(&strategy, count, length),
        "precomputed" => Err(
            "strategy precomputed was not implemented in 0.7.0; the standard library has the published readouts (`import merfish_moffitt2016 from \"std:encoding\"`)".into(),
        ),
        other => Err(format!(
            "unknown strategy `{other}` (max_orthogonality, max_size, pcr, sequencing)"
        )),
    }
}

pub(crate) fn declaration(b: &Node, name: &str) -> Result<String, String> {
    use crate::migrate::quote;
    let r = request(b)?;
    let mut args = Vec::new();
    if let Some(n) = r.count {
        args.push(format!("count: {n}"));
    }
    if let Some(k) = r.k {
        args.push(format!("k: {k}"));
    }
    match b.get("strategy").and_then(Node::as_str) {
        Some(p @ ("pcr" | "sequencing")) => args.push(format!("preset: {p}")),
        _ => {
            args.push(format!("alphabet: {}", quote(&r.alphabet)));
            if let Some((lo, hi)) = r.gc {
                args.push(format!("gc: {lo} .. {hi}"));
            }
            if !r.forbid.is_empty() {
                args.push(format!(
                    "forbid: [{}]",
                    r.forbid
                        .iter()
                        .map(|s| quote(s))
                        .collect::<Vec<_>>()
                        .join(", ")
                ));
            }
        }
    }
    args.push(format!("length: {} nt", r.length));

    Ok(format!(
        "table {name} = orthogonal({}) as readout",
        args.join(", ")
    ))
}
