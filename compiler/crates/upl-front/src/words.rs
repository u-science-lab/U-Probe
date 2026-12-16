//! Messages of the shared stages in the words of the YAML protocol.

use upl_migrate::PyColumns;

/// UPL terms with a direct YAML counterpart, replaced in this order.
const WORDS: &[(&str, &str)] = &[
    ("`require` statement", "filter (`post_process.filters`)"),
    ("`require`", "filter (`post_process.filters`)"),
    ("a requirement", "a filter"),
    ("requirement", "filter"),
    ("`select` block", "`post_process` section"),
    ("`select` step", "`post_process` step"),
    ("select step", "`post_process` step"),
    ("`select`", "`post_process`"),
    ("`summary(columns:)`", "`summary.attributes`"),
    ("`emit`", "`probes`"),
    ("`targets` block", "`targets` list"),
    ("`reference`", "`genome`"),
    ("`reference ", "`genome: "),
    ("reference `", "genome `"),
    (
        "is not in the registry",
        "is not in the genome configuration",
    ),
    ("reference registry", "genome configuration (genomes.yaml)"),
    ("`site`", "`target_region`"),
    ("`windows(", "`extracts.target_region` (`windows("),
    ("`take_evenly`", "`equal_space`"),
    ("`take_uniform`", "`homogeneity`"),
    ("`spacing`", "`remove_overlap`"),
    ("`pool_limit`", "`off_target_pool`"),
    ("`avoid_clusters`", "`avoid_otp`"),
    ("`order`", "`sorts`"),
    ("`conditions`", "`hybridization`"),
    ("`sample`", "`gene_expression`"),
    ("`spread`", "`difference`"),
    ("measurements", "attributes"),
    ("measurement", "attribute"),
    ("a `measure`", "an attribute"),
    ("`measure`", "`attributes` entry"),
    ("oligos", "probes"),
    ("oligo", "probe"),
    ("`index`", "`probe_index`"),
    ("`table`", "`encoding`"),
];

/// `message` with UPL terms replaced by their YAML counterparts and the names the
/// translation changed written as the YAML has them.
pub fn yaml_words(message: &str, columns: &PyColumns) -> String {
    let mut out = message.to_string();
    // An inline reference has no YAML counterpart: its hint goes.
    if let Some(at) = out.find(upl_exec::bind::INLINE_HINT) {
        let rest = &out[at + upl_exec::bind::INLINE_HINT.len()..];
        let end = rest
            .strip_prefix('`')
            .and_then(|r| r.find('`'))
            .map_or(rest.len(), |i| i + 2);
        out.replace_range(at..at + upl_exec::bind::INLINE_HINT.len() + end, "");
    }
    for (from, to) in WORDS {
        out = out.replace(from, to);
    }
    for (py, upl) in columns.probes.iter().chain(&columns.attributes) {
        if py != upl {
            out = out.replace(&format!("`{upl}`"), &format!("`{py}`"));
        }
    }
    for (py, upl) in &columns.layout {
        out = out.replace(&format!("`site.{upl}`"), &format!("`target_parts.{py}`"));
    }
    out
}
