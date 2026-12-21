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

/// The byte ranges of `message` that are not its own prose: a span in backquotes or in
/// double quotes (a name, a value, source text) and a file path (a word with `/` or `\`).
/// A quote without its partner opens nothing.
fn verbatim(message: &str) -> Vec<(usize, usize)> {
    let bytes = message.as_bytes();
    let mut out = Vec::new();
    let mut i = 0;
    while i < bytes.len() {
        let b = bytes[i];
        if b == b'`' || b == b'"' {
            if let Some(n) = bytes[i + 1..].iter().position(|&c| c == b) {
                out.push((i, i + n + 2));
                i += n + 2;
                continue;
            }
            i += 1;
        } else if b.is_ascii_whitespace() {
            i += 1;
        } else {
            let end = bytes[i..]
                .iter()
                .position(|c| c.is_ascii_whitespace() || *c == b'`' || *c == b'"')
                .map_or(bytes.len(), |n| i + n);
            if bytes[i..end].iter().any(|c| *c == b'/' || *c == b'\\') {
                out.push((i, end));
            }
            i = end;
        }
    }
    out
}

/// `message` with `from` replaced by `to` in its prose only (`verbatim`): a path such as
/// `runs/design-oligos/genomes.yaml` or a quoted name keeps its letters.
fn replace_in_prose(message: &str, from: &str, to: &str) -> String {
    if !message.contains(from) {
        return message.to_string();
    }
    let mut out = String::with_capacity(message.len());
    let mut at = 0;
    for (start, end) in verbatim(message) {
        out.push_str(&message[at..start].replace(from, to));
        out.push_str(&message[start..end]);
        at = end;
    }
    out.push_str(&message[at..].replace(from, to));
    out
}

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
        out = if from.contains('`') {
            // The rule names the term with its quotes: nothing else can match it.
            out.replace(from, to)
        } else {
            replace_in_prose(&out, from, to)
        };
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

#[cfg(test)]
mod tests {
    use super::*;

    fn words(message: &str) -> String {
        yaml_words(message, &PyColumns::default())
    }

    #[test]
    fn a_path_and_a_quoted_span_keep_their_letters() {
        // The term is translated in the prose; the directory `design-oligos` is not a term.
        assert_eq!(
            words(
                "no oligo left: see /work/design-oligos/out/oligo.tsv and C:\\runs\\oligos\\a.tsv"
            ),
            "no probe left: see /work/design-oligos/out/oligo.tsv and C:\\runs\\oligos\\a.tsv"
        );
        assert_eq!(
            words("genome `hg99` is not in the registry /refs/my-oligos/genomes.yaml (it has: toy)"),
            "genome `hg99` is not in the genome configuration /refs/my-oligos/genomes.yaml (it has: toy)"
        );
        // A name or a value in quotes is the user's, not a term.
        assert_eq!(
            words("the oligos of `oligo_a` and \"my oligos\" overlap"),
            "the probes of `oligo_a` and \"my oligos\" overlap"
        );
        // A rule that names the term in its quotes still applies; a lone quote opens nothing.
        assert_eq!(words("`emit` names no oligo"), "`probes` names no probe");
        assert_eq!(words("a 5` oligo"), "a 5` probe");
    }
}
