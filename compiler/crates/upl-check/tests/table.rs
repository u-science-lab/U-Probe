//! The signature table is in lockstep with the specification: the one-page summary, the
//! defaults table of `upl.md` section 12, and `diagnostics.md`.

use std::collections::BTreeSet;
use upl_check::builtins::{lookup, Req, BUILTINS};

fn spec(name: &str) -> String {
    let path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../spec")
        .join(name);
    std::fs::read_to_string(path).unwrap()
}

/// The backticked words of a table cell.
fn ticked(cell: &str) -> Vec<&str> {
    cell.split('`').skip(1).step_by(2).collect()
}

#[test]
fn every_builtin_of_the_one_page_summary_is_in_the_table() {
    let page = spec("one-page.md");
    let start = page.find("Functions (").expect("the functions block");
    let block = &page[start..];
    let block = &block[block.find("```").unwrap() + 3..];
    let block = &block[..block.find("```").unwrap()];
    let mut called = BTreeSet::new();
    let bytes = block.as_bytes();
    for (i, b) in bytes.iter().enumerate() {
        if *b != b'(' {
            continue;
        }
        let mut start = i;
        while start > 0 && (bytes[start - 1].is_ascii_alphanumeric() || bytes[start - 1] == b'_') {
            start -= 1;
        }
        let word = &block[start..i];
        if !word.is_empty()
            && word
                .chars()
                .all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == '_')
        {
            called.insert(word);
        }
    }
    // Declarations written as `keyword NAME(...)`.
    for record in ["conditions", "sample", "modify"] {
        assert!(block.contains(&format!("\n{record} ")), "{record}");
        called.insert(record);
    }
    // `pair(a, b)` is the form of a helix inside a `complex` declaration (`upl.md` 23), which
    // the checker reads itself: it is no function of the table.
    assert!(called.remove("pair"));
    // `abs`, `min` and `max` are the functions of a measure expression (`upl.md` 22.6),
    // which the checker of expressions reads: they are no measurement functions.
    for name in upl_syntax::parser::ARITH_FUNCTIONS {
        assert!(called.remove(name), "{name}");
    }
    assert!(called.len() >= 40, "{called:?}");
    for name in &called {
        assert!(
            lookup(name).is_some(),
            "`{name}` of one-page.md is missing from the signature table"
        );
    }
    let full = spec("upl.md");
    for sig in BUILTINS {
        assert!(
            called.contains(sig.name),
            "`{}` is not in one-page.md",
            sig.name
        );
        assert!(
            full.contains(&format!("`{}", sig.name)),
            "`{}` is not in upl.md",
            sig.name
        );
        for p in sig.params.iter().filter(|p| !p.positional) {
            assert!(
                block.contains(p.name),
                "`{}` of `{}` is not in one-page.md",
                p.name,
                sig.name
            );
        }
    }
}

#[test]
fn defaults_match_section_12() {
    let full = spec("upl.md");
    let section = &full[full.find("## 12. Defaults").unwrap()..full.find("## 13.").unwrap()];
    let mut seen = BTreeSet::new();
    for row in section.lines().filter(|l| l.starts_with("| `")) {
        let cells: Vec<&str> = row.split('|').map(str::trim).collect();
        let (functions, params, defaults) = (ticked(cells[1]), ticked(cells[2]), ticked(cells[3]));
        for function in &functions {
            let sig = lookup(function).unwrap_or_else(|| panic!("`{function}` of section 12"));
            for (i, name) in params.iter().enumerate() {
                let p = sig
                    .param(name)
                    .unwrap_or_else(|| panic!("`{function}` has no `{name}`"));
                match p.req {
                    Req::Default(text) => {
                        let expected = defaults.get(i).or(defaults.first()).copied();
                        assert_eq!(Some(text), expected, "default of `{function}({name}:)`");
                    }
                    Req::DefaultNumericMeasures => {
                        assert!(cells[3].starts_with("every numeric measurement"))
                    }
                    _ => panic!(
                        "`{function}({name}:)` has a default in section 12 but not in the table"
                    ),
                }
                seen.insert((sig.name, p.name));
            }
        }
    }
    let table: BTreeSet<(&str, &str)> = BUILTINS
        .iter()
        .flat_map(|s| s.params.iter().map(move |p| (s.name, p)))
        .filter(|(_, p)| matches!(p.req, Req::Default(_) | Req::DefaultNumericMeasures))
        .map(|(s, p)| (s, p.name))
        .collect();
    assert_eq!(seen, table, "left: section 12, right: signature table");
    assert!(table.len() >= 30);
}

#[test]
fn every_default_is_a_valid_value_of_its_parameter() {
    // A protocol that calls every function with a default and writes none of them.
    let src = r#"protocol p reference r targets { region "chr1:1-900" }
        conditions c(temperature: 37 C, sodium: 300 mM, probe: 1 nM)
        sample s(file: "f", ids: ["a"], value: "v", min_value: 1)
        site = windows(genome(), length: 30 nt)
        oligo o = rc(site)
        modify o(internal: [phosphorothioate(after: every(3))])
        measure t = tm(o, at: c)
        measure h = max_homopolymer(site)
        measure k = kmer_count(site)
        measure g = mapped_genes(site, method: local, strand: sense, exempt: copies(), expression: s)
        measure m = mapped_sites(site)
        measure od = offtarget_dg(o, at: c)
        measure ol = offtarget_load(o, at: c)
        measure sp = specificity(o, at: c, target: rna, scope: transcriptome, expression: s)
        select {
          avoid_clusters(m, on_target: {"chr1:1-900": ["chr1:1-900"]})
          cross_hybridization(oligos: [o])
          dimer_limit(oligos: [o], at: c)
          offtarget_pool(ol)
          take_uniform(3, by: {t: 1}, seed: 1)
        }
        emit o"#;
    let a = upl_check::analyze(src);
    assert!(a.diagnostics.is_empty(), "{:#?}", a.diagnostics);
    let explicit = upl_check::format_explicit(src).unwrap();
    for sig in BUILTINS {
        for p in sig.params {
            if let Req::Default(text) = p.req {
                let written = format!("{}: {text}", p.name);
                let covered = explicit.contains(&written);
                let elsewhere = matches!(sig.name, "mrna" | "cds" | "utr" | "isoform_coverage");
                assert!(
                    covered || elsewhere,
                    "`{written}` of `{}` is not in:\n{explicit}",
                    sig.name
                );
            }
        }
    }
    let b = upl_check::analyze(&explicit);
    assert!(b.diagnostics.is_empty(), "{:#?}\n{explicit}", b.diagnostics);
    assert!(
        explicit.contains("columns: [t, h, k, g, m, od, ol, sp]"),
        "{explicit}"
    );
    assert!(
        explicit.contains("stats: [count, mean, std, min, max]"),
        "{explicit}"
    );
}

#[test]
fn every_code_is_documented() {
    let doc = spec("diagnostics.md");
    let mut codes = BTreeSet::new();
    for (code, title) in upl_check::codes::ALL {
        assert!(codes.insert(code), "{code} is defined twice");
        assert!(!title.is_empty());
        assert!(
            doc.contains(&format!("| `{code}` |")),
            "{code} is not in diagnostics.md"
        );
        assert!(
            !upl_syntax::codes::ALL.iter().any(|(c, _)| c == code),
            "{code} belongs to upl-syntax"
        );
    }
}
