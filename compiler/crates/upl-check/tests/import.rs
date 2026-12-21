//! Imports and libraries (`compiler/spec/import.md`): an importing protocol resolves to the
//! protocol with the declarations written in place, and every rule has its diagnostic.

use std::collections::HashMap;
use upl_check::import::{self, Loaded, Loader};
use upl_check::Analysis;

/// Files in memory; the "checksum" of a file names it.
struct Files(HashMap<String, String>);

impl Loader for Files {
    fn load(&mut self, path: &str) -> Result<Loaded, String> {
        match self.0.get(path) {
            Some(text) => Ok(Loaded {
                text: text.clone(),
                sha256: format!("sha:{path}"),
            }),
            None => Err("no such file".to_string()),
        }
    }
}

fn analyze(main: &str, files: &[(&str, &str)]) -> Analysis {
    let mut files = Files(
        files
            .iter()
            .map(|(k, v)| (k.to_string(), v.to_string()))
            .collect(),
    );
    import::analyze(main, false, "main.upl", &mut files)
}

/// The codes found, without `E0030` (the short sources of these tests have no `targets`,
/// `site` and `emit`).
fn codes(a: &Analysis) -> Vec<&'static str> {
    a.diagnostics
        .iter()
        .map(|d| d.code)
        .filter(|c| *c != "E0030")
        .collect()
}

const LIB: &str = "library lab \"shared\"
table readout(arm: seq, channel: int) {
  R1 = [\"ATCCTCCTTCAATACATCCC\", 1]
  R2 = [\"ACACTACCACCATTTCCTAT\", 2]
} from \"order 7\"
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 5 nM) from \"buffer v4\"
part spacer = \"TT\" + rc(\"AAC\")[1 .. -1]
extern nupack { measure dg(s: seq, at: conditions) -> kcal/mol }
";

/// A protocol body that reads the table, the conditions, the part and the plugin.
const BODY: &str = "
targets { sequence t = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGC\" with readout R2 }
site = windows(literal(), length: 25 nt)
oligo probe = rc(site) + spacer + readout.arm
measure probe_tm = tm(site, at: hyb)
measure probe_dg = nupack.dg(probe, at: hyb)
require probe_tm >= 37 C
require probe_dg >= -5 kcal/mol
emit probe
";

fn found(a: &Analysis) -> Vec<&upl_syntax::Diagnostic> {
    a.diagnostics.iter().filter(|d| d.code != "E0030").collect()
}

fn main_with(imports: &str) -> String {
    format!("protocol p\n{imports}\n{BODY}")
}

#[test]
fn an_import_is_the_declaration_written_in_place() {
    let imported = analyze(
        &main_with(
            "import readout, hyb from \"lab/lib.upl\"\nimport spacer, nupack from \"lab/lib.upl\"",
        ),
        &[("lab/lib.upl", LIB)],
    );
    assert!(
        imported.diagnostics.is_empty(),
        "{:#?}",
        imported.diagnostics
    );
    let (_, declarations) = LIB.split_once('\n').unwrap();
    let inlined = upl_check::analyze(&main_with(declarations));
    // The one difference: a row that no target binds is reported in the file that declares
    // the table (`W0014`), with or without a `from`, and not for the rows of a library.
    let unbound: Vec<&str> = inlined.diagnostics.iter().map(|d| d.code).collect();
    assert_eq!(unbound, ["W0014"], "{:#?}", inlined.diagnostics);
    assert!(inlined.diagnostics[0].message.contains("row `R1`"));
    let bare = LIB.replace(" from \"order 7\"", "");
    assert_ne!(bare, LIB);
    let without_source = analyze(
        &main_with(
            "import readout, hyb from \"lab/lib.upl\"\nimport spacer, nupack from \"lab/lib.upl\"",
        ),
        &[("lab/lib.upl", &bare)],
    );
    assert!(
        without_source.diagnostics.is_empty(),
        "{:#?}",
        without_source.diagnostics
    );
    let (a, b) = (imported.protocol.unwrap(), inlined.protocol.unwrap());
    assert_eq!(
        upl_check::explain::to_json(&a),
        upl_check::explain::to_json(&b)
    );
    assert_eq!(
        upl_check::explain::to_text(&a),
        upl_check::explain::to_text(&b)
    );
    // Provenance of the imported declarations is kept.
    assert_eq!(a.tables[0].from, ["order 7"]);
    assert_eq!(a.conditions[0].from, ["buffer v4"]);

    // What was imported, from where.
    let names: Vec<(&str, &str)> = imported
        .imports
        .names
        .iter()
        .map(|n| (n.name.as_str(), n.kind))
        .collect();
    assert_eq!(
        names,
        [
            ("readout", "table"),
            ("hyb", "conditions"),
            ("spacer", "part"),
            ("nupack", "extern")
        ]
    );
    assert_eq!(
        imported.imports.list(),
        [("lab/lib.upl".to_string(), "sha:lab/lib.upl".to_string())]
    );
    let json = import::explain_json(&a, &imported.imports);
    assert_eq!(json["imports"][1]["name"], "hyb");
    assert_eq!(json["imports"][1]["kind"], "conditions");
    assert_eq!(json["imports"][1]["file"], "lab/lib.upl");
    assert_eq!(json["imports"][1]["sha256"], "sha:lab/lib.upl");
    let text = import::explain_text(&a, &imported.imports);
    assert!(text.starts_with("protocol p\nimports\n    table readout    [from \"lab/lib.upl\", sha256 sha:lab/lib.upl]\n"));
    // Without imports `explain` is what it was.
    assert_eq!(
        import::explain_json(&b, &inlined.imports),
        upl_check::explain::to_json(&b)
    );
    assert_eq!(
        import::explain_text(&b, &inlined.imports),
        upl_check::explain::to_text(&b)
    );
}

#[test]
fn explicit_form_keeps_the_imports() {
    let a = analyze(
        &main_with("import readout, hyb, spacer, nupack from \"lib.upl\""),
        &[("lib.upl", LIB)],
    );
    let explicit = import::format_explicit(&a).unwrap();
    assert!(explicit.contains("\nimport readout, hyb, spacer, nupack from \"lib.upl\"\n"));
    assert!(explicit.contains("windows(literal(), length: 25 nt, step: 1 nt)"));
    assert!(!explicit.contains("conditions hyb"));
    let again = analyze(&explicit, &[("lib.upl", LIB)]);
    assert!(again.diagnostics.is_empty(), "{:#?}", again.diagnostics);
    // The explicit form of the library writes the defaults of its own declarations.
    let lib = analyze(LIB, &[]);
    assert!(lib.library && lib.protocol.is_none());
    assert!(import::format_explicit(&lib)
        .unwrap()
        .contains("magnesium: 0 mM"));
}

#[test]
fn unused_imports_are_warned_about_at_the_import() {
    let main = "protocol p
import readout, spacer, nupack, hyb from \"lib.upl\"
targets { sequence t = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGC\" }
site = windows(literal(), length: 25 nt)
oligo probe = rc(site)
emit probe
";
    let a = analyze(main, &[("lib.upl", LIB)]);
    assert!(a.protocol.is_some());
    let found: Vec<(&str, &str)> = a
        .diagnostics
        .iter()
        .map(|d| (d.code, &main[d.span.start..d.span.end]))
        .collect();
    assert_eq!(
        found,
        [
            ("W0003", "readout"),
            ("W0002", "spacer"),
            ("W0010", "nupack")
        ]
    );
}

#[test]
fn a_library_is_checked_on_its_own() {
    let a = analyze(LIB, &[]);
    assert!(a.diagnostics.is_empty(), "{:#?}", a.diagnostics);
    assert!(a.library && a.protocol.is_none() && !a.has_errors());
    // Through the plain entry too: a library needs no other file.
    let a = upl_check::analyze(LIB);
    assert!(a.library && a.diagnostics.is_empty());
    // The ordinary rules hold inside a library.
    let bad = "library l
table t(a: seq) { R = [\"ACGU\"] }
table t(a: seq) { R = [\"ACGT\"] }
conditions hyb(temperature: 37)
part x = \"ACGT\"[3 .. 9]
";
    let a = upl_check::analyze(bad);
    assert_eq!(codes(&a), ["E0212", "E0100", "E0203", "E0402"]);
}

#[test]
fn errors_inside_a_library_point_into_the_library() {
    let lib = "library l\nconditions hyb(temperature: 37, sodium: 390 mM, probe: 5 nM)\ntable other(a: seq) { R = [\"ACGU\"] }\n";
    let main = "protocol p
import hyb from \"lib.upl\"
targets { sequence t = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGC\" }
site = windows(literal(), length: 25 nt)
oligo probe = rc(site)
measure probe_tm = tm(site, at: hyb)
require probe_tm >= 37 C
emit probe
";
    let a = analyze(main, &[("lib.upl", lib)]);
    // Only what is imported is checked: `other` is not this protocol's business.
    assert_eq!(codes(&a), ["E0203"]);
    let file = &a.imports.files[0];
    assert!(file.base > main.len());
    let d = &found(&a)[0];
    assert_eq!(
        &file.text[d.span.start - file.base..d.span.end - file.base],
        "37"
    );
    assert!(a.protocol.is_none());
}

fn expect(main: &str, files: &[(&str, &str)], code: &str, needle: &str) -> Analysis {
    let a = analyze(main, files);
    let hit = a.diagnostics.iter().find(|d| d.code == code);
    let hit = hit.unwrap_or_else(|| panic!("no {code} in {:#?}", a.diagnostics));
    assert!(hit.is_error());
    assert!(hit.message.contains(needle), "{}", hit.message);
    assert!(a.protocol.is_none());
    assert!(import::codes::ALL.iter().any(|(c, _)| *c == code));
    a
}

#[test]
fn e0800_invalid_paths() {
    for (path, why) in [
        ("/home/lab/lib.upl", "absolute"),
        ("C:/lab/lib.upl", "absolute"),
        ("~/lib.upl", "absolute"),
        ("lab\\\\lib.upl", "separated by `/`"),
        ("lib.yaml", "end in `.upl`"),
        ("lib", "end in `.upl`"),
        ("", "empty"),
        ("lab//lib.upl", "empty directory name"),
    ] {
        let main = format!("protocol p import x from \"{path}\"");
        let a = expect(&main, &[], "E0800", why);
        assert_eq!(codes(&a), ["E0800"], "{path}");
    }
}

#[test]
fn e0801_unreadable_file() {
    let main = "protocol p import x from \"missing.upl\"";
    let a = expect(
        main,
        &[],
        "E0801",
        "cannot read the imported file `missing.upl`: no such file",
    );
    assert_eq!(codes(&a), ["E0801"]);
    // A text that was not read from a file cannot import.
    let a = upl_check::analyze(main);
    assert_eq!(codes(&a), ["E0801"]);
    assert!(found(&a)[0].message.contains("not read from a file"));
}

#[test]
fn e0802_importing_from_a_protocol() {
    let other = format!("protocol other\npart spacer = \"TT\"\n{BODY}");
    let a = expect(
        "protocol p import spacer from \"other.upl\"",
        &[("other.upl", &other)],
        "E0802",
        "starts with `library NAME`",
    );
    assert_eq!(codes(&a), ["E0802"]);
    assert_eq!(found(&a)[0].labels.len(), 1);
}

#[test]
fn e0803_library_with_syntax_errors() {
    let a = expect(
        "protocol p import spacer from \"lib.upl\"",
        &[("lib.upl", "library l\npart spacer = = \"TT\"\n")],
        "E0803",
        "1 syntax error(s)",
    );
    assert_eq!(codes(&a), ["E0803", "E0015"]);
    assert!(found(&a)[1].span.start >= a.imports.files[0].base);
}

#[test]
fn e0804_cycles() {
    let a = expect(
        "protocol p import x from \"a.upl\"",
        &[
            (
                "a.upl",
                "library a import y from \"sub/b.upl\" part x = \"AC\"",
            ),
            (
                "sub/b.upl",
                "library b import x from \"../a.upl\" part y = \"AC\"",
            ),
        ],
        "E0804",
        "import cycle: a.upl -> sub/b.upl -> a.upl",
    );
    assert_eq!(codes(&a), ["E0804"]);
    // The cycle is reported in the file that closes it.
    assert!(found(&a)[0].span.start >= a.imports.files[1].base);
    expect(
        "library main import x from \"./main.upl\" part x = \"AC\"",
        &[],
        "E0804",
        "main.upl -> main.upl",
    );
}

#[test]
fn e0805_nesting_limit() {
    let chain = |n: usize| -> Vec<(String, String)> {
        (1..=n)
            .map(|i| {
                let next = if i < n {
                    format!("import x{} from \"l{}.upl\"", i + 1, i + 1)
                } else {
                    String::new()
                };
                (
                    format!("l{i}.upl"),
                    format!("library l{i} {next} part x{i} = \"AC\""),
                )
            })
            .collect()
    };
    let main = "protocol p import x1 from \"l1.upl\"";
    let run = |n: usize| {
        let files = chain(n);
        let files: Vec<(&str, &str)> = files
            .iter()
            .map(|(k, v)| (k.as_str(), v.as_str()))
            .collect();
        analyze(main, &files)
    };
    // The protocol and 15 libraries: 16 files.
    let ok = run(import::MAX_DEPTH - 1);
    assert!(!codes(&ok).contains(&"E0805"), "{:#?}", ok.diagnostics);
    assert_eq!(ok.imports.files.len(), 15);
    let deep = run(import::MAX_DEPTH);
    assert_eq!(codes(&deep), ["E0805"]);
    assert!(found(&deep)[0].message.contains("deeper than 16 files"));
}

#[test]
fn e0806_unknown_names() {
    let files = [
        ("lib.upl", "library l import deep from \"deep.upl\" part spacer = \"TT\" conditions hyb(temperature: 37 C)"),
        ("deep.upl", "library d part deep = \"AC\""),
    ];
    let a = expect(
        "protocol p import spacr from \"lib.upl\"",
        &files,
        "E0806",
        "`spacr` is not declared in `lib.upl`; did you mean `spacer`?",
    );
    assert_eq!(codes(&a), ["E0806"]);
    // The label lists what the library has, in the library.
    let label = &found(&a)[0].labels[0];
    assert_eq!(label.message, "this library declares: spacer, hyb");
    assert!(label.span.start >= a.imports.files[0].base);
    // A name the library imports itself is not passed on.
    expect(
        "protocol p import deep from \"lib.upl\"",
        &files,
        "E0806",
        "an imported name is not passed on",
    );
    // A declaration of a kind that cannot be imported.
    let a = expect(
        "protocol p import cells from \"bad.upl\"",
        &[(
            "bad.upl",
            "library l sample cells(file: \"x.tsv\", ids: [\"id\"], value: \"TPM\", min_value: 1)",
        )],
        "E0806",
        "it is a `sample` there, which cannot be imported",
    );
    assert_eq!(codes(&a), ["E0806", "E0809"]);
}

#[test]
fn e0807_name_clashes() {
    let lib = (
        "lib.upl",
        "library l part spacer = \"TT\" extern nupack { measure dg(s: seq) -> kcal/mol }",
    );
    // With a local declaration (of any kind in the namespace).
    let main = "protocol p\nimport spacer from \"lib.upl\"\noligo spacer = \"ACGT\"";
    let a = expect(
        main,
        &[lib],
        "E0807",
        "has the name of a `oligo` declared in this file",
    );
    assert_eq!(codes(&a), ["E0807"]);
    let d = &found(&a)[0];
    assert_eq!(&main[d.span.start..d.span.end], "spacer");
    assert_eq!(d.labels.len(), 2);
    assert_eq!(
        &main[d.labels[0].span.start..d.labels[0].span.end],
        "spacer"
    );
    assert!(d.labels[0].span.start > d.span.start);
    assert!(d.labels[1].span.start >= a.imports.files[0].base);
    // Between two imports.
    let a = expect(
        "protocol p import spacer from \"lib.upl\" import spacer from \"other.upl\"",
        &[
            lib,
            (
                "other.upl",
                "library o table spacer(a: seq) { R = [\"AC\"] }",
            ),
        ],
        "E0807",
        "has the name of the part imported from `lib.upl`",
    );
    assert_eq!(codes(&a), ["E0807"]);
    // Plugins are a namespace of their own: a plugin clashes with a plugin only.
    expect(
        "protocol p import nupack from \"lib.upl\" extern nupack { step s() }",
        &[lib],
        "E0807",
        "has the name of a `extern` declared in this file",
    );
    let a = analyze(
        "protocol p import nupack from \"lib.upl\" part nupack = \"AC\"",
        &[lib],
    );
    assert!(!codes(&a).contains(&"E0807"), "{:#?}", a.diagnostics);
}

#[test]
fn e0808_imported_twice() {
    let lib = ("lib.upl", "library l part spacer = \"TT\"");
    let a = expect(
        "protocol p import spacer, spacer from \"lib.upl\"",
        &[lib],
        "E0808",
        "`spacer` is imported twice from `lib.upl`",
    );
    assert_eq!(codes(&a), ["E0808"]);
    // Also through another spelling of the path.
    let a = expect(
        "protocol p import spacer from \"lib.upl\" import spacer from \"./sub/../lib.upl\"",
        &[lib],
        "E0808",
        "imported twice",
    );
    assert_eq!(a.imports.files.len(), 1);
}

#[test]
fn e0809_declarations_a_library_cannot_hold() {
    let lib = "library l
reference hg38
targets { gene GAPDH }
sample cells(file: \"x.tsv\", ids: [\"id\"], value: \"TPM\", min_value: 1)
site = windows(mrna(), length: 20 nt)
oligo probe = rc(site)
modify probe(five_prime: phosphate)
measure g = gc(site)
require g >= 0.4
select { take(3) }
emit probe
summary(report: rna)
part spacer = \"TT\"
";
    let a = analyze(lib, &[]);
    assert_eq!(codes(&a).iter().filter(|c| **c == "E0809").count(), 11);
    assert!(found(&a)[0]
        .message
        .contains("`reference` cannot be declared in a library"));
    assert_eq!(
        &lib[found(&a)[0].span.start..found(&a)[0].span.end],
        "reference"
    );
    // The importer is told too: the file is not a valid library.
    let a = expect(
        "protocol p import spacer from \"lib.upl\"",
        &[(
            "lib.upl",
            "library l measure g = gc(\"ACGT\") part spacer = \"TT\"",
        )],
        "E0809",
        "`measure` cannot be declared in a library",
    );
    assert!(a
        .diagnostics
        .iter()
        .any(|d| d.code == "E0809" && d.span.start >= a.imports.files[0].base));
}

#[test]
fn e0810_library_parts_are_constants() {
    for (expr, what) in [
        ("rc(site)", "`site`"),
        ("\"AC\" + other", "a name"),
        ("\"AC\" + index", "a name"),
        ("t.a", "a site part or a table cell"),
        ("cycle(t.b, 1)", "a call of another function"),
        ("\"ACGT\"[1 .. t.n]", "a slice position"),
        ("nupack.fold(\"ACGT\")", "a call of another function"),
    ] {
        let lib = format!("library l part other = \"AC\" part x = {expr}");
        let a = analyze(&lib, &[]);
        let d = a.diagnostics.iter().find(|d| d.code == "E0810");
        let d = d.unwrap_or_else(|| panic!("{expr}: {:#?}", a.diagnostics));
        assert!(d.message.contains(what), "{expr}: {}", d.message);
    }
    let fine = "library l part x = (\"AC\" + rc(\"GGT\"))[2 .. -1] + reverse(\"ACC\")[1 .. 2]";
    assert!(analyze(fine, &[]).diagnostics.is_empty());
}

#[test]
fn e0811_one_name_as_plugin_and_data() {
    let lib = "library l\nextern hyb { measure dg(s: seq) -> kcal/mol }\nconditions hyb(temperature: 37 C)\n";
    let a = expect(
        lib,
        &[],
        "E0811",
        "as a plugin (`extern`) and as a conditions",
    );
    assert_eq!(codes(&a), ["E0811"]);
    assert_eq!(found(&a)[0].labels.len(), 1);
}

#[test]
fn every_code_is_in_the_specification() {
    let spec = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../spec/import.md");
    let spec = std::fs::read_to_string(spec).unwrap();
    for (code, title) in import::codes::ALL {
        assert!(
            spec.contains(&format!("| `{code}` |")),
            "{code} ({title}) is not in import.md"
        );
        assert!(("E0800".."E0820").contains(code));
        assert!(
            !upl_check::codes::ALL.iter().any(|(c, _)| c == code),
            "{code} is used twice"
        );
    }
}

#[test]
fn libraries_may_import_for_their_own_checks_and_every_file_is_listed() {
    let a = analyze(
        &main_with("import readout, hyb, spacer, nupack from \"lab/lib.upl\""),
        &[
            (
                "lab/lib.upl",
                &format!("{LIB}import salt from \"../common/salt.upl\"\n"),
            ),
            (
                "common/salt.upl",
                "library s conditions salt(sodium: 300 mM)",
            ),
        ],
    );
    assert!(a.diagnostics.is_empty(), "{:#?}", a.diagnostics);
    assert_eq!(
        a.imports.list(),
        [
            (
                "common/salt.upl".to_string(),
                "sha:common/salt.upl".to_string()
            ),
            ("lab/lib.upl".to_string(), "sha:lab/lib.upl".to_string())
        ]
    );
    // Only the names of the protocol's own imports are its names.
    assert_eq!(a.imports.names.len(), 4);
}

#[test]
fn avoid_imported_lab_rows() {
    let main = include_str!("../../../examples/encoding/orthogonal.upl")
        .replace("merfish_moffitt2016", "lab")
        .replace("std:encoding", "lab.upl");
    let library="library local\ntable lab(probe: readout) { R1 = [\"CTAACTCGGATTGCCTTATA\"] } from \"lab\"\n";
    let a = analyze(&main, &[("lab.upl", library)]);
    assert!(!a.has_errors(), "{:?}", a.diagnostics);
    let g = &a.encoding.unwrap().generated[0];
    assert!(!g.tsv.contains("CTAACTCG"));
}
