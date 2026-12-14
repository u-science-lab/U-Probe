//! Every kernel against the golden values written by U-Probe 0.7.0
//! (`compiler/tools/gen_seq_golden.py`, files in `tests/golden/`).
//!
//! Integers, booleans and sequences must be equal; floating-point values must agree within
//! the bound stated per kernel below (`compiler/spec/kernels.md` explains each bound).
//! `cargo test -p upl-seq -- --nocapture` prints the number of cases and the largest error.

use std::path::PathBuf;
use upl_seq::tm::PRIMER3_ERROR_TM;
use upl_seq::{
    base_fraction, gc, length, max_homopolymer, max_window_count, reverse_complement_0_7,
    rna_dna_dg37, self_match, spread, tm, Bases, Conditions, Pattern, Positions, Seq, TmMethod,
};

/// The bound asked of every floating-point kernel.
const TOLERANCE: f64 = 1e-6;
/// What the kernels reach. primer3's C code and Rust may contract or order a few operations
/// differently, and both use the platform `log`; the others repeat Python's operations in
/// order and are expected to be bit-identical on this platform, so they are held to a bound
/// that only allows for a different `log`/`log10` in the last place.
const TM_PRIMER3_BOUND: f64 = 1e-9;
const TM_FORMULA_BOUND: f64 = 1e-9;
const EXACT_BOUND: f64 = 1e-12;

struct Table {
    columns: Vec<String>,
    rows: Vec<Vec<String>>,
}

impl Table {
    fn read(name: &str) -> Table {
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/golden")
            .join(name);
        let text =
            std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
        let mut lines = text.lines().filter(|line| !line.starts_with('#'));
        let split = |line: &str| line.split('\t').map(str::to_string).collect::<Vec<_>>();
        let columns = split(lines.next().expect("column line"));
        let rows: Vec<_> = lines.map(split).collect();
        for row in &rows {
            assert_eq!(row.len(), columns.len(), "{name}: {row:?}");
        }
        Table { columns, rows }
    }

    fn column(&self, name: &str) -> usize {
        self.columns
            .iter()
            .position(|c| c == name)
            .unwrap_or_else(|| panic!("no column {name}"))
    }
}

fn sequences() -> Vec<(String, String)> {
    let table = Table::read("seqs.tsv");
    let rows: Vec<_> = table
        .rows
        .iter()
        .enumerate()
        .map(|(i, row)| {
            assert_eq!(row[0], i.to_string());
            (row[1].clone(), row[2].clone())
        })
        .collect();
    assert!(rows.iter().filter(|(kind, _)| kind == "random").count() >= 2000);
    rows
}

fn float(text: &str) -> f64 {
    match text {
        "nan" => f64::NAN,
        "inf" => f64::INFINITY,
        "-inf" => f64::NEG_INFINITY,
        _ => text
            .parse()
            .unwrap_or_else(|_| panic!("not a number: {text}")),
    }
}

/// Largest absolute error of one kernel over its cases.
struct Errors {
    kernel: &'static str,
    bound: f64,
    cases: usize,
    max: f64,
}

impl Errors {
    fn new(kernel: &'static str, bound: f64) -> Errors {
        assert!(bound <= TOLERANCE);
        Errors {
            kernel,
            bound,
            cases: 0,
            max: 0.0,
        }
    }

    fn check(&mut self, got: f64, want: f64, context: &dyn Fn() -> String) {
        self.cases += 1;
        if got.is_nan() || want.is_nan() || got.is_infinite() || want.is_infinite() {
            assert!(
                (got.is_nan() && want.is_nan()) || got == want,
                "{}: got {got}, golden {want}: {}",
                self.kernel,
                context()
            );
            return;
        }
        let error = (got - want).abs();
        assert!(
            error <= self.bound,
            "{}: got {got}, golden {want}, error {error:e} > {:e}: {}",
            self.kernel,
            self.bound,
            context()
        );
        self.max = self.max.max(error);
    }
}

impl Drop for Errors {
    fn drop(&mut self) {
        if !std::thread::panicking() {
            println!(
                "golden {:<22} {:>6} cases  max abs error {:e}  (asserted <= {:e})",
                self.kernel, self.cases, self.max, self.bound
            );
        }
    }
}

fn exact(kernel: &str, cases: usize) {
    println!("golden {kernel:<22} {cases:>6} cases  exact");
}

#[test]
fn scalars() {
    let seqs = sequences();
    let table = Table::read("scalar.tsv");
    assert_eq!(table.rows.len(), seqs.len());
    let (c_rc, c_gc, c_len, c_self, c_probe, c_target) = (
        table.column("rc"),
        table.column("gc"),
        table.column("length"),
        table.column("self_match"),
        table.column("rna_dna_dg37_probe"),
        table.column("rna_dna_dg37_target"),
    );
    let mut gc_errors = Errors::new("gc", EXACT_BOUND);
    let mut dg_errors = Errors::new("rna_dna_dg37", EXACT_BOUND);
    let mut iupac_rc = 0;
    for (row, (kind, seq)) in table.rows.iter().zip(&seqs) {
        let bytes = seq.as_bytes();
        let context = || format!("{kind} {seq}");

        // 0.7.0's reverse complement, NUL for what it does not know.
        let legacy: String = reverse_complement_0_7(bytes)
            .iter()
            .map(|&b| if b == 0 { '?' } else { b as char })
            .collect();
        assert_eq!(legacy, row[c_rc], "{}", context());
        // The UPL reverse complement agrees wherever 0.7.0 has an answer.
        if let Ok(upl) = Seq::new(seq) {
            let rc = upl.rc();
            assert_eq!(rc.len(), row[c_rc].len());
            for (ours, theirs) in rc.as_bytes().iter().zip(row[c_rc].bytes()) {
                if theirs == b'?' {
                    assert!(!b"ACGTN".contains(ours), "{}", context());
                    iupac_rc += 1;
                } else {
                    assert_eq!(*ours, theirs, "{}", context());
                }
            }
        }

        if row[c_gc] == "ERR:ZeroDivisionError" {
            assert!(seq.is_empty() && gc(bytes).is_nan());
        } else {
            gc_errors.check(gc(bytes), float(&row[c_gc]), &context);
        }
        assert_eq!(length(bytes).to_string(), row[c_len], "{}", context());
        assert_eq!(self_match(bytes).to_string(), row[c_self], "{}", context());

        dg_errors.check(rna_dna_dg37(bytes), float(&row[c_probe]), &context);
        // sequence: target = the probe is the reverse complement (taken after U -> T).
        let as_dna: Vec<u8> = bytes
            .iter()
            .map(|b| match b.to_ascii_uppercase() {
                b'U' => b'T',
                upper => upper,
            })
            .collect();
        let target = float(&row[c_target]);
        dg_errors.check(
            rna_dna_dg37(&reverse_complement_0_7(&as_dna)),
            target,
            &context,
        );
        if let Ok(upl) = Seq::new(seq) {
            dg_errors.check(rna_dna_dg37(upl.rc().as_bytes()), target, &context);
        }
    }
    assert!(
        iupac_rc > 0,
        "no sequence with an ambiguity code other than N"
    );
    exact("rc (0.7.0 and UPL)", table.rows.len());
    exact("length", table.rows.len());
    exact("self_match", table.rows.len());
}

#[test]
fn composition() {
    let seqs = sequences();
    let table = Table::read("composition.tsv");
    let mut fractions = Errors::new("base_fraction", EXACT_BOUND);
    let (mut runs, mut windows) = (0, 0);
    for row in &table.rows {
        let [id, kind, bases, start, end, window, value] = row.as_slice() else {
            panic!("{row:?}");
        };
        let seq = seqs[id.parse::<usize>().unwrap()].1.as_bytes();
        let bases = if bases == "-" {
            assert_eq!(kind, "max_homopolymer");
            Bases::ALL
        } else {
            Bases::parse(bases).unwrap()
        };
        let positions = if start == "-" {
            None
        } else {
            Some(Positions::new(start.parse().unwrap(), end.parse().unwrap()).unwrap())
        };
        let context = || format!("{row:?}");
        match kind.as_str() {
            "base_fraction" => {
                fractions.check(base_fraction(seq, bases, positions), float(value), &context)
            }
            "max_homopolymer" => {
                runs += 1;
                assert_eq!(
                    max_homopolymer(seq, bases, positions).to_string(),
                    *value,
                    "{}",
                    context()
                );
            }
            "max_window_count" => {
                windows += 1;
                let window = window.parse().unwrap();
                assert_eq!(
                    max_window_count(seq, bases, window, positions).to_string(),
                    *value,
                    "{}",
                    context()
                );
            }
            other => panic!("unknown kind {other}"),
        }
    }
    assert!(fractions.cases > 1000 && runs > 1000 && windows > 1000);
    exact("max_homopolymer", runs);
    exact("max_window_count", windows);
}

#[test]
fn melting_temperature() {
    let seqs = sequences();
    let table = Table::read("tm.tsv");
    let mut errors = [
        Errors::new("tm primer3", TM_PRIMER3_BOUND),
        Errors::new("tm multi_padlock_design", TM_FORMULA_BOUND),
        Errors::new("tm merfish_design", TM_FORMULA_BOUND),
        Errors::new("tm oligominer", TM_FORMULA_BOUND),
    ];
    let (mut refused, mut sentinel, mut long, mut undefined) = (0, 0, 0, 0);
    for row in &table.rows {
        let [id, method, _temperature, na, mg, dntp, probe, formamide, value] = row.as_slice()
        else {
            panic!("{row:?}");
        };
        let seq = seqs[id.parse::<usize>().unwrap()].1.as_bytes();
        let method = TmMethod::from_name(method).unwrap();
        let conditions = Conditions {
            sodium_mm: float(na),
            magnesium_mm: float(mg),
            dntp_mm: float(dntp),
            probe_nm: float(probe),
            formamide_pct: float(formamide),
        };
        let got = tm(seq, method, &conditions);
        if value == "ERR:ValueError" {
            assert_eq!(method, TmMethod::Primer3);
            assert!(got.is_err(), "{row:?}");
            refused += 1;
            continue;
        }
        let want = float(value);
        let got = got.unwrap_or_else(|e| panic!("{row:?}: {e}"));
        if want == PRIMER3_ERROR_TM {
            assert!(method == TmMethod::Primer3 && seq.len() < 2);
            sentinel += 1;
        }
        long += usize::from(method == TmMethod::Primer3 && seq.len() > 60 && want.is_finite());
        undefined += usize::from(want.is_nan());
        let slot = TmMethod::ALL.iter().position(|m| *m == method).unwrap();
        errors[slot].check(got, want, &|| format!("{row:?}"));
    }
    // The special cases are all in the data.
    assert!(refused > 100 && sentinel > 10 && long > 1000 && undefined > 100);
    for e in &errors {
        assert!(e.cases > 9000, "{}: {} cases", e.kernel, e.cases);
    }
}

#[test]
fn base_patterns() {
    let seqs: Vec<_> = sequences()
        .into_iter()
        .map(|(_, seq)| seq)
        .filter(|seq| !seq.is_empty())
        .collect();
    let table = Table::read("matches.tsv");
    let (mut cases, mut hits) = (0, 0);
    for row in &table.rows {
        let pattern = Pattern::parse(&row[0]).unwrap_or_else(|e| panic!("{}: {e}", row[0]));
        assert_eq!(row[2].len(), seqs.len());
        for (seq, want) in seqs.iter().zip(row[2].bytes()) {
            let got = pattern.occurs_in(seq.as_bytes());
            assert_eq!(got, want == b'1', "pattern {} on {seq}", row[0]);
            cases += 1;
            hits += usize::from(got);
        }
    }
    assert!(table.rows.len() >= 30 && hits > 1000 && cases - hits > 1000);
    exact("matches", cases);
}

#[test]
fn spreads() {
    let table = Table::read("spread.tsv");
    let mut errors = Errors::new("spread", EXACT_BOUND);
    for row in &table.rows {
        let values: Vec<f64> = row[1].split(',').map(float).collect();
        match row[0].as_str() {
            "difference" => assert_eq!(values.len(), 2),
            "tm_diff" => assert!(values.len() >= 2),
            other => panic!("unknown kind {other}"),
        }
        // tm_diff reads an infinite Tm as missing; `difference` does not. No Tm formula gives
        // an infinite value for valid conditions, and the data hold none.
        if row[0] == "tm_diff" {
            assert!(values.iter().all(|v| !v.is_infinite()));
        }
        errors.check(spread(&values), float(&row[2]), &|| format!("{row:?}"));
    }
    assert!(errors.cases > 1000);
}

#[test]
fn sequence_operations() {
    let seqs = sequences();
    let table = Table::read("seqops.tsv");
    let (mut slices, mut reverses, mut concats, mut not_upl) = (0, 0, 0, 0);
    for row in &table.rows {
        let [op, id, a, b, result] = row.as_slice() else {
            panic!("{row:?}");
        };
        let text = &seqs[id.parse::<usize>().unwrap()].1;
        let Ok(seq) = Seq::new(text) else {
            // Lower case and U are not UPL sequences.
            not_upl += 1;
            continue;
        };
        match op.as_str() {
            "reverse" => {
                reverses += 1;
                assert_eq!(seq.reverse().as_str(), result);
            }
            "concat" => {
                let Ok(other) = Seq::new(&seqs[a.parse::<usize>().unwrap()].1) else {
                    not_upl += 1;
                    continue;
                };
                concats += 1;
                assert_eq!(seq.concat(&other).as_str(), result);
                assert_eq!((&seq + &other).as_str(), result);
            }
            "slice" => {
                slices += 1;
                let (a, b) = (a.parse().unwrap(), b.parse().unwrap());
                assert_eq!(seq.slice(a, b).unwrap().as_str(), result, "{row:?}");
            }
            other => panic!("unknown op {other}"),
        }
    }
    assert!(slices > 6000 && reverses > 2000 && concats > 2000 && not_upl > 0);
    exact("slice", slices);
    exact("reverse", reverses);
    exact("concat", concats);
}
