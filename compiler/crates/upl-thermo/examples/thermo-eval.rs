//! Line-oriented evaluator for black-box cross-checks (`tools/crosscheck.py`).
//!
//!     cargo run --release -p upl-thermo --example thermo-eval -- [--target dna|rna]
//!         [--temp C] [--na M] [--mg M] [--dntp M] [--fa PCT] [--strand M] [--max-loop N]
//!
//! Reads tab-separated lines from stdin:
//!
//! - `duplex TARGET PROBE`: the most stable duplex (both 5'->3');
//! - `aligned TOP BOTTOM`: a given alignment (top 5'->3', bottom 3'->5', `-` gaps);
//! - `hairpin SEQ`: the DNA structure without multibranch loops;
//!
//! and prints `dG dH dS Tm detail flags` per line (kcal/mol, kcal/(mol K), C at --strand).

use std::io::{BufRead, Write};

use upl_thermo::{tm, Alignment, Conditions, Model, Spec, Target};

fn main() {
    let mut spec = Spec::dna();
    let mut cond = Conditions::default();
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < args.len() {
        let v = args.get(i + 1).cloned().unwrap_or_default();
        let x = || v.parse::<f64>().expect("a number");
        match args[i].as_str() {
            "--target" => {
                spec = if v == "rna" { Spec::rna() } else { Spec::dna() };
            }
            "--temp" => cond.temperature_c = x(),
            "--na" => cond.monovalent_m = x(),
            "--mg" => cond.magnesium_m = x(),
            "--dntp" => cond.dntp_m = x(),
            "--fa" => cond.formamide_pct = x(),
            "--strand" => cond.strand_m = x(),
            "--max-loop" => spec.max_loop = x() as usize,
            a => panic!("unknown argument {a}"),
        }
        i += 2;
    }
    let model = Model::new(spec);
    let dna_model = if spec.target == Target::Rna {
        Some(Model::new(Spec {
            target: Target::Dna,
            ..spec
        }))
    } else {
        None
    };
    let eng = model.at(cond).expect("valid conditions");
    let hp = dna_model.as_ref().map(|m| m.at(cond).unwrap());
    let stdin = std::io::stdin();
    let mut out = std::io::BufWriter::new(std::io::stdout());
    for line in stdin.lock().lines() {
        let line = line.unwrap();
        let f: Vec<&str> = line.split('\t').collect();
        let res = match f[0] {
            "duplex" => eng.best_duplex(f[1].as_bytes(), f[2].as_bytes()).map(|d| {
                d.map(|d| {
                    let (t, b) = d.alignment.rows(spec.target == Target::Rna);
                    (d.energy, format!("{t}/{b}"))
                })
            }),
            "aligned" => eng
                .evaluate(&Alignment::parse(f[1], f[2]).unwrap())
                .map(|e| Some((e, String::new()))),
            "hairpin" => hp
                .as_ref()
                .unwrap_or(&eng)
                .hairpin(f[1].as_bytes())
                .map(|h| Some((h.energy, h.structure))),
            m => panic!("unknown mode {m}"),
        };
        match res {
            Ok(Some((e, detail))) => writeln!(
                out,
                "{:.4}\t{:.4}\t{:.6}\t{:.3}\t{}\t{}",
                e.dg,
                e.dh,
                e.ds,
                tm(&e, cond.strand_m),
                detail,
                e.flags.names().join(",")
            ),
            Ok(None) => writeln!(out, "nan\tnan\tnan\tnan\t\t"),
            Err(e) => writeln!(out, "error\t{e}"),
        }
        .unwrap();
    }
}
