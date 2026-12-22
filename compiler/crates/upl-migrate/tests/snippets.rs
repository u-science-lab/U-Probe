//! Focused migrations of small protocols: one construct of `yaml-mapping.md` per test.

use upl_migrate::{migrate, Migration, Options, Severity};

/// A complete small RNA protocol; `sections` replace or add top-level keys (each value is the
/// YAML text of the whole key, or empty to leave the key out).
fn doc(sections: &[(&str, &str)]) -> String {
    let mut parts: Vec<(&str, String)> = vec![
        ("genome", "genome: hg38".into()),
        ("targets", "targets: [GAPDH]".into()),
        (
            "encoding",
            "encoding:\n  GAPDH: {BC: ACGTACGTAC, RO: [AAAACCCC, CCCCGGGG, GGGGTTTT, TTTTAAAA]}"
                .into(),
        ),
        (
            "extracts",
            "extracts:\n  target_region: {source: mRNA, length: 30}".into(),
        ),
        (
            "probes",
            "probes:\n  p:\n    template: '{b}'\n    parts:\n      b: {expr: rc(target_region)}"
                .into(),
        ),
        (
            "attributes",
            "attributes:\n  gc: {target: target_region, type: gc_content}".into(),
        ),
        (
            "post_process",
            "post_process:\n  filters:\n    gc: {condition: gc >= 0.4 & gc <= 0.6}".into(),
        ),
        (
            "summary",
            "summary: {report_name: rna_report, attributes: [gc]}".into(),
        ),
    ];
    for (key, text) in sections {
        match parts.iter_mut().find(|(k, _)| k == key) {
            Some(slot) => slot.1 = text.to_string(),
            None => parts.push((key, text.to_string())),
        }
    }
    parts
        .iter()
        .filter(|(_, t)| !t.is_empty())
        .map(|(_, t)| format!("{t}\n"))
        .collect()
}

fn run(sections: &[(&str, &str)]) -> Migration {
    migrate(&doc(sections), &Options::default())
}

fn upl(m: &Migration) -> &str {
    m.output
        .as_deref()
        .unwrap_or_else(|| panic!("not translated:\n{}", m.render("test")))
}

fn has(m: &Migration, code: &str) -> bool {
    m.diagnostics.iter().any(|d| d.code == code)
}

/// The output contains each text (white space of the canonical layout aside).
fn assert_has(m: &Migration, texts: &[&str]) {
    let squeeze = |t: &str| -> String { t.split_whitespace().collect() };
    let flat = squeeze(upl(m));
    for t in texts {
        assert!(
            flat.contains(&squeeze(t)),
            "missing `{t}` in:\n{}\n{}",
            upl(m),
            m.render("test")
        );
    }
}

fn dna(sections: &[(&str, &str)]) -> Migration {
    let mut all = vec![
        ("targets", "targets: ['chr1:1000-90000']"),
        ("encoding", "encoding: {}"),
        (
            "extracts",
            "extracts:\n  target_region: {source: genome, length: 40}",
        ),
        (
            "attributes",
            "attributes:\n  gc: {target: p.b, type: gc_content}",
        ),
    ];
    all.extend_from_slice(sections);
    run(&all)
}

#[test]
fn base_protocol_is_exact_and_canonical() {
    let m = run(&[]);
    assert!(m.exact, "{}", m.render("test"));
    assert_has(
        &m,
        &[
            "reference hg38",
            "gene GAPDH with encoding GAPDH",
            "site = windows(mrna(), length: 30 nt)",
            "oligo p = rc(site)",
            "measure gc = gc(site)",
            "require gc in 0.4 .. 0.6",
            "emit p",
            "summary(columns: [gc], report: rna)",
        ],
    );
    assert_eq!(upl_syntax::format(upl(&m)).unwrap(), upl(&m));
    assert!(!upl(&m).contains("select"));
}

#[test]
fn simple_attribute_types() {
    let m = run(&[(
        "attributes",
        "attributes:\n  gc: {target: target_region, type: gc_content}\n  len: {target: p, type: length}\n  sm: {target: p.b, type: self_match}",
    )]);
    assert_has(
        &m,
        &[
            "part p_b = rc(site)",
            "oligo p = p_b",
            "measure len = length(p)",
            "measure sm = self_match(p_b)",
        ],
    );
    assert!(has(&m, "M0031"));
    assert!(m.exact);
}

#[test]
fn composition_attributes() {
    let m = run(&[(
        "attributes",
        "attributes:\n  gc: {target: target_region, type: gc_content}\n  a: {target: target_region, type: base_fraction, bases: a, positions: [1, 12]}\n  run: {target: target_region, type: max_homopolymer}\n  c6: {target: target_region, type: max_window_count, bases: [C, u], window: 6, positions: [-12, -1]}",
    )]);
    assert_has(&m, &[
        "measure a = base_fraction(site, bases: \"A\", positions: 1 .. 12)",
        "measure run = max_homopolymer(site)",
        "measure c6 = max_window_count(site, bases: \"CT\", window: 6 nt, positions: -12 .. -1)",
    ]);
}

#[test]
fn tm_and_fold_take_the_legacy_values_when_nothing_is_declared() {
    let m = run(&[(
        "attributes",
        "attributes:\n  gc: {target: target_region, type: gc_content}\n  tm: {target: target_region, type: annealing_temperature}\n  fs: {target: target_region, type: fold_score}",
    )]);
    assert_has(
        &m,
        &[
            "conditions hyb(temperature: 37 C, sodium: 50 mM, dntp: 0.6 mM, probe: 50 nM)",
            "measure tm = tm(site, at: hyb)",
            "measure fs = fold(site, at: hyb)",
        ],
    );
    assert!(has(&m, "M0006"));
    assert!(m.exact);
}

/// The thermodynamic extension (`yaml-mapping.md`): `wash`, `target_type`, the attributes
/// `duplex_dg`, `hairpin_dg`, `bound_fraction`, `dimer_dg` and the step `dimer_limit`.
#[test]
fn thermodynamic_attributes_wash_and_dimer_limit() {
    let hyb = "hybridization: {temperature_c: 37, na_mM: 390, probe_nM: 2.6, formamide_pct: 10}";
    let m = run(&[
        ("hybridization", hyb),
        ("wash", "wash: {temperature_c: 42, na_mM: 30, probe_nM: 2.6}"),
        ("target_type", "target_type: rna"),
        ("salt_model", "salt_model: santalucia"),
        (
            "probes",
            "probes:\n  p:\n    template: '{b}TTCCACTAACC'\n    parts:\n      b: {expr: rc(target_region)}",
        ),
        (
            "attributes",
            "attributes:\n  dg: {target: p.b, type: duplex_dg}\n  hp: {target: p, type: hairpin_dg}\n  on: {target: target_region, type: bound_fraction}\n  di: {target: p, type: dimer_dg, with: p.b}",
        ),
        (
            "post_process",
            "post_process:\n  filters:\n    on: {condition: on >= 0.5}\n  dimer_limit: {max_bound_pct: 2, oligos: [p], strategy: remove_by_larger_region}",
        ),
        ("summary", "summary: {report_name: rna_report, attributes: [dg, hp, on, di]}"),
    ]);
    assert_has(
        &m,
        &[
            "conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 10 %)",
            "conditions hyb_wash(temperature: 42 C, sodium: 30 mM, probe: 2.6 nM)",
            "experiment { target rna salt_model santalucia hybridize probes at hyb wash at hyb_wash }",
            "measure dg = duplex_dg(p_b)",
            "measure hp = hairpin_dg(p)",
            "measure on = bound_fraction(rc(site))",
            "measure di = dimer_dg(p, with: p_b)",
            "require on >= 0.5",
            "dimer_limit(max_bound: 2 %, strategy: by_larger_region, oligos: [p])",
        ],
    );
    assert!(m.exact, "{}", m.render("test"));
    assert_eq!(upl_syntax::format(upl(&m)).unwrap(), upl(&m));
    let a = upl_check::analyze(upl(&m));
    assert!(!a.has_errors(), "{:?}", a.diagnostics);

    // Without `target_type` the block has no `target` line (inferred from the source); without
    // `hybridization` the thermodynamic attributes have no conditions.
    let m = run(&[
        ("hybridization", hyb),
        (
            "attributes",
            "attributes:\n  hp: {target: p, type: hairpin_dg}",
        ),
        ("post_process", ""),
        (
            "summary",
            "summary: {report_name: rna_report, attributes: [hp]}",
        ),
    ]);
    assert_has(&m, &["experiment { hybridize probes at hyb }"]);
    let m = run(&[(
        "attributes",
        "attributes:\n  hp: {target: p, type: hairpin_dg}",
    )]);
    assert!(
        m.output.is_none() && has(&m, "M0002"),
        "{}",
        m.render("test")
    );
    let m = run(&[
        ("hybridization", hyb),
        ("target_type", "target_type: protein"),
    ]);
    assert!(m.output.is_none() && has(&m, "M0002"));
}

/// A padlock whose arms are the sense sequence (a cDNA design) with a thermodynamic
/// attribute: `migrate` never writes `target cdna` (YAML cannot say it), and the block it
/// writes hybridises `probes`, not a named oligo, so the translation does not get the
/// warning of a hybridised oligo of the target's own strand (`W0023`), which would be a guess
/// about a design the YAML does not describe.
#[test]
fn a_sense_padlock_is_not_judged_and_cdna_is_never_written() {
    let hyb = "hybridization: {temperature_c: 45, na_mM: 75, mg_mM: 10, probe_nM: 10}";
    let padlock = "probes:\n  padlock:\n    template: '{arm_5}ACGTACGTAC{arm_3}'\n    parts:\n      arm_5: {expr: 'target_region[15:30]'}\n      arm_3: {expr: 'target_region[0:15]'}";
    let sections = [
        ("hybridization", hyb),
        ("probes", padlock),
        (
            "attributes",
            "attributes:\n  gc: {target: target_region, type: gc_content}\n  hp: {target: padlock, type: hairpin_dg}",
        ),
        ("summary", "summary: {report_name: rna_report, attributes: [gc, hp]}"),
    ];
    let m = run(&sections);
    assert_has(&m, &["experiment { hybridize probes at hyb }"]);
    assert!(!upl(&m).contains("cdna"), "{}", upl(&m));
    let a = upl_check::analyze(upl(&m));
    assert!(!a.has_errors(), "{:?}", a.diagnostics);
    assert!(
        a.diagnostics.iter().all(|d| d.code != "W0023"),
        "{:?}",
        a.diagnostics
    );
    // The same protocol with the oligo named by hand is the mistake the warning is for,
    // and `target cdna` is how a cDNA design says that it is none.
    let named = upl(&m).replace("hybridize probes at hyb", "hybridize padlock at hyb");
    let a = upl_check::analyze(&named);
    assert!(a.diagnostics.iter().any(|d| d.code == "W0023"), "{named}");
    let stated = named.replace("experiment {", "experiment {\n  target cdna");
    let a = upl_check::analyze(&stated);
    assert!(a.diagnostics.iter().all(|d| d.code != "W0023"), "{stated}");
    assert!(!a.has_errors(), "{:?}", a.diagnostics);

    // `target_type: cdna` is not YAML: refused, with the way to say it.
    let mut with_type = sections.to_vec();
    with_type.push(("target_type", "target_type: cdna"));
    let m = run(&with_type);
    assert!(
        m.output.is_none() && has(&m, "M0002"),
        "{}",
        m.render("test")
    );
    assert!(
        m.render("test").contains("`target cdna`"),
        "{}",
        m.render("test")
    );
}

/// The off-target extension (`yaml-mapping.md`): the attributes `offtarget_dg`,
/// `offtarget_load`, `specificity` and the step `offtarget_pool`.
#[test]
fn offtarget_attributes_and_offtarget_pool() {
    let hyb = "hybridization: {temperature_c: 37, na_mM: 390, probe_nM: 2.6, formamide_pct: 10}";
    let expression = "gene_expression: {table: quant.sf, level: transcript, transcript_column: Name, value_column: TPM, min_value: 1}";
    let attributes = "attributes:\n  odg: {target: p.b, type: offtarget_dg, scope: genome, exclude: none, min_bound_pct: 5}\n  load: {target: target_region, type: offtarget_load, scope: transcriptome, seed: one_mismatch, seed_floor: 14}\n  spec: {target: target_region, type: specificity, min_bound_pct: 0.5}";
    let m = run(&[
        ("hybridization", hyb),
        ("wash", "wash: {temperature_c: 42, na_mM: 30, probe_nM: 2.6}"),
        ("gene_expression", expression),
        ("attributes", attributes),
        (
            "post_process",
            "post_process:\n  filters:\n    spec: {condition: spec >= 0.8}\n  offtarget_pool: {attribute: load, max_probes: 1.5, min_value: 2}\n  sorts: {is_descending: [spec]}",
        ),
        (
            "summary",
            "summary: {report_name: rna_report, attributes: [odg, load, spec]}",
        ),
    ]);
    assert_has(
        &m,
        &[
            "experiment { hybridize probes at hyb wash at hyb_wash }",
            "measure odg = offtarget_dg(p_b, scope: genome, exclude: none, min_bound: 5 %)",
            "measure load = offtarget_load(rc(site), scope: transcriptome, expression: expressed, seed: one_mismatch, seed_floor: 14 nt)",
            "measure spec = specificity(rc(site), expression: expressed, min_bound: 0.5 %)",
            "require spec >= 0.8",
            "offtarget_pool(load, max_probes: 1.5, min_value: 2, rank: [spec descending])",
            "order(spec descending)",
        ],
    );
    assert!(m.exact, "{}", m.render("test"));
    assert_eq!(upl_syntax::format(upl(&m)).unwrap(), upl(&m));
    let a = upl_check::analyze(upl(&m));
    assert!(!a.has_errors(), "{:?}\n{}", a.diagnostics, upl(&m));
    // The pool runs right after `pool_limit`, before `cross_hybridization` and `dimer_limit`.
    let text = upl(&m);
    assert!(text.find("offtarget_pool(").unwrap() < text.find("order(").unwrap());

    // Without `gene_expression`: offtarget_load has no sample, the defaults are not written.
    let m = run(&[
        ("hybridization", hyb),
        ("target_type", "target_type: rna"),
        (
            "attributes",
            "attributes:\n  load: {target: p, type: offtarget_load, exclude: own_gene}",
        ),
        (
            "post_process",
            "post_process:\n  offtarget_pool: {attribute: load, enabled: true}",
        ),
        (
            "summary",
            "summary: {report_name: rna_report, attributes: [load]}",
        ),
    ]);
    assert_has(
        &m,
        &[
            "experiment { target rna hybridize probes at hyb }",
            "measure load = offtarget_load(p)",
            "offtarget_pool(load)",
        ],
    );
    let a = upl_check::analyze(upl(&m));
    assert!(!a.has_errors(), "{:?}", a.diagnostics);
    // `enabled: false` drops the step.
    let m = run(&[
        ("hybridization", hyb),
        (
            "attributes",
            "attributes:\n  load: {target: p, type: offtarget_load}",
        ),
        (
            "post_process",
            "post_process:\n  offtarget_pool: {attribute: load, enabled: false}",
        ),
        ("summary", ""),
    ]);
    assert!(!upl(&m).contains("offtarget_pool"), "{}", upl(&m));

    // offtarget_load with `scope: genome` takes no sample (E0533): it is left out, with a note.
    let m = run(&[
        ("hybridization", hyb),
        ("gene_expression", expression),
        (
            "attributes",
            "attributes:\n  load: {target: p, type: offtarget_load, scope: genome}",
        ),
        ("post_process", ""),
        ("summary", ""),
    ]);
    assert_has(&m, &["measure load = offtarget_load(p, scope: genome)"]);
    assert!(has(&m, "M0017"));
    assert!(!upl_check::analyze(upl(&m)).has_errors());
}

/// What the checker rejects of the off-target extension is a migration error with the line.
#[test]
fn offtarget_errors() {
    let hyb = "hybridization: {temperature_c: 37, na_mM: 390, probe_nM: 2.6}";
    let expression = "gene_expression: {table: quant.sf, level: transcript, transcript_column: Name, value_column: TPM, min_value: 1}";
    let fails = |sections: &[(&str, &str)], what: &str| {
        let mut all = vec![("hybridization", hyb), ("summary", "")];
        all.extend_from_slice(sections);
        let m = run(&all);
        assert!(m.output.is_none(), "{}", m.render("test"));
        let d = m
            .diagnostics
            .iter()
            .find(|d| d.code == "M0002")
            .unwrap_or_else(|| panic!("{}", m.render("test")));
        assert!(d.message.contains(what), "{}", d.message);
        assert!(d.line > 0);
    };
    // specificity needs an `expression:` sample, so `gene_expression`.
    fails(
        &[
            (
                "attributes",
                "attributes:\n  spec: {target: p, type: specificity}",
            ),
            ("post_process", ""),
        ],
        "specificity needs the protocol's `gene_expression`",
    );
    // ... and so has no `scope: genome`, and no `exclude`.
    fails(
        &[
            ("gene_expression", expression),
            (
                "attributes",
                "attributes:\n  spec: {target: p, type: specificity, scope: genome}",
            ),
            ("post_process", ""),
        ],
        "no `scope: genome`",
    );
    fails(
        &[
            ("gene_expression", expression),
            (
                "attributes",
                "attributes:\n  spec: {target: p, type: specificity, exclude: none}",
            ),
            ("post_process", ""),
        ],
        "`exclude` applies to offtarget_dg and offtarget_load only",
    );
    fails(
        &[
            (
                "attributes",
                "attributes:\n  o: {target: p, type: offtarget_dg, scope: exome}",
            ),
            ("post_process", ""),
        ],
        "scope must be transcriptome or genome",
    );
    fails(
        &[
            (
                "attributes",
                "attributes:\n  o: {target: p, type: offtarget_dg, min_bound_pct: 0}",
            ),
            ("post_process", ""),
        ],
        "min_bound_pct must be",
    );
    fails(
        &[
            (
                "attributes",
                "attributes:\n  o: {target: p, type: offtarget_dg, seed: one_mismatch, seed_floor: 10}",
            ),
            ("post_process", ""),
        ],
        "seed_floor must be a whole number of bases from 12",
    );
    fails(
        &[
            (
                "attributes",
                "attributes:\n  o: {target: p, type: offtarget_dg, seed: fuzzy}",
            ),
            ("post_process", ""),
        ],
        "seed must be exact or one_mismatch",
    );
    // offtarget_pool: an offtarget_load or specificity attribute; min_value needs a sample.
    fails(
        &[
            (
                "attributes",
                "attributes:\n  o: {target: p, type: offtarget_dg}",
            ),
            (
                "post_process",
                "post_process:\n  offtarget_pool: {attribute: o}",
            ),
        ],
        "not an offtarget_load or specificity attribute",
    );
    fails(
        &[
            (
                "attributes",
                "attributes:\n  load: {target: p, type: offtarget_load}",
            ),
            (
                "post_process",
                "post_process:\n  offtarget_pool: {attribute: load, min_value: 1}",
            ),
        ],
        "has no sample",
    );
    fails(
        &[
            (
                "attributes",
                "attributes:\n  load: {target: p, type: offtarget_load}",
            ),
            (
                "post_process",
                "post_process:\n  offtarget_pool: {attribute: load, max_per_gene: 1}",
            ),
        ],
        "unknown offtarget_pool option `max_per_gene`",
    );
    // Without `hybridization` there are no conditions to measure at.
    let m = run(&[(
        "attributes",
        "attributes:\n  o: {target: p, type: offtarget_dg}",
    )]);
    assert!(m.output.is_none() && has(&m, "M0002"));
    // The off-target options on another attribute are unknown options, as in 0.7.0.
    let m = run(&[(
        "attributes",
        "attributes:\n  gc: {target: target_region, type: gc_content, scope: genome}",
    )]);
    assert!(
        m.output.is_some() && has(&m, "M0003"),
        "{}",
        m.render("test")
    );
}

#[test]
fn hybridization_block_and_filter_units() {
    let m = run(&[
        ("hybridization", "hybridization: {temperature_c: 37, na_mM: 390, formamide_pct: 10, probe_nM: 2.6, dntp_mM: 0}"),
        ("attributes", "attributes:\n  gc: {target: target_region, type: gc_content}\n  tm: {target: target_region, type: annealing_temperature}\n  fs: {target: p, type: fold_score}"),
        ("post_process", "post_process:\n  filters:\n    tm: {condition: tm >= 37}\n    fs: {condition: 'fs <= 21.5'}"),
    ]);
    assert_has(
        &m,
        &[
            "conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 10 %)",
            "require tm >= 37 C",
            "require fs <= 21.5 kcal/mol",
        ],
    );
    assert!(!has(&m, "M0006"));
}

#[test]
fn tm_method_and_override_become_a_second_conditions() {
    let m = run(&[
        ("hybridization", "hybridization: {temperature_c: 37, na_mM: 390, formamide_pct: 30, dntp_mM: 0}"),
        ("attributes", "attributes:\n  gc: {target: target_region, type: gc_content}\n  tm: {target: target_region, type: annealing_temperature, tm_method: merfish_design, hybridization: {na_mM: 300, probe_nM: 5}}\n  tm2: {target: p, type: annealing_temperature, tm_method: oligominer}"),
    ]);
    assert_has(
        &m,
        &[
            "conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 50 nM, formamide: 30 %)",
            "conditions hyb_tm(sodium: 300 mM, probe: 5 nM)",
            "measure tm = tm(site, at: hyb_tm, method: merfish_design)",
            "measure tm2 = tm(p, at: hyb, method: oligominer)",
        ],
    );
    assert!(has(&m, "M0007") && has(&m, "M0006"));
    // Different methods: no automatic tm_diff.
    assert!(!has(&m, "M0018"));
}

#[test]
fn rna_dna_dg37_orientation() {
    let m = run(&[(
        "attributes",
        "attributes:\n  gc: {target: target_region, type: gc_content}\n  dg: {target: target_region, type: rna_dna_dg37, sequence: target}\n  dg2: {target: target_region, type: rna_dna_dg37}\n  dg3: {target: p, type: rna_dna_dg37}",
    )]);
    assert_has(
        &m,
        &[
            "measure dg = rna_dna_dg37(rc(site))",
            "measure dg2 = rna_dna_dg37(site)",
            "measure dg3 = rna_dna_dg37(p)",
        ],
    );
    assert_eq!(
        m.diagnostics.iter().filter(|d| d.code == "M0019").count(),
        1
    );
}

#[test]
fn mapped_genes_defaults_are_written_out() {
    let m = run(&[(
        "attributes",
        "attributes:\n  gc: {target: target_region, type: gc_content}\n  g1: {target: target_region, type: mapped_genes, aligner: bowtie, threads: 8}\n  g2: {target: target_region, type: n_mapped_genes, aligner: bowtie2, strand: sense}\n  g3: {target: target_region, type: mapped_genes, aligner: bowtie, max_mismatches: 1, strand: antisense, exempt_copies: true}\n  g4: {target: target_region, type: mapped_genes, aligner: bowtie, exempt_copies: {kmer: 25, min_shared: 0.8}}",
    )]);
    assert_has(&m, &[
        "measure g1 = mapped_genes(site, method: end_to_end, mismatches: 2, strand: both)",
        "measure g2 = mapped_genes(site, method: local, strand: sense)",
        "measure g3 = mapped_genes(site, method: end_to_end, mismatches: 1, strand: antisense, exempt: copies())",
        "exempt: copies(kmer: 25 nt, shared: 0.8)",
    ]);
    assert!(has(&m, "M0020"));
    assert!(m.exact);
}

#[test]
fn mapped_genes_oligos_and_layout_with_variable_lengths() {
    let m = run(&[
        ("extracts", "extracts:\n  target_region:\n    source: CDS\n    transcripts: mane\n    length: [40, 46]\n    layout:\n      template: '{left}{gap}{right}'\n      parts:\n        left: {length: [19, 25]}\n        gap: {length: [1, 2]}\n        right: {length: [19, 25]}"),
        ("probes", "probes:\n  a:\n    template: '{b}'\n    parts:\n      b: {expr: \"rc(target_parts['left'])\"}\n  c:\n    template: '{b}{g}'\n    parts:\n      b: {expr: \"rc(target_parts['right'])\"}\n      g: {expr: \"target_parts['gap']\"}"),
        ("attributes", "attributes:\n  gc: {target: target_parts.left, type: gc_content}\n  g: {target: target_region, type: mapped_genes, aligner: bowtie, strand: sense, oligos: [[left, gap], right], max_gap: 5}"),
    ]);
    assert_has(&m, &[
        "site = windows( cds(transcripts: mane), length: 40 nt .. 46 nt, parts: [left 19 nt .. 25 nt, gap 1 nt .. 2 nt, right 19 nt .. 25 nt] )",
        "oligo a = rc(site.left)",
        "oligo c = rc(site.right) + site.gap",
        "measure gc = gc(site.left)",
        "binding: [site.left + site.gap, site.right], max_gap: 5 nt",
    ]);
    assert!(m.exact, "{}", m.render("t"));
}

#[test]
fn mapped_sites_kmer_count_and_the_num_column() {
    let m = dna(&[
        ("attributes", "attributes:\n  sites: {target: p.b, type: mapped_sites, aligner: bowtie2}\n  kc: {target: p.b, type: kmer_count, aligner: jellyfish, kmer_len: 18, strand: sense, size: 1G, locus_only: true}\n  kd: {target: target_region, type: kmer_count, aligner: jellyfish}"),
        ("post_process", "post_process:\n  filters:\n    u: {condition: sites_num == 1}\n    k: {condition: kc <= 4}\n  sorts: {is_ascending: [sites_num]}"),
        ("summary", "summary: {report_name: dna_report, attributes: [kc]}"),
    ]);
    assert_has(
        &m,
        &[
            "region \"chr1:1000-90000\"",
            "site = windows(genome(), length: 40 nt)",
            "measure sites = mapped_sites(p_b)",
            "measure kc = kmer_count(p_b, k: 18 nt, strand: sense, scope: locus)",
            "measure kd = kmer_count(site)",
            "require sites == 1",
            "require kc <= 4",
            "order(sites ascending)",
            "report: dna",
        ],
    );
    assert!(m.exact, "{}", m.render("t"));
}

#[test]
fn difference_and_automatic_tm_diff() {
    let attrs = "attributes:\n  t1: {target: target_region, type: annealing_temperature}\n  t2: {target: p, type: annealing_temperature}\n  bal: {type: difference, of: [t1, t2]}";
    let m = run(&[
        ("attributes", attrs),
        (
            "post_process",
            "post_process:\n  remove_overlap: {location_interval: 0, prefer: bal}",
        ),
        ("summary", "summary: {attributes: [t1]}"),
    ]);
    assert_has(
        &m,
        &["measure bal = spread(t1, t2)", "spacing(0 nt, prefer: bal)"],
    );
    assert!(has(&m, "M0018") && !upl(&m).contains("tm_diff"));
    // Read by a filter: declared.
    let m = run(&[
        ("attributes", attrs),
        (
            "post_process",
            "post_process:\n  filters:\n    d: {condition: tm_diff <= 5}",
        ),
        ("summary", "summary: {attributes: [t1]}"),
    ]);
    assert_has(
        &m,
        &["measure tm_diff = spread(t1, t2)", "require tm_diff <= 5 C"],
    );
    assert!(m.exact);
}

#[test]
fn blocks_attribute_is_dropped_with_a_warning() {
    let m = run(&[("attributes", "attributes:\n  gc: {target: target_region, type: gc_content}\n  bl: {target: target_region, type: blocks}")]);
    assert!(has(&m, "M0027") && !m.exact);
    assert!(!upl(&m).contains("blocks"));
}

#[test]
fn steps_are_written_in_the_fixed_order() {
    let m = run(&[
        ("attributes", "attributes:\n  gc: {target: target_region, type: gc_content}\n  tm: {target: target_region, type: annealing_temperature}"),
        ("post_process", "post_process:\n  sorts: {is_ascending: [gc], is_descending: [tm]}\n  equal_space:\n    number_desired: 30\n    GAPDH: {number_desired: 12}\n  remove_overlap: {location_interval: 3}\n  filters:\n    gc: {condition: gc >= 0.4}"),
    ]);
    let text = upl(&m);
    let pos = |s: &str| text.find(s).unwrap_or_else(|| panic!("{s} in {text}"));
    assert!(pos("spacing(3 nt)") < pos("take_evenly(30, per_target: {GAPDH: 12})"));
    assert!(pos("take_evenly") < pos("order(gc ascending, tm descending)"));
    assert!(has(&m, "M0010") && m.exact);
}

#[test]
fn off_target_pool_is_ranked_by_the_sort_keys() {
    let m = run(&[
        ("attributes", "attributes:\n  gc: {target: target_region, type: gc_content}\n  genes: {target: target_region, type: mapped_genes, aligner: bowtie, strand: sense}"),
        ("post_process", "post_process:\n  remove_overlap: {location_interval: 0}\n  off_target_pool: {attribute: genes, max_probes_per_gene: 3}\n  equal_space: {number_desired: 10}\n  sorts: {is_ascending: [genes, gc]}"),
    ]);
    let text = upl(&m);
    // 0.7.0 visits the pool by the sort keys and moves no row: the keys are the `rank:` of
    // `pool_limit`, and `order` stays the last step (python-behaviours 31).
    let pool = text
        .find("pool_limit(genes, max_per_gene: 3, rank: [genes ascending, gc ascending])")
        .expect("pool_limit with its rank");
    let order = text.find("order(genes ascending, gc ascending)").unwrap();
    assert_eq!(text.matches("order(").count(), 1, "{text}");
    assert!(pool < text.find("take_evenly(10)").unwrap() && pool < order);
    assert!(has(&m, "M0010") && m.exact, "{}", m.render("t"));
}

#[test]
fn off_target_pool_without_sorts_has_no_rank() {
    let m = run(&[
        ("attributes", "attributes:\n  gc: {target: target_region, type: gc_content}\n  genes: {target: target_region, type: mapped_genes, aligner: bowtie, strand: sense}"),
        ("post_process", "post_process:\n  off_target_pool: {attribute: genes, max_probes_per_gene: 1}\n  sorts: {is_descending: [missing]}"),
    ]);
    let text = upl(&m);
    assert!(
        text.contains("pool_limit(genes, max_per_gene: 1)"),
        "{text}"
    );
    assert!(!text.contains("rank:"), "{text}");
}

#[test]
fn cross_hybridization_options() {
    let m = run(&[
        ("probes", "probes:\n  a:\n    template: '{b}{t}'\n    parts:\n      b: {expr: 'rc(target_region[0:15])'}\n      t: {expr: \"encoding[target]['BC']\"}\n  c:\n    template: '{t}{b}'\n    parts:\n      t: {expr: rc(a.t)}\n      b: {expr: 'rc(target_region[15:30])'}"),
        ("post_process", "post_process:\n  cross_hybridization:\n    aligner: blastn\n    perc_identity: 90\n    coverage: 50\n    min_alignment_length: 12\n    strategy: remove_by_larger_region\n    allowed_interactions:\n      - {parts: [a.t, c.t], scope: unit}\n      - {parts: [a, c], scope: pool}"),
    ]);
    assert_has(&m, &[
        "cross_hybridization( identity: 90 %, coverage: 50 %, min_length: 12 nt, strategy: by_larger_region, oligos: [a, c], allow: [within_unit(a_t, c_t), across_pool(a, c)] )",
        "part a_t = encoding.BC",
        "part c_t = rc(a_t)",
        "oligo c = c_t + rc(site[16 .. 30])",
    ]);
    assert!(m.exact, "{}", m.render("t"));
}

#[test]
fn homogeneity_needs_a_seed() {
    let pp = "post_process:\n  homogeneity:\n    number_desired: 4\n    properties: {gc: 1.0}\n    normalization: zscore\n    n_iterations: 200\n";
    let m = run(&[("post_process", &format!("{pp}    random_seed: 7"))]);
    assert_has(
        &m,
        &["take_uniform(4, by: {gc: 1.0}, normalize: zscore, iterations: 200, seed: 7)"],
    );
    assert!(m.exact);
    let m = run(&[("post_process", pp)]);
    assert_has(&m, &["// TODO(migrate): 0.7.0 ran unseeded", "seed: 0"]);
    assert!(has(&m, "M0021") && !m.exact);
}

#[test]
fn isoform_coverage_is_last_and_disabled_steps_are_dropped() {
    let m = run(&[(
        "post_process",
        "post_process:\n  isoform_coverage: {min_probes_per_isoform: 2}\n  cross_hybridization: {enabled: false, perc_identity: 90}\n  equal_space: {}\n  remove_overlap: {location_interval: }\n  sorts: {is_ascending: [gc]}",
    )]);
    let text = upl(&m);
    assert!(
        text.find("order(gc ascending)").unwrap()
            < text.find("isoform_coverage(min_probes: 2)").unwrap()
    );
    assert!(
        !text.contains("cross_hybridization")
            && !text.contains("take_evenly")
            && !text.contains("spacing")
    );
    assert_eq!(
        m.diagnostics.iter().filter(|d| d.code == "M0008").count(),
        3
    );
    assert!(m.exact);
}

#[test]
fn avoid_otp_groups_targets_and_is_dropped_for_rna() {
    let m = dna(&[
        ("targets", "targets: ['chr1:1000-90000', 'chr2:5-9000']"),
        ("attributes", "attributes:\n  sites: {target: p.b, type: mapped_sites, aligner: bowtie2}"),
        ("post_process", "post_process:\n  avoid_otp:\n    chr1:1000-90000: {target_regions: ['chr1:1000-90000'], density_thresh: 1e-5}\n    chr2:5-9000: {target_regions: ['chr2:5-9000'], density_thresh: 1e-5}"),
        ("summary", "summary: {report_name: dna_report, attributes: []}"),
    ]);
    assert_has(&m, &["avoid_clusters( sites, on_target: {\"chr1:1000-90000\": [\"chr1:1000-90000\"], \"chr2:5-9000\": [\"chr2:5-9000\"]}, density: 0.00001 )"]);
    assert!(m.exact, "{}", m.render("t"));
    let m = dna(&[
        ("attributes", "attributes:\n  sites: {target: p.b, type: mapped_sites, aligner: bowtie2}"),
        ("post_process", "post_process:\n  avoid_otp:\n    chr1:1000-90000: {target_regions: ['chr1:1000-90000'], search_range: [-5000, 2000], avoid_target_overlap: false}"),
        ("summary", "summary: {report_name: dna_report, attributes: []}"),
    ]);
    assert_has(
        &m,
        &["upstream: 5000 nt, downstream: 2000 nt, overlap_target: false"],
    );
    let m = run(&[("post_process", "post_process:\n  avoid_otp: {GAPDH: {target_regions: ['chr1:1-2']}}\n  remove_overlap: {location_interval: 1}")]);
    assert!(has(&m, "M0009") && m.exact && !upl(&m).contains("avoid_clusters"));
}

#[test]
fn negative_location_interval_is_an_overlap() {
    let m = run(&[(
        "post_process",
        "post_process:\n  remove_overlap: {location_interval: -5, prefer: gc}",
    )]);
    assert!(m.exact, "{}", upl(&m));
    assert_has(&m, &["spacing(overlap: 5 nt, prefer: gc)"]);
}

#[test]
fn nested_templates_and_cross_probe_reads() {
    let m = run(&[(
        "probes",
        "probes:\n  circle:\n    template: '{arm}{mid}'\n    parts:\n      arm: {length: 13, expr: 'rc(target_region[0:13])'}\n      mid:\n        template: '{one}N{two}'\n        parts:\n          one: {expr: \"encoding[target]['BC']\"}\n          two: {template: 'ACGT', parts: {}}\n  amp:\n    template: '{x}'\n    parts:\n      x: {expr: rc(circle.mid.one)}",
    )]);
    assert_has(
        &m,
        &[
            "part circle_mid_one = encoding.BC",
            "oligo circle = rc(site[1 .. 13]) + circle_mid_one + \"N\" + \"ACGT\"",
            "oligo amp = rc(circle_mid_one)",
            "emit circle, amp",
        ],
    );
    assert!(has(&m, "M0028") && m.exact);
}

#[test]
fn probe_index_becomes_index_and_cycle() {
    let m = run(&[(
        "probes",
        "probes:\n  p:\n    template: '{r0}{r1}{b}{c}'\n    parts:\n      r0: {expr: \"rc(encoding[target]['RO'][probe_index % 4])\"}\n      r1: {expr: \"encoding[target]['RO'][(probe_index + 3) % 4]\"}\n      b: {expr: rc(target_region)}\n      c: {expr: \"encoding[target]['RO'][2]\"}",
    )]);
    assert_has(&m, &[
        "table encoding(BC: seq, RO: seq[4])",
        "oligo p = rc(cycle(encoding.RO, index)) + cycle(encoding.RO, index + 3) + rc(site) + encoding.RO[3]",
    ]);
    assert!(m.exact);
}

#[test]
fn a_modulus_other_than_the_list_length_is_not_translated() {
    let m = run(&[(
        "probes",
        "probes:\n  p:\n    template: '{r}'\n    parts:\n      r: {expr: \"encoding[target]['RO'][probe_index % 2]\"}",
    )]);
    assert!(m.output.is_none());
    let d = m
        .diagnostics
        .iter()
        .find(|d| d.code == "M0025")
        .expect("M0025");
    assert_eq!(d.severity, Severity::Error);
    assert_eq!(d.path, "probes.p.parts.r.expr");
    assert_eq!(d.line, 11);
    assert!(d.message.contains("probe_index % 2") && d.message.contains("4 elements"));
}

#[test]
fn slices_become_one_based_and_inclusive() {
    let m = run(&[(
        "probes",
        "probes:\n  p:\n    template: '{a}{b}{c}{d}{e}{f}{g}{h}'\n    parts:\n      a: {expr: 'target_region[0:13]'}\n      b: {expr: 'target_region[13:26]'}\n      c: {expr: 'target_region[-13:]'}\n      d: {expr: 'target_region[:5]'}\n      e: {expr: 'target_region[4:-2]'}\n      f: {expr: 'target_region[7]'}\n      g: {expr: 'target_region[-1]'}\n      h: {expr: \"(target_region + 'AC')[2:]\"}",
    )]);
    assert_has(&m, &[
        "site[1 .. 13] + site[14 .. 26] + site[-13 .. -1] + site[1 .. 5] + site[5 .. -3] + site[8 .. 8] + site[-1 .. -1] + (site + \"AC\")[3 .. -1]",
    ]);
    assert!(m.exact);
}

#[test]
fn reverse_full_slice_and_untranslatable_steps() {
    let m = run(&[("probes", "probes:\n  p:\n    template: '{a}{b}'\n    parts:\n      a: {expr: 'target_region[::-1]'}\n      b: {expr: 'target_region[:]'}")]);
    assert_has(&m, &["oligo p = reverse(site) + site"]);
    let m = run(&[(
        "probes",
        "probes:\n  p:\n    template: '{a}'\n    parts:\n      a: {expr: 'target_region[::2]'}",
    )]);
    assert!(m.output.is_none() && has(&m, "M0024"));
    // A slice beyond the window is clipped by Python and rejected by the checker.
    let m = run(&[(
        "probes",
        "probes:\n  p:\n    template: '{a}'\n    parts:\n      a: {expr: 'target_region[0:99]'}",
    )]);
    assert!(m.output.is_none() && has(&m, "M0099"), "{}", m.render("t"));
}

#[test]
fn sequence_patterns_become_base_patterns() {
    let m = run(&[(
        "post_process",
        "post_process:\n  filters:\n    runs: {type: sequence_pattern, target: target_region, exclude_patterns: [AAAAA, 'GCT[ACGT]AGC', '^[GC]{2}']}\n    nb: {type: sequence_pattern, target: 'p:b', exclude_patterns: [N]}",
    )]);
    assert_has(
        &m,
        &[
            "measure runs = matches(site, \"A{5}|GCTNAGC|^S{2}\")",
            "require not runs",
            "measure nb_definite = matches(p_b, \"^N{1,}$\")",
            "require nb_definite",
        ],
    );
    assert!(has(&m, "M0022") && m.exact);
}

#[test]
fn a_pattern_without_a_base_pattern_is_reported() {
    let m = run(&[(
        "post_process",
        "post_process:\n  filters:\n    f: {type: sequence_pattern, target: target_region, exclude_patterns: ['(A)\\1', 'CCCC']}",
    )]);
    assert_has(
        &m,
        &[
            "measure f = matches(site, \"C{4}\")",
            "// TODO(migrate): exclude_patterns without a base pattern",
        ],
    );
    let d = m
        .diagnostics
        .iter()
        .find(|d| d.code == "M0023")
        .expect("M0023");
    assert!(d.message.contains("back-references") && d.line == 16 && !m.exact);
}

#[test]
fn legacy_overlap_becomes_step() {
    let m = run(&[(
        "extracts",
        "extracts:\n  target_region: {source: UTR, length: 40, overlap: 15}",
    )]);
    assert_has(&m, &["site = windows(utr(), length: 40 nt, step: 25 nt)"]);
    assert!(has(&m, "M0036") && m.exact);
}

#[test]
fn literal_targets_use_the_literal_source() {
    let m = run(&[
        ("targets", "targets:\n  - reporter: ACGTACGTACGTACGTACGTACGTACGTACGTACGT\n  - other-one: TTGACGTACGTACGTACGTACGTACGTACGTACGTAA"),
        ("encoding", "encoding: {}"),
    ]);
    assert_has(
        &m,
        &[
            "sequence reporter = \"ACGTACGTACGTACGTACGTACGTACGTACGTACGT\"",
            "sequence \"other-one\" = \"TTGACG",
            "site = windows(literal(), length: 30 nt)",
        ],
    );
    assert!(m.exact, "{}", m.render("t"));
}

#[test]
fn region_targets_and_masking() {
    let m = dna(&[("extracts", "extracts:\n  target_region: {source: genome, length: [35, 41], masked: drop, mask: repeats.bed, transcripts: mane}")]);
    assert_has(
        &m,
        &["site = windows(genome(masked: drop, mask: \"repeats.bed\"), length: 35 nt .. 41 nt)"],
    );
    assert!(has(&m, "M0016"));
    let m = dna(&[("targets", "targets: [GAPDH]")]);
    assert!(m.output.is_none() && has(&m, "M0002"));
}

#[test]
fn encoding_lists_per_target_and_dropped_labels() {
    let m = run(&[
        ("targets", "targets: [GAPDH, 'HLA-A']"),
        ("encoding", "encoding:\n  GAPDH: {amp: B1, BC: ACGT, RO: [AAAA, CCCC], n: 3}\n  HLA-A: {amp: B2, BC: acgu, RO: [GGGG, TTTT], n: 4}"),
        ("probes", "probes:\n  p:\n    template: '{a}{b}'\n    parts:\n      a: {expr: \"encoding[target]['BC']\"}\n      b: {expr: \"encoding[target]['RO'][-1]\"}"),
    ]);
    assert_has(
        &m,
        &[
            "gene GAPDH with encoding GAPDH",
            "gene \"HLA-A\" with encoding \"HLA-A\"",
            "table encoding(BC: seq, RO: seq[2], n: int)",
            "GAPDH = [\"ACGT\", [\"AAAA\", \"CCCC\"], 3]",
            "\"HLA-A\" = [\"ACGT\", [\"GGGG\", \"TTTT\"], 4]",
            "oligo p = encoding.BC + encoding.RO[2]",
        ],
    );
    // The label is dropped with a note; the lower-case RNA sequence is a warning.
    assert!(has(&m, "M0013") && has(&m, "M0026") && !m.exact);
}

#[test]
fn a_missing_encoding_key_is_an_error() {
    let m = run(&[("probes", "probes:\n  p:\n    template: '{a}'\n    parts:\n      a: {expr: \"encoding[target]['nope']\"}")]);
    assert!(m.output.is_none());
    assert!(m
        .diagnostics
        .iter()
        .any(|d| d.code == "M0012" && d.severity == Severity::Error && d.line == 11));
}

#[test]
fn modifications_become_modify() {
    let m = run(&[(
        "probes",
        "probes:\n  p:\n    template: '{b}'\n    parts:\n      b: {expr: rc(target_region)}\n    modifications:\n      5prime: phosphate\n      3prime: {type: fluorophore, name: Quasar 670}\n      internal:\n        - {type: phosphorothioate, after_base: 3}\n        - {type: disulfide, after_base: 10}",
    )]);
    assert_has(&m, &["modify p( five_prime: phosphate, three_prime: fluorophore(\"Quasar 670\"), internal: [phosphorothioate(after: 3), disulfide(after: 10)] )"]);
    assert!(m.exact, "{}", m.render("t"));
}

#[test]
fn gene_expression_is_named_on_every_mapped_genes() {
    let m = run(&[
        ("gene_expression", "gene_expression: {table: quant.sf, level: transcript, transcript_column: Name, value_column: TPM, min_value: 1, min_fraction_of_target: 0.05, absent: ignore}"),
        ("attributes", "attributes:\n  gc: {target: target_region, type: gc_content}\n  g: {target: target_region, type: mapped_genes, aligner: bowtie2, strand: sense}"),
    ]);
    assert_has(&m, &[
        "sample expressed( file: \"quant.sf\", level: transcripts, ids: [\"Name\"], value: \"TPM\", min_value: 1, min_fraction_of_target: 0.05, absent: ignore )",
        "measure g = mapped_genes(site, method: local, strand: sense, expression: expressed)",
    ]);
    assert!(has(&m, "M0017") && m.exact, "{}", m.render("t"));
    // Without the column names 0.7.0 reads them off the file: a marked placeholder.
    let m = run(&[
        ("gene_expression", "gene_expression: {table: tpm.tsv, min_value: 1}"),
        ("attributes", "attributes:\n  gc: {target: target_region, type: gc_content}\n  g: {target: target_region, type: mapped_genes, aligner: bowtie2}"),
    ]);
    assert_has(
        &m,
        &["// TODO(migrate): name the id column(s)", "ids: [\"TODO\"]"],
    );
    assert!(has(&m, "M0005") && !m.exact);
}

#[test]
fn a_filter_on_an_undeclared_column_is_an_error_and_a_sort_key_is_dropped() {
    // U-Probe stops the run on a filter that names no column: so does `migrate`.
    let m = run(&[("post_process", "post_process:\n  filters:\n    gc: {condition: gc >= 0.4}\n    typo: {condition: target_gcc <= 0.6}")]);
    let d = m
        .diagnostics
        .iter()
        .find(|d| d.code == "M0002")
        .expect("M0002");
    assert_eq!(
        (d.path.as_str(), d.severity),
        ("post_process.filters.typo", Severity::Error)
    );
    assert!(m.output.is_none() && d.message.contains("no column `target_gcc`"));
    // A sort key that is no column is dropped; the other keys keep their own direction.
    let m = run(&[("post_process", "post_process:\n  filters:\n    gc: {condition: gc >= 0.4}\n  sorts: {is_ascending: [nope], is_descending: [gc]}")]);
    assert_has(&m, &["require gc >= 0.4", "order(gc descending)"]);
    let d = m
        .diagnostics
        .iter()
        .find(|d| d.code == "M0011")
        .expect("M0011");
    assert_eq!(
        (d.path.as_str(), d.severity),
        ("post_process.sorts", Severity::Warning)
    );
    assert!(d.message.contains("skips it silently") && !m.exact);
}

#[test]
fn an_unknown_top_level_key_is_a_diagnostic() {
    let m = run(&[
        ("barcodes", "barcodes: [AAA]"),
        ("species", "species: human"),
        ("barcode_generation", "barcode_generation: {length: 8}"),
    ]);
    let d = m
        .diagnostics
        .iter()
        .find(|d| d.code == "M0003")
        .expect("M0003");
    assert_eq!((d.path.as_str(), d.line), ("barcodes", 18));
    assert_eq!(
        m.diagnostics.iter().filter(|d| d.code == "M0032").count(),
        2
    );
    assert!(!m.exact && m.output.is_some());
}

#[test]
fn missing_attributes_are_generated_for_rna() {
    let sections = [
        ("attributes", ""),
        ("post_process", ""),
        ("summary", ""),
        (
            "hybridization",
            "hybridization: {temperature_c: 40, na_mM: 390}",
        ),
    ];
    let m = run(&sections);
    assert_has(&m, &[
        "measure target_tm = tm(site, at: hyb)",
        "// TODO(migrate): generated by 0.7.0 from the genome entry",
        "measure target_mapped_genes = mapped_genes(site, method: end_to_end, mismatches: 2, strand: sense)",
        "measure p_b_self_match = self_match(p_b)",
        "require target_gc in 0.2 .. 0.8",
        "require target_tm in 40 C .. 80 C",
        "require target_mapped_genes <= 4",
        "require p_gc in 0.2 .. 0.8",
        "order( target_gc ascending, target_tm ascending, target_mapped_genes ascending,",
        "summary( columns: [target_gc, target_tm, target_fold, target_self_match, target_mapped_genes, p_gc, p_tm, p_fold, p_b_gc, p_b_tm, p_b_fold], report: rna )",
    ]);
    assert_eq!(
        m.diagnostics.iter().filter(|d| d.code == "M0004").count(),
        3
    );
    assert!(has(&m, "M0005") && !m.exact);
    // The genome entry settles it when it has no Bowtie 1 index.
    let options = Options {
        genomes: Some("hg38: {fasta: a.fa, align_index: [bowtie2]}".into()),
        uprobe: false,
        codebook: false,
    };
    let m = migrate(&doc(&sections), &options);
    assert_has(
        &m,
        &["measure target_mapped_genes = mapped_genes(site, method: local, strand: both)"],
    );
    assert!(!has(&m, "M0005") && m.exact, "{}", m.render("t"));
}

#[test]
fn missing_attributes_are_generated_for_dna() {
    let m = dna(&[
        ("attributes", ""),
        ("post_process", "post_process: {filters: {}}"),
        ("summary", ""),
    ]);
    assert_has(
        &m,
        &[
            "measure target_kmer_count = kmer_count(site, k: 35 nt)",
            "measure p_b_mapped_sites = mapped_sites(p_b)",
            "measure p_b_kmer_count = kmer_count(p_b, k: 35 nt)",
            "require target_kmer_count <= 100",
            "require p_b_tm in 50 C .. 90 C",
            "report: dna",
        ],
    );
    assert!(!upl(&m).contains("measure p_gc"));
    assert!(has(&m, "M0008") && m.exact, "{}", m.render("t"));
}

#[test]
fn exon_source_and_ignored_options() {
    let m = run(&[("extracts", "extracts:\n  target_region: {source: exon, length: 30, masked: drop, transcripts: [ENST00000229239.10]}")]);
    assert_has(
        &m,
        &["site = windows(cds(transcripts: [\"ENST00000229239.10\"]), length: 30 nt)"],
    );
    assert!(has(&m, "M0015") && has(&m, "M0016") && m.exact);
}

#[test]
fn an_index_dependent_attribute_cannot_be_filtered() {
    let m = run(&[
        ("probes", "probes:\n  p:\n    template: '{r}{b}'\n    parts:\n      r: {expr: \"encoding[target]['RO'][probe_index % 4]\"}\n      b: {expr: rc(target_region)}"),
        ("attributes", "attributes:\n  gc: {target: target_region, type: gc_content}\n  pgc: {target: p, type: gc_content}"),
        ("post_process", "post_process:\n  filters:\n    pgc: {condition: pgc <= 0.6}\n  sorts: {is_ascending: [pgc, gc]}"),
    ]);
    assert_has(&m, &["measure pgc = gc(p)", "order(gc ascending)"]);
    assert!(!upl(&m).contains("require"));
    assert!(m.diagnostics.iter().filter(|d| d.code == "M0014").count() == 2 && !m.exact);
}

#[test]
fn conditions_are_read_as_u_probe_reads_them() {
    let m = run(&[
        ("attributes", "attributes:\n  gc: {target: target_region, type: gc_content}\n  g: {target: target_region, type: mapped_genes, aligner: bowtie2}"),
        ("post_process", "post_process:\n  filters:\n    a: {condition: [gc >= 0.25, 'gc<0.75']}\n    b: {condition: g <= 4.5}\n    c: {condition: gc >= 1e-5}\n    d: {condition: 'gc >= 0.6 & gc <= 0.4'}"),
    ]);
    assert_has(
        &m,
        &[
            "require gc >= 0.25",
            "require gc < 0.75",
            "require g <= 4",
            "require gc >= 0.00001",
            "require gc >= 0.6",
            "require gc <= 0.4",
        ],
    );
    assert!(!has(&m, "M0029"));
    // Text around a comparison and an unknown operator stop U-Probe: `migrate` refuses both.
    for condition in ["gc => 0.25", "gc >= 0.25 or gc <= 0.1", "gc >= 40%"] {
        let m = run(&[(
            "post_process",
            &format!("post_process:\n  filters:\n    a: {{condition: '{condition}'}}"),
        )]);
        assert!(m.output.is_none() && has(&m, "M0002"), "{condition}");
    }
}

#[test]
fn meta_is_carried_to_comments_and_provenance() {
    let m = run(&[
        ("description", ""),
        ("meta", "meta:\n  technology: Test FISH\n  description: >-\n    A probe of 30 nt\n    at 37 \u{b0}C.\n  citations:\n    - {short: 'Raj et al. 2008, Nat Methods', doi: 10.1038/nmeth.1253}\n  parameter_sources:\n    - {parameter: extracts.target_region.length, source: 'Raj 2008, Fig. 1 (17-22 nt). A long explanation follows.', quote: never copied}\n    - {parameter: post_process.filters.gc, source: Xiao 2023}\n    - {parameter: attributes.gc.type, source: U-Probe}\n    - {parameter: something else, source: nowhere}\n  limitations: [none]"),
    ]);
    assert_has(
        &m,
        &[
            "// Technology: Test FISH",
            "// Citations:",
            "// - Raj et al. 2008, Nat Methods, doi:10.1038/nmeth.1253",
            "protocol protocol_1 \"A probe of 30 nt at 37 \u{b0}C.\"",
            "length: 30 nt from \"Raj 2008, Fig. 1\"",
            "measure gc = gc(site) from \"U-Probe\"",
            "require gc in 0.4 .. 0.6 from \"Xiao 2023\"",
            "// - something else: nowhere",
        ],
    );
    // A quote is in no `from`; the `meta` block holds it, like everything else.
    assert_eq!(upl(&m).matches("never copied").count(), 1);
    assert_has(
        &m,
        &[
            "//       quote: never copied",
            "//   limitations: [none]",
            "//   technology: Test FISH",
        ],
    );
    assert!(has(&m, "M0035") && m.exact, "{}", m.render("t"));
}

#[test]
fn unreadable_and_incomplete_protocols_fail_with_a_line() {
    let m = migrate("a: [1, 2\nb: }\n", &Options::default());
    assert!(m.output.is_none() && !m.exact);
    assert_eq!(
        (m.diagnostics[0].code, m.diagnostics[0].severity),
        ("M0001", Severity::Error)
    );
    assert!(m.diagnostics[0].line >= 1);
    let m = migrate("probes: {p: {template: ACGT}}\n", &Options::default());
    assert!(m.diagnostics[0]
        .message
        .contains("targets, extracts, encoding"));
    let json = m.to_json();
    assert!(json["output"].is_null() && json["exact"] == false);
    assert_eq!(json["diagnostics"][0]["code"], "M0002");
    assert_eq!(json["diagnostics"][0]["severity"], "error");
}

#[test]
fn names_become_identifiers() {
    let m = run(&[
        ("name", "name: seqFISH+ v2"),
        ("probes", "probes:\n  part:\n    template: '{b}'\n    parts:\n      b: {expr: rc(target_region)}"),
        ("attributes", "attributes:\n  gc: {target: target_region, type: gc_content}\n  site: {target: part, type: gc_content}\n  part_b: {target: part.b, type: length}"),
        ("summary", "summary: {attributes: [site, part_b]}"),
    ]);
    assert_has(
        &m,
        &[
            "protocol seqFISH__v2",
            "oligo part_ = part_b",
            "measure site_ = gc(part_)",
            "measure part_b_2 = length(part_b)",
            "summary(columns: [site_, part_b_2])",
        ],
    );
    assert!(has(&m, "M0033") && m.exact, "{}", m.render("t"));
}

#[test]
fn summary_options() {
    let m = run(&[
        ("attributes", "attributes:\n  gc: {target: target_region, type: gc_content}\n  len: {target: p, type: length}"),
        ("summary", "summary:\n  report_name: ''\n  report: {embed_raw: true}\n  attributes:\n    gc: {stats: [mean, median], group_by_target: true}\n    len: {stats: [mean, max]}\n    nope: {}"),
    ]);
    assert_has(
        &m,
        &["summary(columns: [gc, len], stats: [mean, max, median], embed_raw: true)"],
    );
    assert!(has(&m, "M0030") && has(&m, "M0011") && !m.exact);
}

#[test]
fn json_report_shape() {
    let m = run(&[("extra", "extra: 1")]);
    let json = m.to_json();
    assert!(json["output"]
        .as_str()
        .unwrap()
        .starts_with("// Migrated from"));
    assert_eq!(json["exact"], false);
    let d = &json["diagnostics"][0];
    assert_eq!(d["code"], "M0003");
    assert_eq!(d["severity"], "warning");
    assert_eq!(d["path"], "extra");
    assert_eq!(d["line"], 18);
    assert!(d["message"].as_str().unwrap().contains("ignored by 0.7.0"));
}

#[test]
fn every_code_is_documented() {
    let spec = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../spec/diagnostics.md"
    ))
    .unwrap();
    for (code, _) in upl_migrate::CODES {
        assert!(
            spec.contains(&format!("| `{code}` |")),
            "{code} is missing from spec/diagnostics.md"
        );
    }
}

#[test]
fn avoid_otp_pools_every_mapped_sites_attribute() {
    // 0.7.0 pools the hits of all mapped_sites attributes; `avoid_clusters` takes the list.
    let m = dna(&[
        ("attributes", "attributes:\n  sites: {target: p.b, type: mapped_sites, aligner: bowtie2}\n  whole: {target: p, type: mapped_sites, aligner: bowtie2}"),
        ("post_process", "post_process:\n  avoid_otp:\n    chr1:1000-90000: {target_regions: ['chr1:1000-90000']}"),
        ("summary", "summary: {report_name: dna_report, attributes: []}"),
    ]);
    assert_has(
        &m,
        &["avoid_clusters([sites, whole], on_target: {\"chr1:1000-90000\": [\"chr1:1000-90000\"]})"],
    );
    assert!(!has(&m, "M0034") && m.exact, "{}", m.render("t"));
    assert!(!upl(&m).contains("TODO"));
}

#[test]
fn encoding_integers_as_slice_bounds_and_list_indices() {
    const ENCODING: &str = "encoding:\n  GAPDH: {RO: [AAAA, CCCC, GGGG], n: 20, tail: -12, pick: 2, last: -1}\n  ACTB: {RO: [TTTT, ACAC, GTGT], n: 25, tail: -9, pick: 0, last: -3}";
    let probes = |b: &str| {
        format!("probes:\n  p:\n    template: '{{b}}'\n    parts:\n      b: {{expr: \"{b}\"}}")
    };
    let run_b = |b: &str| {
        run(&[
            ("targets", "targets: [GAPDH, ACTB]"),
            ("encoding", ENCODING),
            ("probes", &probes(b)),
        ])
    };
    // A positive end: Python `[0:n]` and UPL `[1 .. n]` name the same last base.
    let m = run_b("rc(target_region[0:encoding[target]['n']])");
    assert_has(
        &m,
        &[
            "table encoding(RO: seq[3], n: int, tail: int, pick: int, last: int)",
            "oligo p = rc(site[1 .. encoding.n])",
        ],
    );
    assert!(m.exact, "{}", m.render("t"));
    let m = run_b("target_region[3:encoding[target]['n']]");
    assert_has(&m, &["oligo p = site[4 .. encoding.n]"]);
    // A negative start is the same position in both.
    let m = run_b("target_region[encoding[target]['tail']:]");
    assert_has(&m, &["oligo p = site[encoding.tail .. -1]"]);
    assert!(m.exact, "{}", m.render("t"));
    // A 0-based list index is `cycle(list, k + 1)`, also from the end.
    let m = run_b("encoding[target]['RO'][encoding[target]['pick']]");
    assert_has(&m, &["oligo p = cycle(encoding.RO, encoding.pick + 1)"]);
    assert!(m.exact, "{}", m.render("t"));
    let m = run_b("encoding[target]['RO'][encoding[target]['last']]");
    assert_has(&m, &["oligo p = cycle(encoding.RO, encoding.last + 1)"]);
    assert!(m.exact, "{}", m.render("t"));
    // A row named explicitly is a constant.
    let m = run_b("target_region[0:encoding['ACTB']['n']]");
    assert_has(&m, &["oligo p = site[1 .. 25]"]);

    // What still has no UPL form: a 0-based start, a negative end, an index outside the list,
    // a bound beyond the window (caught by the checker).
    let m = run_b("target_region[encoding[target]['pick']:]");
    assert!(m.output.is_none() && has(&m, "M0024"), "{}", m.render("t"));
    let m = run_b("target_region[0:encoding[target]['tail']]");
    assert!(m.output.is_none() && has(&m, "M0024"), "{}", m.render("t"));
    let m = run_b("encoding[target]['RO'][encoding[target]['n']]");
    assert!(m.output.is_none() && has(&m, "M0012"), "{}", m.render("t"));
    let m = run(&[
        ("targets", "targets: [GAPDH, ACTB]"),
        ("encoding", &ENCODING.replace("n: 25", "n: 31")),
        ("probes", &probes("target_region[0:encoding[target]['n']]")),
    ]);
    assert!(m.output.is_none() && has(&m, "M0099"), "{}", m.render("t"));
}

#[test]
fn genome_is_not_carried_when_nothing_reads_a_reference() {
    // M0037: every target is a literal sequence and no measurement or step needs the genome.
    let literal = "targets: [{T1: ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT}]";
    let m = run(&[
        ("targets", literal),
        ("encoding", "encoding: {}"),
        (
            "extracts",
            "extracts:\n  target_region: {source: genome, length: 30}",
        ),
    ]);
    assert!(has(&m, "M0037"), "{}", m.render("test"));
    assert!(!upl(&m).contains("reference"), "{}", upl(&m));
    assert_has(&m, &["literal()"]);
    // A gene target reads the reference: `genome` is carried and there is no note.
    let m = run(&[]);
    assert!(!has(&m, "M0037"), "{}", m.render("test"));
    assert_has(&m, &["reference hg38"]);
}

#[test]
fn literal_targets_are_written_after_genes_and_regions() {
    // M0038: 0.7.0 extracts gene and region targets before literal sequences.
    let mixed = "targets: [{LIT: ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT}, GAPDH]";
    let m = run(&[("targets", mixed), ("encoding", "encoding: {}")]);
    assert!(has(&m, "M0038"), "{}", m.render("test"));
    let text = upl(&m);
    let (gene, literal) = (
        text.find("GAPDH").expect("the gene target"),
        text.find("sequence LIT").expect("the literal target"),
    );
    assert!(gene < literal, "{text}");
    // Already in the order of 0.7.0: nothing to say.
    let ordered = "targets: [GAPDH, {LIT: ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT}]";
    let m = run(&[("targets", ordered), ("encoding", "encoding: {}")]);
    assert!(!has(&m, "M0038"), "{}", m.render("test"));
}

#[test]
fn mask_without_masked_drop_is_dropped() {
    // M0039: 0.7.0 opens the mask only under `masked: drop`.
    let m = dna(&[(
        "extracts",
        "extracts:\n  target_region: {source: genome, length: 40, mask: repeats.bed}",
    )]);
    assert!(has(&m, "M0039"), "{}", m.render("test"));
    assert!(!upl(&m).contains("repeats.bed"), "{}", upl(&m));
    assert_has(&m, &["site = windows(genome(), length: 40 nt"]);
    // With `masked: drop` the mask is carried and there is no note.
    let m = dna(&[(
        "extracts",
        "extracts:\n  target_region: {source: genome, length: 40, masked: drop, mask: repeats.bed}",
    )]);
    assert!(!has(&m, "M0039"), "{}", m.render("test"));
    assert_has(&m, &["genome(masked: drop, mask: \"repeats.bed\")"]);
}

#[test]
fn migrate_generation_strategies() {
    for (fields, expected) in [
        (
            "num_barcodes: 6, length: 20, gc_limits: [40,60], prevent_patterns: [AAAA]",
            "gc: 0.4 .. 0.6",
        ),
        (
            "strategy: max_size, length: 10, num_barcodes: 5, k_constraint: 6",
            "k: 6",
        ),
        ("strategy: pcr, num_barcodes: 3", "preset: pcr"),
        (
            "strategy: sequencing, num_barcodes: 3",
            "preset: sequencing",
        ),
    ] {
        let m = run(&[(
            "barcode_generation",
            &format!("barcode_generation: {{{fields}}}"),
        )]);
        assert_has(
            &m,
            &["table barcodes = orthogonal(", expected, ") as readout"],
        );
        assert!(!has(&m, "M0032"));
    }
}

#[test]
fn standalone_barcodes_become_an_importable_library() {
    let m = migrate(
        "barcode_generation: {strategy: pcr, num_barcodes: 3}",
        &Options::default(),
    );
    assert_has(
        &m,
        &[
            "library generated_readouts",
            "table barcodes = orthogonal(",
            "preset: pcr",
        ],
    );
}
