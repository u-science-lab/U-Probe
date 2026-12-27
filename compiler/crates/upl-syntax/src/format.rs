//! The canonical printer (`uprobe fmt`); the layout rules are in `compiler/spec/format.md`.
//!
//! The tree is turned into a small layout document (text, optional line breaks, groups) and
//! printed with the usual rule: a group is printed on one line if it fits in the remaining
//! width, otherwise every line break that belongs to it is taken.

use crate::ast::*;
use crate::diagnostic::{has_errors, Diagnostic};

/// Soft limit of the line width, in characters.
pub const WIDTH: usize = 100;
const INDENT: usize = 2;

/// Formats a source text. Fails with the diagnostics when the text has a syntax error.
pub fn format(src: &str) -> Result<String, Vec<Diagnostic>> {
    let parsed = crate::parser::parse(src);
    if has_errors(&parsed.diagnostics) {
        return Err(parsed.diagnostics);
    }
    Ok(format_file(&parsed.file))
}

/// Prints a syntax tree in canonical form.
pub fn format_file(file: &File) -> String {
    let doc = file_doc(file);
    let mut out = print(&doc);
    while out.ends_with('\n') {
        out.pop();
    }
    out.push('\n');
    out
}

// ---------------------------------------------------------------------------------------------
// Layout documents

enum Doc {
    Text(String),
    /// A `//` comment: runs to the end of the line, so a line break must follow.
    Comment(String),
    /// A space, or a line break when the enclosing group is broken.
    Line,
    /// Nothing, or a line break when the enclosing group is broken.
    Soft,
    /// Always a line break.
    Hard,
    /// An empty line (used after `Hard`).
    Blank,
    Group {
        items: Vec<Doc>,
        /// Holds a comment or a hard break: cannot be printed on one line.
        forced: bool,
        /// A `from` tail: what precedes it is laid out without regard to it.
        tail: bool,
    },
    Indent(Vec<Doc>),
    Concat(Vec<Doc>),
}

fn text(s: impl Into<String>) -> Doc {
    Doc::Text(s.into())
}

fn forced(doc: &Doc) -> bool {
    match doc {
        Doc::Comment(_) | Doc::Hard | Doc::Blank => true,
        Doc::Text(_) | Doc::Line | Doc::Soft => false,
        Doc::Group { forced, .. } => *forced,
        Doc::Indent(items) | Doc::Concat(items) => items.iter().any(forced),
    }
}

fn group(items: Vec<Doc>) -> Doc {
    let forced = items.iter().any(forced);
    Doc::Group {
        items,
        forced,
        tail: false,
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Mode {
    Flat,
    Break,
}

type Cmd<'a> = (usize, Mode, &'a Doc);

/// Whether `next` followed by the rest of the line fits in `width` characters.
fn fits<'a>(next: Cmd<'a>, rest: &[Cmd<'a>], mut width: isize) -> bool {
    let mut stack = vec![next];
    let mut rest_at = rest.len();
    loop {
        let (indent, mode, doc) = match stack.pop() {
            Some(cmd) => cmd,
            None if rest_at == 0 => return true,
            None => {
                rest_at -= 1;
                rest[rest_at]
            }
        };
        match doc {
            Doc::Text(s) => {
                width -= s.chars().count() as isize;
                if width < 0 {
                    return false;
                }
            }
            Doc::Comment(_) | Doc::Hard | Doc::Blank => return true,
            Doc::Line if mode == Mode::Flat => {
                width -= 1;
                if width < 0 {
                    return false;
                }
            }
            Doc::Soft if mode == Mode::Flat => {}
            Doc::Line | Doc::Soft => return true,
            Doc::Group {
                items,
                forced,
                tail,
            } => {
                let inner = if mode == Mode::Break && (*forced || *tail) {
                    Mode::Break
                } else {
                    Mode::Flat
                };
                stack.extend(items.iter().rev().map(|d| (indent, inner, d)));
            }
            Doc::Indent(items) => {
                stack.extend(items.iter().rev().map(|d| (indent + INDENT, mode, d)))
            }
            Doc::Concat(items) => stack.extend(items.iter().rev().map(|d| (indent, mode, d))),
        }
    }
}

fn print(root: &Doc) -> String {
    let mut out = String::new();
    // Column of the next character, and indentation still to be written on this line.
    let mut col = 0usize;
    let mut pending = 0usize;
    let mut stack: Vec<Cmd<'_>> = vec![(0, Mode::Break, root)];
    while let Some((indent, mode, doc)) = stack.pop() {
        match doc {
            Doc::Text(s) | Doc::Comment(s) => {
                if !s.is_empty() {
                    out.extend(std::iter::repeat_n(' ', pending));
                    pending = 0;
                    out.push_str(s);
                    col += s.chars().count();
                }
            }
            Doc::Line if mode == Mode::Flat => {
                out.push(' ');
                col += 1;
            }
            Doc::Soft if mode == Mode::Flat => {}
            Doc::Line | Doc::Soft | Doc::Hard => {
                out.push('\n');
                pending = indent;
                col = indent;
            }
            Doc::Blank => out.push('\n'),
            Doc::Group { items, forced, .. } => {
                let flat = mode == Mode::Flat
                    || (!*forced
                        && fits(
                            (indent, Mode::Flat, doc),
                            &stack,
                            WIDTH as isize - col as isize,
                        ));
                let inner = if flat { Mode::Flat } else { Mode::Break };
                stack.extend(items.iter().rev().map(|d| (indent, inner, d)));
            }
            Doc::Indent(items) => {
                stack.extend(items.iter().rev().map(|d| (indent + INDENT, mode, d)))
            }
            Doc::Concat(items) => stack.extend(items.iter().rev().map(|d| (indent, mode, d))),
        }
    }
    out
}

// ---------------------------------------------------------------------------------------------
// From the tree to a document

fn quote(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for c in s.chars() {
        if c == '"' || c == '\\' {
            out.push('\\');
        }
        out.push(c);
    }
    out.push('"');
    out
}

fn name(n: &Name) -> String {
    match n {
        Name::Ident(i) => i.name.clone(),
        Name::Str(s) => quote(&s.value),
    }
}

fn quantity(q: &Quantity) -> String {
    format!("{} {}", q.number.text, q.unit.as_str())
}

/// Comment lines, each followed by a line break.
fn comment_lines(comments: &[Comment], out: &mut Vec<Doc>) {
    for (i, c) in comments.iter().enumerate() {
        if i > 0 && c.blank_before {
            out.push(Doc::Blank);
        }
        out.push(Doc::Comment(c.text.clone()));
        out.push(Doc::Hard);
    }
}

fn leading(trivia: &Trivia, out: &mut Vec<Doc>) {
    comment_lines(&trivia.leading, out);
    if trivia.leading.last().is_some_and(|c| c.blank_after) {
        out.push(Doc::Blank);
    }
}

/// The leading comments of an entry of a block or of an argument: as `leading`, and an empty
/// line in front of the first comment is kept (`block` and `bracketed` drop it again for the
/// first entry, where it would follow the opening bracket).
fn entry_leading(trivia: &Trivia, out: &mut Vec<Doc>) {
    if trivia.leading.first().is_some_and(|c| c.blank_before) {
        out.push(Doc::Blank);
    }
    leading(trivia, out);
}

/// Removes the empty line `entry_leading` put in front of the first entry.
fn strip_blank(doc: &mut Doc) {
    if let Doc::Concat(items) = doc {
        if matches!(items.first(), Some(Doc::Blank)) {
            items.remove(0);
        }
    }
}

fn trailing(trivia: &Trivia, out: &mut Vec<Doc>) {
    if let Some(c) = &trivia.trailing {
        out.push(text(" "));
        out.push(Doc::Comment(c.text.clone()));
    }
}

/// The width of a document printed on one line; `None` if it cannot be.
fn flat_width(doc: &Doc) -> Option<usize> {
    match doc {
        Doc::Text(s) => Some(s.chars().count()),
        Doc::Line => Some(1),
        Doc::Soft => Some(0),
        Doc::Comment(_) | Doc::Hard | Doc::Blank => None,
        Doc::Group { items, .. } | Doc::Indent(items) | Doc::Concat(items) => items
            .iter()
            .try_fold(0, |sum, d| Some(sum + flat_width(d)?)),
    }
}

/// The `from` clauses after an item: on its last line if they fit, else on continuation lines.
/// With `own_line` they always start a continuation line.
fn from_tail(from: &[From], own_line: bool, out: &mut Vec<Doc>) {
    clause_tail(None, from, own_line, out)
}

/// [`from_tail`] of a declaration that may end in `accept reference_hits "reason"`
/// (`upl.md` 21.8): the clause is laid out as the first of the `from` clauses.
fn clause_tail(accept: Option<&Accept>, from: &[From], own_line: bool, out: &mut Vec<Doc>) {
    if from.is_empty() && accept.is_none() {
        return;
    }
    let mut clauses = Vec::new();
    if let Some(a) = accept {
        clauses.push(text(format!(
            "accept reference_hits {}",
            quote(&a.reason.value)
        )));
    }
    for f in from {
        if !clauses.is_empty() {
            clauses.push(Doc::Line);
        }
        clauses.push(text(format!("from {}", quote(&f.source.value))));
    }
    if own_line {
        out.push(Doc::Indent(vec![Doc::Hard, group(clauses)]));
        return;
    }
    out.push(Doc::Group {
        items: vec![Doc::Indent(vec![Doc::Line, group(clauses)])],
        forced: false,
        tail: true,
    });
}

/// `open item, item close`, one item per line when broken. `items` are (item, text after the
/// comma) pairs.
fn bracketed(open: &str, items: Vec<(Doc, Vec<Doc>)>, close: &str) -> Doc {
    if items.is_empty() {
        return text(format!("{open}{close}"));
    }
    let count = items.len();
    let mut inner = vec![Doc::Soft];
    for (i, (mut item, after)) in items.into_iter().enumerate() {
        if i == 0 {
            strip_blank(&mut item);
        }
        inner.push(item);
        if i + 1 < count {
            inner.push(text(","));
        }
        inner.extend(after);
        if i + 1 < count {
            inner.push(Doc::Line);
        }
    }
    group(vec![text(open), Doc::Indent(inner), Doc::Soft, text(close)])
}

fn file_doc(file: &File) -> Doc {
    let mut out = Vec::new();
    if let Some(p) = &file.protocol {
        leading(&p.trivia, &mut out);
        let word = if p.library { "library" } else { "protocol" };
        let mut head = format!("{word} {}", p.name.name);
        if let Some(d) = &p.description {
            head.push(' ');
            head.push_str(&quote(&d.value));
        }
        out.push(text(head));
        trailing(&p.trivia, &mut out);
        out.push(Doc::Hard);
    }
    // Canonical order: the order of the `Decl` production; stable within one kind.
    let mut decls: Vec<&Decl> = file.decls.iter().collect();
    decls.sort_by_key(|d| canonical_rank(&d.kind));
    let mut previous: Option<u8> = None;
    for d in decls {
        let rank = canonical_rank(&d.kind);
        if (previous != Some(rank) || d.blank_before) && !out.is_empty() {
            out.push(Doc::Blank);
        }
        previous = Some(rank);
        leading(&d.trivia, &mut out);
        out.push(decl_doc(&d.kind));
        trailing(&d.trivia, &mut out);
        out.push(Doc::Hard);
    }
    if !file.dangling.is_empty() {
        if !out.is_empty() {
            out.push(Doc::Blank);
        }
        comment_lines(&file.dangling, &mut out);
    }
    Doc::Concat(out)
}

/// `head {` entries `}`: every entry on its own line.
fn block(head: Doc, entries: Vec<Doc>, dangling: &[Comment]) -> Vec<Doc> {
    if entries.is_empty() && dangling.is_empty() {
        return vec![head, text(" {}")];
    }
    let mut inner = Vec::new();
    let has_entries = !entries.is_empty();
    for (i, mut entry) in entries.into_iter().enumerate() {
        if i == 0 {
            strip_blank(&mut entry);
        }
        inner.push(Doc::Hard);
        inner.push(entry);
    }
    for (i, c) in dangling.iter().enumerate() {
        inner.push(Doc::Hard);
        if (i > 0 || has_entries) && c.blank_before {
            inner.push(Doc::Blank);
        }
        inner.push(Doc::Comment(c.text.clone()));
    }
    vec![head, text(" {"), Doc::Indent(inner), Doc::Hard, text("}")]
}

fn decl_doc(kind: &DeclKind) -> Doc {
    let mut out = Vec::new();
    match kind {
        DeclKind::Import(d) => out.push(import_doc(d)),
        DeclKind::Extern(d) => {
            // `step` is padded to the width of `measure` when the block holds both kinds.
            let pad = d.sigs.iter().any(|s| s.kind == SigKind::Measure);
            let entries = d.sigs.iter().map(|s| sig_doc(s, pad)).collect();
            out.extend(block(
                text(format!("extern {}", d.name.name)),
                entries,
                &d.dangling,
            ));
        }
        DeclKind::Reference(d) => {
            out.push(text(format!("reference {}", name(&d.name))));
            if let Some(args) = &d.args {
                out.push(args_doc(args));
            }
        }
        DeclKind::Targets(d) => {
            let entries = d.targets.iter().map(target_doc).collect();
            out.extend(block(text("targets"), entries, &d.dangling));
        }
        DeclKind::Table(Table {
            name,
            orthogonal: Some(args),
            orthogonal_seq,
            ..
        }) => {
            out.push(text(format!("table {} = orthogonal", name.name)));
            out.push(args_doc(args));
            out.push(text(if *orthogonal_seq {
                " as seq"
            } else {
                " as readout"
            }));
        }
        DeclKind::Table(d) => {
            let columns = d
                .columns
                .iter()
                .map(|c| {
                    let mut s = format!("{}: {}", c.name.name, c.ty.base.as_str());
                    if let Some(n) = &c.ty.count {
                        s.push_str(&format!("[{}]", n.text));
                    } else if c.ty.open {
                        s.push_str("[]");
                    }
                    (text(s), Vec::new())
                })
                .collect();
            let mut head = vec![
                text(format!("table {}", d.name.name)),
                bracketed("(", columns, ")"),
            ];
            if d.shared {
                head.push(text(" shared"));
            }
            let head = Doc::Concat(head);
            let entries = d.rows.iter().map(row_doc).collect();
            out.extend(block(head, entries, &d.dangling));
        }
        DeclKind::Conditions(d) => record_doc("conditions", d, &mut out),
        DeclKind::Sample(d) => record_doc("sample", d, &mut out),
        DeclKind::Modify(d) => record_doc("modify", d, &mut out),
        DeclKind::Codebook(d) => record_doc("codebook", d, &mut out),
        DeclKind::Imaging(d) => record_doc("imaging", d, &mut out),
        DeclKind::Complex(d) => record_doc("complex", d, &mut out),
        DeclKind::Site(d) => {
            out.push(text("site = "));
            out.push(call_doc(&d.call));
        }
        DeclKind::Part(d) | DeclKind::Oligo(d) => {
            let per = d
                .per
                .as_ref()
                .map_or(String::new(), |p| format!(" {}", p.text()));
            out.push(text(format!("{} {}{per} = ", kind.keyword(), d.name.name)));
            out.push(expr_doc(&d.expr));
        }
        DeclKind::Template(d) => {
            let params = d
                .params
                .iter()
                .map(|p| (text(param_text(p)), Vec::new()))
                .collect();
            // On one line when it fits; else the body starts a line of its own, one level
            // deeper, and the parameters are broken only when the head alone is too long.
            let head = Doc::Concat(vec![
                text(format!("template {}", d.name.name)),
                bracketed("(", params, ")"),
                text(" ="),
            ]);
            let body = Doc::Indent(vec![Doc::Line, expr_doc(&d.body)]);
            return group(vec![head, body]);
        }
        DeclKind::Measure(d) => {
            out.push(text(format!("measure {} = ", d.name.name)));
            out.push(expr_doc(&d.body));
        }
        DeclKind::Require(d) => {
            out.push(text("require "));
            out.push(cond_doc(&d.cond));
        }
        DeclKind::Select(d) => {
            let entries = d.steps.iter().map(step_doc).collect();
            out.extend(block(text("select"), entries, &d.dangling));
        }
        DeclKind::Emit(d) => {
            let names: Vec<&str> = d.names.iter().map(|n| n.name.as_str()).collect();
            out.push(text(format!("emit {}", names.join(", "))));
        }
        DeclKind::Summary(d) => {
            out.push(text("summary"));
            out.push(args_doc(&d.args));
        }
        DeclKind::Relax(d) => {
            let head = Doc::Concat(vec![text("relax when count < "), expr_doc(&d.threshold)]);
            let entries = d.levels.iter().map(level_doc).collect();
            out.extend(block(head, entries, &d.dangling));
        }
        DeclKind::Experiment(d) => {
            let entries = d.items.iter().map(experiment_item_doc).collect();
            out.extend(block(text("experiment"), entries, &d.dangling));
        }
    }
    // After an operator chain that had to be broken, `from` goes on a line of its own.
    let chain = matches!(
        kind,
        DeclKind::Part(_) | DeclKind::Oligo(_) | DeclKind::Require(_)
    );
    let own_line = chain
        && out
            .iter()
            .try_fold(0, |sum, d| Some(sum + flat_width(d)?))
            .is_none_or(|w| w > WIDTH);
    clause_tail(kind.accept(), kind.from(), own_line, &mut out);
    Doc::Concat(out)
}

fn record_doc(keyword: &str, d: &Record, out: &mut Vec<Doc>) {
    out.push(text(format!("{keyword} {}", d.name.name)));
    out.push(args_doc(&d.args));
}

fn target_doc(t: &Target) -> Doc {
    let mut out = Vec::new();
    entry_leading(&t.trivia, &mut out);
    let mut s = match &t.kind {
        TargetKind::Gene(n) => format!("gene {}", name(n)),
        TargetKind::Region(r) => format!("region {}", quote(&r.value)),
        TargetKind::Sequence { name: n, value } => {
            format!("sequence {} = {}", name(n), quote(&value.value))
        }
        TargetKind::Transcript { name: n, id, gene } => format!(
            "transcript {} = {} of {}",
            name(n),
            quote(&id.value),
            name(gene)
        ),
    };
    for b in &t.bindings {
        s.push_str(&format!(" with {} {}", b.table.name, name(&b.row)));
    }
    if t.not_encoded.is_some() {
        s.push_str(" not encoded");
    }
    out.push(text(s));
    from_tail(&t.from, false, &mut out);
    trailing(&t.trivia, &mut out);
    Doc::Concat(out)
}

fn experiment_item_doc(i: &ExperimentItem) -> Doc {
    let mut out = Vec::new();
    entry_leading(&i.trivia, &mut out);
    out.push(text(match &i.kind {
        ExperimentItemKind::SaltModel(t) => format!("salt_model {}", t.name),
        ExperimentItemKind::Target(t) => format!("target {}", t.name),
        ExperimentItemKind::Hybridize { subjects, at } => {
            let names: Vec<&str> = subjects.iter().map(|s| s.name.as_str()).collect();
            format!("hybridize {} at {}", names.join(", "), at.name)
        }
        ExperimentItemKind::Wash { at } => format!("wash at {}", at.name),
        ExperimentItemKind::Image { subject, with } => {
            format!("image {} with {}", subject.name, with.name)
        }
        ExperimentItemKind::Amplify(t) => format!("amplify {}", t.name),
    }));
    trailing(&i.trivia, &mut out);
    Doc::Concat(out)
}

fn row_doc(r: &Row) -> Doc {
    let mut out = Vec::new();
    entry_leading(&r.trivia, &mut out);
    out.push(text(format!("{} = ", name(&r.name))));
    out.push(cells_doc(&r.cells));
    from_tail(&r.from, false, &mut out);
    trailing(&r.trivia, &mut out);
    Doc::Concat(out)
}

fn cells_doc(cells: &[Cell]) -> Doc {
    let items = cells
        .iter()
        .map(|c| {
            let doc = match &c.kind {
                CellKind::Str(s) => text(quote(s)),
                CellKind::Number { negative, number } => text(format!(
                    "{}{}",
                    if *negative { "-" } else { "" },
                    number.text
                )),
                CellKind::List(inner) => cells_doc(inner),
            };
            (doc, Vec::new())
        })
        .collect();
    bracketed("[", items, "]")
}

fn step_doc(s: &Step) -> Doc {
    let mut out = Vec::new();
    entry_leading(&s.trivia, &mut out);
    out.push(call_doc(&s.call));
    from_tail(&s.from, false, &mut out);
    trailing(&s.trivia, &mut out);
    Doc::Concat(out)
}

fn level_doc(l: &Level) -> Doc {
    let mut out = Vec::new();
    entry_leading(&l.trivia, &mut out);
    let entries = l
        .items
        .iter()
        .map(|i| {
            let mut item = Vec::new();
            entry_leading(&i.trivia, &mut item);
            match &i.kind {
                LevelItemKind::Require(c) => {
                    item.push(text("require "));
                    item.push(cond_doc(c));
                }
                LevelItemKind::Step(c) => item.push(call_doc(c)),
            }
            from_tail(&i.from, false, &mut item);
            trailing(&i.trivia, &mut item);
            Doc::Concat(item)
        })
        .collect();
    out.extend(block(text("level"), entries, &l.dangling));
    trailing(&l.trivia, &mut out);
    Doc::Concat(out)
}

fn call_doc(c: &Call) -> Doc {
    let head = match &c.plugin {
        Some(p) => format!("{}.{}", p.name, c.name.name),
        None => c.name.name.clone(),
    };
    Doc::Concat(vec![text(head), args_doc(&c.args)])
}

fn param_text(p: &Param) -> String {
    let mut s = format!("{}: {}", p.name.name, p.ty.text());
    if let Some(default) = &p.default {
        s.push_str(" = ");
        s.push_str(&print(&expr_doc(default)));
    }
    s
}

/// The flags of a signature in canonical order (`heavy reference per_target`).
fn flags_text(sig: &ExternSig) -> String {
    let mut flags: Vec<FlagKind> = sig.flags.iter().map(|f| f.kind).collect();
    flags.sort();
    flags.iter().map(|f| format!(" {}", f.as_str())).collect()
}

fn sig_tail(sig: &ExternSig) -> String {
    let mut s = String::new();
    if let Some(ret) = &sig.ret {
        s.push_str(&format!(" -> {}", ret.text()));
    }
    s.push_str(&flags_text(sig));
    s
}

/// One signature on one line, as a plugin reports it in its handshake:
/// `measure f(a: seq, m: dna | rna = dna) -> kcal/mol heavy` or `step g(by: measure, seed: int)`.
pub fn extern_sig_text(sig: &ExternSig) -> String {
    let params: Vec<String> = sig.params.iter().map(param_text).collect();
    format!(
        "{} {}({}){}",
        sig.kind.as_str(),
        sig.name.name,
        params.join(", "),
        sig_tail(sig)
    )
}

fn sig_doc(sig: &ExternSig, pad: bool) -> Doc {
    let mut out = Vec::new();
    entry_leading(&sig.trivia, &mut out);
    let head = match (sig.kind, pad) {
        (SigKind::Step, true) => "step    ",
        (SigKind::Step, false) => "step ",
        (SigKind::Measure, _) => "measure ",
    };
    out.push(text(format!("{head}{}", sig.name.name)));
    let params = sig
        .params
        .iter()
        .map(|p| (text(param_text(p)), Vec::new()))
        .collect();
    out.push(bracketed("(", params, ")"));
    out.push(text(sig_tail(sig)));
    trailing(&sig.trivia, &mut out);
    Doc::Concat(out)
}

fn args_doc(args: &Args) -> Doc {
    let items = args
        .args
        .iter()
        .map(|a| {
            let mut out = Vec::new();
            entry_leading(&a.trivia, &mut out);
            if let Some(n) = &a.name {
                out.push(text(format!("{}: ", n.name)));
            }
            out.push(value_doc(&a.value));
            from_tail(&a.from, false, &mut out);
            let mut after = Vec::new();
            trailing(&a.trivia, &mut after);
            (Doc::Concat(out), after)
        })
        .collect();
    bracketed("(", items, ")")
}

fn value_doc(v: &Value) -> Doc {
    match &v.kind {
        ValueKind::Expr(e) => expr_doc(e),
        ValueKind::Range { start, end } => {
            Doc::Concat(vec![expr_doc(start), text(" .. "), expr_doc(end)])
        }
        ValueKind::PartSpec { name, min, max } => {
            let mut s = format!("{} {}", name.name, quantity(min));
            if let Some(max) = max {
                s.push_str(&format!(" .. {}", quantity(max)));
            }
            text(s)
        }
        ValueKind::SortKey { name, direction } => {
            let word = match direction {
                Direction::Ascending => "ascending",
                Direction::Descending => "descending",
            };
            text(format!("{} {word}", name.name))
        }
        ValueKind::List(items) => bracketed(
            "[",
            items.iter().map(|v| (value_doc(v), Vec::new())).collect(),
            "]",
        ),
        ValueKind::Map(entries) => {
            let items = entries
                .iter()
                .map(|e| {
                    let doc = Doc::Concat(vec![
                        text(format!("{}: ", name(&e.key))),
                        value_doc(&e.value),
                    ]);
                    (doc, Vec::new())
                })
                .collect();
            bracketed("{", items, "}")
        }
    }
}

/// The operands of a left-associative chain of `+` and `-`, first to last, each with the
/// operator in front of it (`+` for the first).
fn add_operands<'a>(e: &'a Expr, out: &mut Vec<(&'static str, &'a Expr)>) {
    let mut cursor = e;
    let mut reversed = Vec::new();
    loop {
        match &cursor.kind {
            ExprKind::Add { lhs, rhs } => {
                reversed.push(("+", &**rhs));
                cursor = lhs;
            }
            ExprKind::Binary {
                op: BinOp::Sub,
                lhs,
                rhs,
            } => {
                reversed.push(("-", &**rhs));
                cursor = lhs;
            }
            _ => break,
        }
    }
    out.push(("+", cursor));
    out.extend(reversed.into_iter().rev());
}

fn expr_doc(e: &Expr) -> Doc {
    match &e.kind {
        ExprKind::Name(n) => text(n.clone()),
        ExprKind::Site => text("site"),
        ExprKind::Call(c) => call_doc(c),
        ExprKind::Str(s) => text(quote(s)),
        ExprKind::Number(n) => text(n.text.clone()),
        ExprKind::Quantity(q) => text(quantity(q)),
        ExprKind::Paren(inner) => Doc::Concat(vec![text("("), expr_doc(inner), text(")")]),
        ExprKind::Neg(inner) => Doc::Concat(vec![text("-"), expr_doc(inner)]),
        ExprKind::Add { .. } | ExprKind::Binary { op: BinOp::Sub, .. } => {
            let mut operands = Vec::new();
            add_operands(e, &mut operands);
            let mut rest = Vec::new();
            for (op, operand) in &operands[1..] {
                rest.push(Doc::Line);
                rest.push(text(format!("{op} ")));
                rest.push(expr_doc(operand));
            }
            group(vec![expr_doc(operands[0].1), Doc::Indent(rest)])
        }
        // A product is never broken: its operands are names, numbers and parentheses.
        ExprKind::Binary { op, lhs, rhs } => Doc::Concat(vec![
            expr_doc(lhs),
            text(format!(" {} ", op.as_str())),
            expr_doc(rhs),
        ]),
        ExprKind::Count(conds) => {
            let items = conds.iter().map(|c| (cond_doc(c), Vec::new())).collect();
            Doc::Concat(vec![text("count"), bracketed("(", items, ")")])
        }
        ExprKind::Field { base, name } => {
            Doc::Concat(vec![expr_doc(base), text(format!(".{}", name.name))])
        }
        ExprKind::Index { base, index } => {
            Doc::Concat(vec![expr_doc(base), text("["), expr_doc(index), text("]")])
        }
        ExprKind::Slice { base, start, end } => Doc::Concat(vec![
            expr_doc(base),
            text("["),
            expr_doc(start),
            text(" .. "),
            expr_doc(end),
            text("]"),
        ]),
        ExprKind::If { .. } => {
            // `if c then a else b` on one line, else every `then` and `else` on its own line;
            // an `else if` chain is one group.
            let mut head = Vec::new();
            let mut rest = Vec::new();
            let mut cursor = e;
            while let ExprKind::If {
                cond,
                then,
                otherwise,
            } = &cursor.kind
            {
                if head.is_empty() {
                    head.push(text("if "));
                    head.push(cond_doc(cond));
                } else {
                    rest.push(Doc::Line);
                    rest.push(text("else if "));
                    rest.push(cond_doc(cond));
                }
                rest.push(Doc::Line);
                rest.push(text("then "));
                rest.push(expr_doc(then));
                cursor = otherwise;
            }
            rest.push(Doc::Line);
            rest.push(text("else "));
            rest.push(expr_doc(cursor));
            head.push(Doc::Indent(rest));
            group(head)
        }
        ExprKind::Join {
            var,
            low,
            high,
            body,
        } => group(vec![
            text(format!("join(for {} in ", var.name)),
            expr_doc(low),
            text(" .. "),
            expr_doc(high),
            text(":"),
            Doc::Indent(vec![Doc::Line, expr_doc(body)]),
            Doc::Soft,
            text(")"),
        ]),
    }
}

/// The operands of a left-associative `or` (or `and`) chain, first to last.
fn cond_operands<'a>(c: &'a Cond, or: bool, out: &mut Vec<&'a Cond>) {
    let mut cursor = c;
    let mut reversed = Vec::new();
    loop {
        match &cursor.kind {
            CondKind::Or { lhs, rhs } if or => {
                reversed.push(&**rhs);
                cursor = lhs;
            }
            CondKind::And { lhs, rhs } if !or => {
                reversed.push(&**rhs);
                cursor = lhs;
            }
            _ => break,
        }
    }
    out.push(cursor);
    out.extend(reversed.into_iter().rev());
}

fn cond_doc(c: &Cond) -> Doc {
    match &c.kind {
        CondKind::Or { .. } | CondKind::And { .. } => {
            let or = matches!(c.kind, CondKind::Or { .. });
            let mut operands = Vec::new();
            cond_operands(c, or, &mut operands);
            let mut rest = Vec::new();
            for operand in &operands[1..] {
                rest.push(Doc::Line);
                rest.push(text(if or { "or " } else { "and " }));
                rest.push(cond_doc(operand));
            }
            group(vec![cond_doc(operands[0]), Doc::Indent(rest)])
        }
        CondKind::Not(inner) => Doc::Concat(vec![text("not "), cond_doc(inner)]),
        CondKind::Paren(inner) => Doc::Concat(vec![text("("), cond_doc(inner), text(")")]),
        CondKind::Expr(e) => expr_doc(e),
        CondKind::Compare { lhs, op, rhs } => Doc::Concat(vec![
            expr_doc(lhs),
            text(format!(" {} ", op.as_str())),
            expr_doc(rhs),
        ]),
        CondKind::In { value, low, high } => Doc::Concat(vec![
            expr_doc(value),
            text(" in "),
            expr_doc(low),
            text(" .. "),
            expr_doc(high),
        ]),
    }
}

/// The canonical position of a declaration kind: `import` first, then the `Decl` production.
fn canonical_rank(kind: &DeclKind) -> u8 {
    match kind {
        DeclKind::Import(_) => 0,
        other => other.rank() + 1,
    }
}

/// `import a, b from "file.upl"`; when it does not fit, one name per line and `from` on its
/// own line, all one level deeper.
fn import_doc(d: &Import) -> Doc {
    let mut inner = Vec::new();
    for (i, n) in d.names.iter().enumerate() {
        inner.push(Doc::Line);
        let comma = if i + 1 < d.names.len() { "," } else { "" };
        inner.push(text(format!("{}{comma}", n.name)));
    }
    inner.push(Doc::Line);
    inner.push(text(format!("from {}", quote(&d.path.value))));
    group(vec![text("import"), Doc::Indent(inner)])
}
