//! Expand generated tables before component checking, in dependency order.
use super::*;
use ast::{ExprKind, ValueKind};
use sha2::{Digest, Sha256};
use upl_code::orthogonal::{self, OrthoError, Request};

#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub struct Generated {
    pub name: String,
    pub arguments: serde_json::Value,
    pub resolved_k: usize,
    pub sha256: String,
    #[serde(skip)]
    pub tsv: String,
}

struct Job {
    request: Request,
    seed: u64,
    preset: Option<String>,
    avoid: Vec<String>,
}

fn string(v: &ast::Value) -> Option<String> {
    match &expr_of(v)?.kind {
        ExprKind::Str(s) => Some(s.to_ascii_uppercase()),
        _ => None,
    }
}

fn fraction(e: &ast::Expr) -> Option<f64> {
    let ExprKind::Number(n) = &strip(e).kind else {
        return None;
    };
    n.text
        .replace('_', "")
        .parse()
        .ok()
        .filter(|x| (0.0..=1.0).contains(x))
}

fn error(code: &'static str, span: Span, message: impl Into<String>) -> Box<Diagnostic> {
    Box::new(Diagnostic::error(code, span, message))
}

fn parse(args: &ast::Args) -> Result<Job, Box<Diagnostic>> {
    let mut seen = HashSet::new();
    let mut count = None;
    let mut length = None;
    let mut preset = None;
    let mut alphabet = None;
    let mut k = None;
    let mut gc = None;
    let mut forbid = None;
    let mut avoid = vec![];
    let mut seed = 0;
    let mut rc_free = true;
    for a in &args.args {
        let Some(name) = a.name.as_ref().map(|n| n.name.as_str()) else {
            return Err(error(
                codes::ORTHO_ARG,
                a.span,
                "orthogonal expects named arguments",
            ));
        };
        if !seen.insert(name) {
            return Err(error(
                codes::ORTHO_ARG,
                a.span,
                format!("duplicate orthogonal argument `{name}`"),
            ));
        }
        let v = &a.value;
        let invalid = |want: &str| {
            error(
                codes::ORTHO_TYPE,
                v.span,
                format!("orthogonal `{name}` expects {want}"),
            )
        };
        match name {
            "count" | "k" => {
                let n = int_of(v)
                    .filter(|n| *n > 0)
                    .ok_or_else(|| invalid("a positive integer"))? as usize;
                if name == "k" {
                    k = Some(n);
                } else {
                    count = Some(n);
                }
            }
            "length" => {
                length = nt_of(v).filter(|n| {
                    *n > 0
                        && *n <= 1024
                        && matches!(expr_of(v).map(|e| &e.kind), Some(ExprKind::Quantity(_)))
                });
                if length.is_none() {
                    return Err(invalid("a length in nt (1 to 1024 nt)"));
                }
            }
            "preset" => {
                preset = Some(
                    word_of(v)
                        .filter(|p| matches!(*p, "pcr" | "sequencing"))
                        .ok_or_else(|| invalid("pcr or sequencing"))?
                        .to_owned(),
                )
            }
            "seed" => {
                let bad = || invalid("a non-negative integer");
                let Some(ExprKind::Number(n)) = expr_of(v).map(|e| &e.kind) else {
                    return Err(bad());
                };
                seed = n.text.replace('_', "").parse().map_err(|_| bad())?;
            }
            "rc_free" => rc_free = bool_of(v).ok_or_else(|| invalid("true or false"))?,
            "alphabet" => {
                let s = string(v).ok_or_else(|| invalid("a string"))?;
                let mut bases = HashSet::new();
                if s.is_empty() || !s.bytes().all(|b| b"ACGT".contains(&b) && bases.insert(b)) {
                    return Err(error(
                        codes::ORTHO_ALPHABET,
                        v.span,
                        "alphabet must be a non-empty subset of ACGT without duplicates",
                    ));
                }
                alphabet = Some(s);
            }
            "gc" => {
                let bad = || invalid("a fraction range such as 0.4 .. 0.6");
                let ValueKind::Range { start, end } = &v.kind else {
                    return Err(bad());
                };
                let lo = fraction(start).ok_or_else(bad)?;
                let hi = fraction(end).filter(|x| *x >= lo).ok_or_else(bad)?;
                gc = Some((lo, hi));
            }
            "forbid" => {
                let bad = || invalid("a list of nonempty ACGT strings");
                let ValueKind::List(list) = &v.kind else {
                    return Err(bad());
                };
                forbid = Some(
                    list.iter()
                        .map(|v| {
                            string(v)
                                .filter(|s| {
                                    !s.is_empty() && s.bytes().all(|b| b"ACGT".contains(&b))
                                })
                                .ok_or_else(bad)
                        })
                        .collect::<Result<_, _>>()?,
                );
            }
            "avoid" => {
                let bad = || invalid("a list of table names");
                let ValueKind::List(list) = &v.kind else {
                    return Err(bad());
                };
                for item in list {
                    avoid.push(word_of(item).ok_or_else(bad)?.to_owned());
                }
            }
            _ => {
                return Err(error(
                    codes::ORTHO_ARG,
                    a.span,
                    format!("unknown orthogonal argument `{name}`"),
                ))
            }
        }
    }
    let missing = |s| error(codes::ORTHO_ARG, args.span, format!("orthogonal needs {s}"));
    if count.is_none() && k.is_none() {
        return Err(missing("count or k"));
    }
    let mut request = if let Some(p) = &preset {
        orthogonal::preset(p, count, length).map_err(|e| error(codes::ORTHO_ARG, args.span, e))?
    } else {
        Request {
            count,
            length: length.ok_or_else(|| missing("length in nt"))?,
            alphabet: "ACGT".into(),
            k,
            gc,
            forbid: vec![],
            rc_free,
        }
    };
    request.k = k;
    request.rc_free = rc_free;
    request.gc = gc.or(request.gc);
    if let Some(s) = alphabet {
        request.alphabet = s;
    }
    if let Some(f) = forbid {
        request.forbid = f;
    }
    Ok(Job {
        request,
        seed,
        preset,
        avoid,
    })
}

fn sequences(cell: &ast::Cell, out: &mut Vec<Vec<u8>>) {
    match &cell.kind {
        CellKind::Str(s) if s != "TODO" => {
            out.push(s.to_ascii_uppercase().replace('U', "T").into_bytes())
        }
        CellKind::List(cells) => {
            for c in cells {
                sequences(c, out);
            }
        }
        _ => {}
    }
}

fn build(t: &mut ast::Table, job: Job, avoid: Vec<Vec<u8>>) -> Result<Generated, Box<Diagnostic>> {
    let span = t.name.span;
    let r = &job.request;
    let (resolved_k, seqs) = orthogonal::resolve(r, avoid, job.seed).map_err(|e| match e {
        OrthoError::Arguments(msg) => error(codes::ORTHO_TYPE, span, msg),
        OrthoError::NotEnough { .. } => error(codes::ORTHO_SPACE, span, e.to_string()),
    })?;
    let tsv = orthogonal::tsv(&seqs);
    let sha256 = format!("{:x}", Sha256::digest(tsv.as_bytes()));
    let ident = |name: String| ast::Ident { span, name };
    // `as seq`: a plain sequence column named `seq`, read by `per element of`, `per row
    // of` and `distinct` (`upl.md` 21.9); `as readout`: the component of an encoding.
    let (column, base) = if t.orthogonal_seq {
        ("seq", BaseType::Seq)
    } else {
        ("probe", BaseType::Component(Component::Readout))
    };
    t.columns.push(ast::Column {
        span,
        name: ident(column.into()),
        ty: ast::ColumnType {
            span,
            base,
            count: None,
            open: false,
        },
    });
    t.rows = seqs
        .into_iter()
        .enumerate()
        .map(|(i, s)| ast::Row {
            span,
            trivia: Default::default(),
            name: ast::Name::Ident(ident(format!("R{}", i + 1))),
            cells: vec![ast::Cell {
                span,
                kind: CellKind::Str(String::from_utf8(s).unwrap()),
            }],
            from: vec![],
        })
        .collect();
    t.from.push(ast::From {
        span,
        source: ast::StrLit {
            span,
            value: format!("orthogonal (k = {resolved_k}, sha256 = {sha256})"),
        },
    });
    let arguments = serde_json::json!({
        "count": r.count, "length": r.length, "alphabet": r.alphabet,
        "gc": r.gc, "forbid": r.forbid, "k": r.k, "seed": job.seed,
        "rc_free": r.rc_free, "preset": job.preset, "avoid": job.avoid
    });
    Ok(Generated {
        name: t.name.name.clone(),
        arguments,
        resolved_k,
        sha256,
        tsv,
    })
}

pub(super) fn expand(
    file: &ast::File,
    generated: &mut Vec<Generated>,
    diags: &mut Vec<Diagnostic>,
    consumed: &mut Vec<String>,
) -> Option<ast::File> {
    if !file
        .decls
        .iter()
        .any(|d| matches!(&d.kind, DeclKind::Table(t) if t.orthogonal.is_some()))
    {
        return None;
    }
    let mut out = file.clone();
    let mut tables = HashMap::new();
    let mut pending = std::collections::BTreeMap::new();
    let mut failed = HashSet::new();
    for (i, d) in out.decls.iter_mut().enumerate() {
        let DeclKind::Table(t) = &mut d.kind else {
            continue;
        };
        if tables.insert(t.name.name.clone(), i).is_some() {
            diags.push(Diagnostic::error(
                crate::codes::DUPLICATE_NAME,
                t.name.span,
                "duplicate table name",
            ));
        }
        if let Some(args) = t.orthogonal.take() {
            match parse(&args) {
                Ok(job) => {
                    pending.insert(i, job);
                }
                Err(e) => {
                    diags.push(*e);
                    failed.insert(i);
                }
            }
        }
    }
    // Follow unresolved edges iteratively, so a long chain does not consume the call stack.
    while let Some(&first) = pending.keys().next() {
        let mut i = first;
        let mut path = HashSet::new();
        while path.insert(i) {
            let Some(next) = pending[&i]
                .avoid
                .iter()
                .filter_map(|n| tables.get(n))
                .find(|j| pending.contains_key(j))
            else {
                break;
            };
            i = *next;
        }
        let job = pending.remove(&i).unwrap();
        let span = out.decls[i].span;
        let mut avoid = Vec::new();
        for name in &job.avoid {
            let Some(&j) = tables.get(name) else {
                diags.push(Diagnostic::error(
                    crate::codes::UNKNOWN_NAME,
                    span,
                    format!("avoid: unknown table `{name}`"),
                ));
                failed.insert(i);
                break;
            };
            if j == i || pending.contains_key(&j) {
                diags.push(Diagnostic::error(
                    codes::ORTHO_CYCLE,
                    span,
                    format!("avoid: cycle through table `{name}`"),
                ));
                failed.insert(i);
                break;
            }
            if failed.contains(&j) {
                failed.insert(i);
                break;
            }
            let DeclKind::Table(other) = &out.decls[j].kind else {
                unreachable!()
            };
            let before = avoid.len();
            for row in &other.rows {
                for (col, cell) in other.columns.iter().zip(&row.cells) {
                    if matches!(col.ty.base, BaseType::Seq | BaseType::Component(_)) {
                        sequences(cell, &mut avoid);
                    }
                }
            }
            if avoid.len() == before {
                diags.push(Diagnostic::error(
                    codes::ORTHO_TYPE,
                    span,
                    format!("avoid: table `{name}` has no sequences"),
                ));
                failed.insert(i);
                break;
            }
            consumed.push(name.clone());
        }
        if failed.contains(&i) {
            continue;
        }
        let DeclKind::Table(t) = &mut out.decls[i].kind else {
            unreachable!()
        };
        match build(t, job, avoid) {
            Ok(g) => generated.push(g),
            Err(e) => {
                diags.push(*e);
                failed.insert(i);
            }
        }
    }
    Some(out)
}
