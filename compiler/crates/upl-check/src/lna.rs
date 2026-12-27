//! Which nucleotides of a measured sequence are LNA (`upl.md` 7.2, D146-D150).
//!
//! `modify OLIGO(internal: [nucleotide("LNA", at: ...)])` places LNA on an oligo; a
//! measurement reads a part, `rc(part)`, a slice or a concatenation. [`Lna::mask`] says, for
//! such an expression, where the LNAs of the oligos it is a piece of fall in it, as a recipe
//! that is evaluated per row: the same rules the `modifications` column is written from
//! (`every`, `each`, literal positions), moved to the start of the piece.
//!
//! The checker uses it for `W0026` and `W0040`, the planner for the masks of the plan; both
//! read [`Lna::masks`], so a measurement is warned about exactly when it is scored as DNA.

use crate::hir::{Call, Cond, DeclRef, Expr, ExprKind, Pos, Protocol, Type, Value};
use crate::modify::{leaves, regions, Leaf};

/// The name of the one modified nucleotide with parameters (`thermo.md` 18).
pub const LNA: &str = "LNA";

/// A position rule of `at:`, counted from the first base of the piece it belongs to.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub enum Rule {
    /// These bases, 1-based, ascending.
    Positions(Vec<u64>),
    /// `start`, `start + n`, ...
    Every { n: u64, start: u64 },
    /// Every base that is one of the letters.
    Each(String),
}

/// One rule and where it counts: the whole piece, or an inclusive range of its operands.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct Item {
    pub rule: Rule,
    pub region: Option<(usize, usize)>,
}

/// Where the LNAs of a sequence expression are.
#[derive(Debug, Clone)]
pub enum Mask<'p> {
    /// No LNA.
    Plain(&'p Expr),
    /// A modified oligo, or a part of one: `expr` names it, `operands` are the operands it
    /// is concatenated from (the regions of `items` index them).
    Piece {
        expr: &'p Expr,
        oligo: &'p str,
        operands: Vec<&'p Expr>,
        items: Vec<Item>,
    },
    Concat(Vec<Mask<'p>>),
    /// The complementary strand: its nucleotides are not LNA, those opposite them are.
    Rc(Box<Mask<'p>>),
    Slice(Box<Mask<'p>>, &'p Pos, &'p Pos),
    If(&'p Cond, Box<Mask<'p>>, Box<Mask<'p>>),
}

impl<'p> Mask<'p> {
    pub fn plain(&self) -> bool {
        matches!(self, Mask::Plain(_))
    }
    /// The first modified oligo the mask takes positions from.
    pub fn oligo(&self) -> Option<&'p str> {
        match self {
            Mask::Plain(_) => None,
            Mask::Piece { oligo, .. } => Some(oligo),
            Mask::Concat(items) => items.iter().find_map(Mask::oligo),
            Mask::Rc(a) | Mask::Slice(a, ..) => a.oligo(),
            Mask::If(_, a, b) => a.oligo().or_else(|| b.oligo()),
        }
    }
}

/// Why the LNAs of a measured sequence cannot be placed: the measurement is scored as DNA
/// and reported (`W0040`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Decline {
    /// The part is a piece of several oligos (or occurs several times) and does not carry
    /// the same LNAs in each.
    Ambiguous { part: String, oligos: Vec<String> },
    /// The positions count from outside the part, behind an operand of variable length.
    Unplaced { part: String, oligo: String },
    /// A function of a sequence with LNA that says nothing about where they end up.
    Unsupported { function: String, oligo: String },
}

/// How a built-in thermodynamic function treats a sequence with LNA.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Scoring {
    /// The parameters of `thermo.md` 18: two DNA strands.
    Lna,
    /// The same evaluation against an RNA target: no LNA/RNA parameters exist, the value
    /// is the one of unmodified DNA and carries the flag `lna_hybrid_standin`.
    Rna,
    /// A hairpin or a fold: no mask.
    Hairpin,
    /// A formula of its own (`tm`, `rna_dna_dg37`).
    Formula,
    /// A search with a recall bound derived for DNA (`thermo.md` 18.6), and the search over
    /// named subjects that shares its model.
    Search,
    /// A complex: its helices are scored as DNA.
    Complex,
}

/// The treatment of `call`, a built-in for which `builtins::is_thermodynamic` holds.
pub fn scoring(call: &Call) -> Scoring {
    let rna = || {
        call.arg("target")
            .is_some_and(|a| a.value.text().trim() == "rna")
    };
    match call.name {
        "duplex_dg" | "bound_fraction" if rna() => Scoring::Rna,
        "duplex_dg" | "bound_fraction" | "dimer_dg" | "cross_dg" | "cross_bound"
        | "dimer_limit" => Scoring::Lna,
        "hairpin_dg" | "fold" => Scoring::Hairpin,
        "tm" | "rna_dna_dg37" => Scoring::Formula,
        "complex_fraction" | "complex_dg" | "complex_occupancy" => Scoring::Complex,
        _ => Scoring::Search,
    }
}

/// The LNA rules of one `modify`.
#[derive(Clone)]
struct Source {
    rule: Rule,
    of: Option<usize>,
}

struct Oligo<'p> {
    decl: usize,
    leaves: Vec<Leaf<'p>>,
    sources: Vec<Source>,
}

/// The LNA placements of a protocol. `None` from [`Lna::new`] when no oligo carries LNA:
/// nothing is then computed and nothing changes.
pub struct Lna<'p> {
    p: &'p Protocol,
    oligos: Vec<Oligo<'p>>,
}

fn sequence(v: &Value) -> Option<usize> {
    match &v.expr()?.kind {
        ExprKind::Ref {
            decl: DeclRef::Sequence(i),
            ..
        } => Some(*i),
        _ => None,
    }
}

/// Whether an item of `internal:` is `nucleotide("LNA", ...)`: the literal name, as written.
pub fn is_lna(item: &Call) -> bool {
    item.name == "nucleotide"
        && item
            .args
            .first()
            .and_then(|a| a.value.expr())
            .is_some_and(|e| matches!(&e.kind, ExprKind::Str(s) if s == LNA))
}

fn sources(m: &crate::hir::Record) -> Vec<Source> {
    let mut out = Vec::new();
    let Some(internal) = m.call.arg("internal") else {
        return out;
    };
    for item in internal.value.list() {
        let Some(c) = item.call().filter(|c| is_lna(c)) else {
            continue;
        };
        let Some(at) = c.arg("at") else { continue };
        let int = |v: &Value| {
            v.expr()
                .and_then(Expr::constant)
                .filter(|n| *n >= 1.0)
                .map(|n| n as u64)
        };
        let rule = match at.value.call() {
            Some(r) if r.name == "every" => Rule::Every {
                n: r.arg("n").and_then(|a| int(&a.value)).unwrap_or(1),
                start: r.arg("start").and_then(|a| int(&a.value)).unwrap_or(1),
            },
            Some(r) if r.name == "each" => {
                let bases =
                    r.arg("bases")
                        .and_then(|a| a.value.expr())
                        .and_then(|e| match &e.kind {
                            ExprKind::Str(s) | ExprKind::Seq(s) => Some(s.to_ascii_uppercase()),
                            _ => None,
                        });
                match bases {
                    Some(b) => Rule::Each(b),
                    None => continue,
                }
            }
            Some(_) => continue,
            None => {
                let list = at.value.list();
                let mut positions: Vec<u64> = if list.is_empty() {
                    int(&at.value).into_iter().collect()
                } else {
                    list.iter().filter_map(int).collect()
                };
                positions.sort_unstable();
                positions.dedup();
                Rule::Positions(positions)
            }
        };
        out.push(Source {
            rule,
            of: c.arg("of").and_then(|a| sequence(&a.value)),
        });
    }
    out
}

/// `rule` as counted from `skip` bases further on, in a piece of at most `max` bases; `None`
/// when it names no base there.
fn moved(rule: &Rule, skip: u64, max: Option<u64>) -> Option<Rule> {
    let inside = |n: u64| max.is_none_or(|m| n <= m);
    match rule {
        Rule::Each(b) => Some(Rule::Each(b.clone())),
        Rule::Positions(list) => {
            let kept: Vec<u64> = list
                .iter()
                .filter(|n| **n > skip)
                .map(|n| n - skip)
                .filter(|n| inside(*n))
                .collect();
            (!kept.is_empty()).then_some(Rule::Positions(kept))
        }
        Rule::Every { n, start } => {
            let n = (*n).max(1);
            let first = if *start > skip {
                *start
            } else {
                start + (skip + 1 - start).div_ceil(n) * n
            } - skip;
            inside(first).then_some(Rule::Every { n, start: first })
        }
    }
}

impl<'p> Lna<'p> {
    pub fn new(p: &'p Protocol) -> Option<Lna<'p>> {
        let mut carried: Vec<(usize, Vec<Source>)> = p
            .modifications
            .iter()
            .filter_map(|m| {
                let decl = p
                    .sequences
                    .iter()
                    .position(|s| s.oligo && s.name == m.name)?;
                Some((decl, sources(m)))
            })
            .filter(|(_, s)| !s.is_empty())
            .collect();
        if carried.is_empty() {
            return None;
        }
        // Every oligo counts: a part is a piece of each oligo that concatenates it, with
        // LNA or without.
        let mut oligos = Vec::new();
        for (decl, s) in p.sequences.iter().enumerate() {
            if !s.oligo {
                continue;
            }
            let sources = carried
                .iter_mut()
                .find(|(d, _)| *d == decl)
                .map(|(_, s)| std::mem::take(s))
                .unwrap_or_default();
            oligos.push(Oligo {
                decl,
                leaves: leaves(p, decl),
                sources,
            });
        }
        Some(Lna { p, oligos })
    }

    /// The rules of `oligo` that reach its operands `lo ..= hi`, counted from operand `lo`.
    /// `Err`: a rule counts from before `lo` over an operand of variable length.
    fn items(&self, oligo: &Oligo<'p>, lo: usize, hi: usize) -> Result<Vec<Item>, ()> {
        let length = |a: usize, b: usize| -> (Option<u64>, Option<u64>) {
            // (exact, max) of the operands a .. b (half-open).
            let mut exact = Some(0u64);
            let mut max = Some(0u64);
            for leaf in &oligo.leaves[a..b] {
                let len = leaf.expr.len;
                exact = exact
                    .zip(len.filter(|l| l.min == l.max))
                    .map(|(n, l)| n + l.min);
                max = max.zip(len).map(|(n, l)| n + l.max);
            }
            (exact, max)
        };
        let whole = oligo.leaves.len().saturating_sub(1);
        let mut out = Vec::new();
        for s in &oligo.sources {
            let anchors = match s.of {
                Some(d) => regions(&oligo.leaves, d),
                None => vec![(0, whole)],
            };
            for (a, b) in anchors {
                if b < lo || a > hi {
                    continue;
                }
                let item = if a >= lo && b <= hi {
                    let region = ((a, b) != (lo, hi)).then_some((a - lo, b - lo));
                    moved(&s.rule, 0, length(a, b + 1).1).map(|rule| Item { rule, region })
                } else if a <= lo && b >= hi {
                    let skip = match &s.rule {
                        Rule::Each(_) => 0,
                        _ => length(a, lo).0.ok_or(())?,
                    };
                    moved(&s.rule, skip, length(lo, hi + 1).1)
                        .map(|rule| Item { rule, region: None })
                } else {
                    return Err(());
                };
                out.extend(item);
            }
        }
        out.sort();
        out.dedup();
        Ok(out)
    }

    /// The mask of the declared sequence `decl`, read as `e`. `None`: a part that no oligo
    /// concatenates, which is what its own expression is.
    fn named(&self, e: &'p Expr, decl: usize) -> Result<Option<Mask<'p>>, Decline> {
        let s = &self.p.sequences[decl];
        let piece = |oligo: &Oligo<'p>, lo: usize, hi: usize, items: Vec<Item>| {
            if items.is_empty() {
                Mask::Plain(e)
            } else {
                Mask::Piece {
                    expr: e,
                    oligo: &self.p.sequences[oligo.decl].name,
                    operands: oligo.leaves[lo..=hi].iter().map(|l| l.expr).collect(),
                    items,
                }
            }
        };
        if s.oligo {
            // An oligo is its own molecule: it carries what its `modify` states and
            // nothing of the oligos it concatenates (`upl.md` 7.1).
            let Some(o) = self.oligos.iter().find(|o| o.decl == decl) else {
                return Ok(Some(Mask::Plain(e)));
            };
            if o.sources.is_empty() || o.leaves.is_empty() {
                return Ok(Some(Mask::Plain(e)));
            }
            let hi = o.leaves.len() - 1;
            let items = self.items(o, 0, hi).unwrap_or_default();
            return Ok(Some(piece(o, 0, hi, items)));
        }
        let mut found: Vec<(&Oligo<'p>, usize, usize, Vec<Item>)> = Vec::new();
        for o in &self.oligos {
            for (lo, hi) in regions(&o.leaves, decl) {
                let items = self.items(o, lo, hi).map_err(|()| Decline::Unplaced {
                    part: s.name.clone(),
                    oligo: self.p.sequences[o.decl].name.clone(),
                })?;
                found.push((o, lo, hi, items));
            }
        }
        let Some((_, _, _, first)) = found.first() else {
            return Ok(None);
        };
        if found.iter().any(|f| &f.3 != first) {
            let mut oligos: Vec<String> = Vec::new();
            for (o, ..) in &found {
                let name = &self.p.sequences[o.decl].name;
                if !oligos.contains(name) {
                    oligos.push(name.clone());
                }
            }
            return Err(Decline::Ambiguous {
                part: s.name.clone(),
                oligos,
            });
        }
        // The same in every place: the first that carries a rule names the oligo.
        let (o, lo, hi, items) = found.iter().find(|f| !f.3.is_empty()).unwrap_or(&found[0]);
        Ok(Some(piece(o, *lo, *hi, items.clone())))
    }

    /// Where the LNAs of the sequence expression `e` are.
    pub fn mask(&self, e: &'p Expr) -> Result<Mask<'p>, Decline> {
        self.walk(e, 0)
    }

    fn walk(&self, e: &'p Expr, depth: usize) -> Result<Mask<'p>, Decline> {
        if depth > 64 {
            return Ok(Mask::Plain(e));
        }
        let again = |e: &'p Expr| self.walk(e, depth + 1);
        let or_plain = |m: Mask<'p>| if m.plain() { Mask::Plain(e) } else { m };
        Ok(match &e.kind {
            ExprKind::Ref {
                decl: DeclRef::Sequence(i),
                ..
            } => match self.named(e, *i)? {
                Some(m) => m,
                None => or_plain(again(&self.p.sequences[*i].expr)?),
            },
            ExprKind::Add(a, b) if e.ty == Type::Seq => {
                let mut items = Vec::new();
                for side in [a, b] {
                    match again(side)? {
                        Mask::Concat(inner) => items.extend(inner),
                        other => items.push(other),
                    }
                }
                if items.iter().all(Mask::plain) {
                    Mask::Plain(e)
                } else {
                    Mask::Concat(items)
                }
            }
            ExprKind::Slice(base, a, b) => match again(base)? {
                Mask::Plain(_) => Mask::Plain(e),
                m => Mask::Slice(Box::new(m), a, b),
            },
            ExprKind::If(c, a, b) => {
                let (a, b) = (again(a)?, again(b)?);
                if a.plain() && b.plain() {
                    Mask::Plain(e)
                } else {
                    Mask::If(c, Box::new(a), Box::new(b))
                }
            }
            ExprKind::Call(c) if c.name == "rc" => {
                match c.args.first().and_then(|a| a.value.expr()) {
                    Some(inner) => match again(inner)? {
                        Mask::Plain(_) => Mask::Plain(e),
                        m => Mask::Rc(Box::new(m)),
                    },
                    None => Mask::Plain(e),
                }
            }
            ExprKind::Call(c) if c.name == "repeat" => {
                let s = c.arg("s").and_then(|a| a.value.expr());
                let n = c
                    .arg("n")
                    .and_then(|a| a.value.expr())
                    .and_then(Expr::constant)
                    .filter(|n| *n >= 1.0);
                match (s, n) {
                    (Some(s), Some(n)) => match again(s)? {
                        Mask::Plain(_) => Mask::Plain(e),
                        m => Mask::Concat(vec![m; n as usize]),
                    },
                    _ => Mask::Plain(e),
                }
            }
            // `reverse` and anything else that takes a sequence: where its LNAs go is not
            // defined.
            ExprKind::Call(c) => {
                for a in &c.args {
                    let Some(inner) = a.value.expr().filter(|x| x.ty == Type::Seq) else {
                        continue;
                    };
                    if let Some(oligo) = again(inner)?.oligo() {
                        return Err(Decline::Unsupported {
                            function: c.name.to_string(),
                            oligo: oligo.to_string(),
                        });
                    }
                }
                Mask::Plain(e)
            }
            _ => Mask::Plain(e),
        })
    }

    /// The masks of the sequence arguments of a measurement or step for which
    /// [`scoring`] is `Lna` or `Rna`: `(argument, mask)` for each argument with LNA on it or
    /// opposite it. `Err`: one of them cannot be placed, and the whole call is scored as
    /// DNA. A `dimer_limit` reads oligos by name, placed at run time: it has none here.
    pub fn masks(&self, call: &'p Call) -> Result<Vec<(&'static str, Mask<'p>)>, Decline> {
        let mut out = Vec::new();
        for name in ["s", "with"] {
            let Some(e) = call.arg(name).and_then(|a| a.value.expr()) else {
                continue;
            };
            if !matches!(e.ty, Type::Seq | Type::SeqName) {
                continue;
            }
            let m = self.mask(e)?;
            if !m.plain() {
                out.push((name, m));
            }
        }
        Ok(out)
    }

    /// The operands and the rules of the whole oligo `decl`, for a step that reads emitted
    /// oligos; `None` for an oligo without LNA.
    pub fn oligo(&self, decl: usize) -> Option<(Vec<&'p Expr>, Vec<Item>)> {
        let o = self.oligos.iter().find(|o| o.decl == decl)?;
        if o.sources.is_empty() || o.leaves.is_empty() {
            return None;
        }
        let items = self.items(o, 0, o.leaves.len() - 1).ok()?;
        (!items.is_empty()).then(|| (o.leaves.iter().map(|l| l.expr).collect(), items))
    }
}
