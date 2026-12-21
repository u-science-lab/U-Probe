//! Templates (`upl.md` section 20): `template NAME(params) = Expr`, a named expression with
//! typed parameters that is expanded where it is called.
//!
//! A template is checked twice. Once at its declaration, with every parameter standing for
//! an unknown value of its type ([`Frame::defining`]): names, types, the closed body, the
//! result type, recursion and depth. Then at every call, with the checked arguments in the
//! place of the parameters: whatever depends on the values (slice bounds, counts, the sides
//! of a condition). The result of a call is the checked body, so the resolved protocol holds
//! no template and no call of one: it is the protocol with the body written out by hand.

use crate::builtins::{self, Dim};
use crate::check::{article, Checker, Deps, Slot};
use crate::codes;
use crate::expr::MAX_COPIES;
use crate::hir::{Expr, ExprKind, Type};
use std::rc::Rc;
use upl_syntax::ast::{self, PTypeKind};
use upl_syntax::{Diagnostic, Label, Span};

/// Deepest nesting of template calls: a template whose body calls a template whose body
/// calls a template, and so on.
pub const MAX_DEPTH: usize = 16;

/// The most template bodies one call may expand, the calls made by the bodies included.
pub const MAX_EXPANSIONS: u64 = 1024;

/// A template of the file being checked, or of a library one of its templates comes from.
pub(crate) struct TemplateDef<'a> {
    pub t: &'a ast::Template,
    pub slot: Slot<Rc<Signature>>,
    /// Something calls it (`W0020` otherwise).
    pub called: bool,
}

/// What a call needs to know of a template; the result of checking its declaration.
pub(crate) struct Signature {
    pub params: Vec<(String, Type)>,
    /// `seq` or `int`; `Error` when the declaration has an error.
    pub result: Type,
    /// The parameters in the order in which the body first reads them. The arguments of a
    /// call are checked in this order, which is the order the written-out body has them in.
    pub order: Vec<usize>,
    /// 1 for a body that calls no template.
    pub depth: usize,
}

/// A template body being checked.
pub(crate) struct Frame {
    /// The file whose templates the body may call (`ast::TemplateScope::body`).
    pub scope: usize,
    pub params: Vec<Binding>,
    /// `Checker::copies` at the call.
    base: u64,
    /// The declaration is being checked: the parameters are unknown values.
    pub defining: bool,
    order: Vec<usize>,
    depth: usize,
    /// The loop variables of the caller, out of scope in the body.
    outer_loop_vars: Vec<(String, Option<i64>)>,
}

pub(crate) struct Binding {
    pub name: String,
    pub span: Span,
    value: Expr,
    /// How many copies of the argument the body has made so far.
    reads: u64,
}

/// A value of a type that is not known yet: a parameter while its template is declared.
fn unknown(name: &str, span: Span, ty: Type) -> Expr {
    Expr {
        span,
        ty,
        len: None,
        index_dependent: false,
        sense: false,
        kind: ExprKind::Word(name.to_string()),
    }
}

fn param_type(ty: &ast::PType) -> Option<Type> {
    match &ty.kind {
        PTypeKind::Seq => Some(Type::Seq),
        PTypeKind::Int => Some(Type::Int),
        PTypeKind::Float => Some(Type::Float),
        PTypeKind::Bool => Some(Type::Bool),
        PTypeKind::Unit(unit) => Some(Dim::of(*unit).map_or(Type::Float, Type::Quantity)),
        PTypeKind::Conditions | PTypeKind::Measure | PTypeKind::Words(_) => None,
    }
}

impl<'a> Checker<'a> {
    /// A template declaration is being checked: its parameters are unknown values.
    pub fn defining(&self) -> bool {
        self.frames.last().is_some_and(|f| f.defining)
    }

    /// The file whose templates a call at this place may name.
    fn template_scope(&self) -> usize {
        self.frames.last().map_or(0, |f| f.scope)
    }

    pub fn template_named(&self, name: &str) -> Option<usize> {
        self.template_names
            .get(&(self.template_scope(), name))
            .copied()
    }

    /// The names of the templates a call at this place may name.
    pub fn template_candidates(&self) -> Vec<&'a str> {
        let scope = self.template_scope();
        let mut names: Vec<&str> = self
            .template_names
            .keys()
            .filter(|(s, _)| *s == scope)
            .map(|(_, n)| *n)
            .collect();
        names.sort_unstable();
        names
    }

    /// Enters the templates of the file into their scopes; those of the file itself share
    /// the protocol namespace.
    pub fn register_template(&mut self, t: &'a ast::Template) {
        let key = (t.scope.visible, t.name.name.as_str());
        if t.scope.visible == 0 {
            let first = self
                .names
                .get(key.1)
                .map(|(_, span)| *span)
                .or_else(|| self.template_spans.get(key.1).copied());
            if key.1 == "index" {
                self.error(
                    codes::RESERVED_NAME,
                    t.name.span,
                    "`index` is predefined (the number of the unit within its target) and cannot be declared",
                );
                return;
            }
            if let Some(first) = first {
                self.error(
                    codes::DUPLICATE_NAME,
                    t.name.span,
                    format!("`{}` is declared twice", t.name.name),
                );
                self.label(first, "first declared here");
                return;
            }
            self.template_spans.insert(key.1, t.name.span);
        } else if self.template_names.contains_key(&key) {
            // A template of a library that several imports brought along.
            return;
        }
        self.template_names.insert(key, self.templates.len());
        self.templates.push(TemplateDef {
            t,
            slot: Slot::Todo,
            called: false,
        });
    }

    /// Checks the declarations of the templates of the file and reports those nothing calls.
    pub fn templates_declared(&mut self) {
        for i in 0..self.templates.len() {
            if self.templates[i].t.scope.visible == 0 {
                let at = self.templates[i].t.name.span;
                self.template_signature(i, at);
            }
        }
    }

    pub fn templates_unused(&mut self) {
        for i in 0..self.templates.len() {
            let def = &self.templates[i];
            if def.t.scope.visible == 0 && !def.called {
                self.diags.push(Diagnostic::warning(
                    codes::UNUSED_TEMPLATE,
                    def.t.name.span,
                    format!("template `{}` is never called", def.t.name.name),
                ));
            }
        }
    }

    /// The signature of template `i`, its declaration checked on first use. `at` is the call
    /// that asks for it.
    fn template_signature(&mut self, i: usize, at: Span) -> Option<Rc<Signature>> {
        match &self.templates[i].slot {
            Slot::Done(sig) => return Some(sig.clone()),
            Slot::Busy => {
                let start = self
                    .defining_templates
                    .iter()
                    .position(|t| *t == i)
                    .unwrap_or(0);
                let mut path: Vec<&str> = self.defining_templates[start..]
                    .iter()
                    .map(|t| self.templates[*t].t.name.name.as_str())
                    .collect();
                let name = self.templates[i].t.name.name.as_str();
                path.push(name);
                let declared = self.templates[i].t.name.span;
                self.error(
                    codes::TEMPLATE_RECURSION,
                    at,
                    format!(
                        "template `{name}` calls itself: {}; a template is expanded where it is called, so it cannot call itself, directly or through other templates",
                        path.join(" -> ")
                    ),
                );
                self.label(declared, format!("`{name}` is declared here"));
                return None;
            }
            Slot::Todo => {}
        }
        let t = self.templates[i].t;
        self.templates[i].slot = Slot::Busy;
        self.defining_templates.push(i);
        let before = self.diags.len();

        // The kinds and rules of `modify` exist only inside it: such a name stays free.
        if builtins::lookup(&t.name.name).is_some()
            && !builtins::MOD_ONLY.contains(&t.name.name.as_str())
        {
            self.error(
                codes::TEMPLATE_NAME,
                t.name.span,
                format!(
                    "`{}` is a built-in function; a template needs a name of its own",
                    t.name.name
                ),
            );
        }
        let mut params: Vec<Binding> = Vec::new();
        for p in &t.params {
            let ty = param_type(&p.ty);
            if ty.is_none() {
                self.error(
                    codes::TEMPLATE_PARAMETER,
                    p.ty.span,
                    format!(
                        "a template parameter is a `seq`, an `int`, a `float`, a `bool` or a unit such as `nt` or `C`, not `{}`",
                        p.ty.text()
                    ),
                );
            }
            if let Some(default) = &p.default {
                self.error(
                    codes::TEMPLATE_PARAMETER,
                    default.span,
                    format!(
                        "a template parameter has no default: every call gives `{}`",
                        p.name.name
                    ),
                );
            }
            if p.name.name == "index" {
                self.error(
                    codes::TEMPLATE_PARAMETER,
                    p.name.span,
                    "`index` is the number of the unit and cannot name a parameter; a call passes `index` as an argument",
                );
            }
            if let Some(first) = params.iter().find(|b| b.name == p.name.name) {
                let first = first.span;
                self.error(
                    codes::TEMPLATE_PARAMETER,
                    p.name.span,
                    format!("parameter `{}` is declared twice", p.name.name),
                );
                self.label(first, "first declared here");
            }
            params.push(Binding {
                name: p.name.name.clone(),
                span: p.name.span,
                value: unknown(&p.name.name, p.name.span, ty.unwrap_or(Type::Error)),
                reads: 0,
            });
        }

        // The body, on its own: nothing of the place that asked for the template is in scope.
        let saved = (
            std::mem::take(&mut self.ctx),
            std::mem::take(&mut self.cells),
            std::mem::replace(&mut self.seq_args, false),
            std::mem::replace(&mut self.copies, 1),
            self.peak,
        );
        self.deps.push(Deps::default());
        self.in_default += u32::from(t.scope.body != 0);
        self.frames.push(Frame {
            scope: t.scope.body,
            params,
            base: 1,
            defining: true,
            order: Vec::new(),
            depth: 1,
            outer_loop_vars: std::mem::take(&mut self.loop_vars),
        });
        let body = self.expr(&t.body, true);
        let frame = self.frames.pop();
        self.in_default -= u32::from(t.scope.body != 0);
        self.deps.pop();
        (self.ctx, self.cells, self.seq_args, self.copies, self.peak) = saved;
        self.defining_templates.pop();
        let frame = frame?;
        self.loop_vars = frame.outer_loop_vars;

        if !matches!(body.ty, Type::Seq | Type::Int | Type::Error) {
            self.error(
                codes::TEMPLATE_RESULT,
                t.body.span,
                format!(
                    "a template gives a sequence or an int, but the body of `{}` is {}",
                    t.name.name,
                    article(&body.ty)
                ),
            );
        }
        let failed = |c: &Self| c.diags[before..].iter().any(Diagnostic::is_error);
        if !failed(self) {
            for b in frame.params.iter().filter(|b| b.reads == 0) {
                self.diags.push(Diagnostic::error(
                    codes::TEMPLATE_UNUSED_PARAMETER,
                    b.span,
                    format!(
                        "the body of `{}` does not read the parameter `{}`; remove it",
                        t.name.name, b.name
                    ),
                ));
            }
        }
        let ok = !failed(self) && matches!(body.ty, Type::Seq | Type::Int);
        let sig = Rc::new(Signature {
            params: frame
                .params
                .iter()
                .map(|b| (b.name.clone(), b.value.ty.clone()))
                .collect(),
            result: if ok { body.ty } else { Type::Error },
            order: frame.order,
            depth: frame.depth,
        });
        self.templates[i].slot = Slot::Done(sig.clone());
        Some(sig)
    }

    /// A name in a template body: a parameter, or an error. `None`: not in a body, or a loop
    /// variable of the body.
    pub fn template_name(&mut self, name: &str, span: Span) -> Option<Expr> {
        let copies = self.copies;
        let frame = self.frames.last_mut()?;
        if let Some(i) = frame.params.iter().position(|b| b.name == name) {
            let b = &mut frame.params[i];
            if b.reads == 0 && frame.defining {
                frame.order.push(i);
            }
            b.reads = b.reads.saturating_add(copies / frame.base.max(1));
            return Some(Expr {
                span,
                ..b.value.clone()
            });
        }
        if self.loop_vars.iter().any(|(v, _)| v == name) {
            return None;
        }
        Some(self.not_a_parameter(&format!("`{name}`"), span))
    }

    /// `site`, `index` or a name of the file in a template body.
    pub fn not_a_parameter(&mut self, what: &str, span: Span) -> Expr {
        let params: Vec<String> = self.frames.last().map_or(Vec::new(), |f| {
            f.params.iter().map(|b| format!("`{}`", b.name)).collect()
        });
        let has = if params.is_empty() {
            "this template has no parameters".to_string()
        } else {
            format!("the parameters are {}", params.join(", "))
        };
        self.error(
            codes::TEMPLATE_CLOSED,
            span,
            format!(
                "{what} is not a parameter: a template body reads only its parameters ({has}); add a parameter and pass {what} in the call"
            ),
        );
        Expr::error(span)
    }

    /// Whether `name` is a parameter of the template whose body is being checked.
    pub fn template_parameter(&self, name: &str) -> Option<Span> {
        let frame = self.frames.last()?;
        frame.params.iter().find(|b| b.name == name).map(|b| b.span)
    }

    /// The arguments of a call, one per parameter: `seq` parameters by position or by name,
    /// the others by name (as the built-in functions and `extern` functions take them).
    fn template_args<'c>(
        &mut self,
        c: &'c ast::Call,
        sig: &Signature,
    ) -> Option<Vec<&'c ast::Arg>> {
        let name = &c.name.name;
        let positional: Vec<usize> = (0..sig.params.len())
            .filter(|i| sig.params[*i].1 == Type::Seq)
            .collect();
        let mut slots: Vec<Option<&ast::Arg>> = vec![None; sig.params.len()];
        let mut ok = true;
        let mut next = 0;
        for arg in &c.args.args {
            let slot = match &arg.name {
                None => match positional.get(next) {
                    Some(&pi) => {
                        next += 1;
                        pi
                    }
                    None => {
                        let named: Vec<&str> = sig
                            .params
                            .iter()
                            .filter(|p| p.1 != Type::Seq)
                            .map(|p| p.0.as_str())
                            .collect();
                        let hint = if named.is_empty() {
                            String::new()
                        } else {
                            format!(
                                "; its other arguments are named: `{}:`",
                                named.join(":`, `")
                            )
                        };
                        self.error(
                            codes::TOO_MANY_POSITIONAL,
                            arg.span,
                            format!(
                                "`{name}` takes {} positional argument{}{hint}",
                                positional.len(),
                                if positional.len() == 1 { "" } else { "s" }
                            ),
                        );
                        ok = false;
                        continue;
                    }
                },
                Some(id) => match sig.params.iter().position(|p| p.0 == id.name) {
                    Some(pi) => pi,
                    None => {
                        let names: Vec<&str> = sig.params.iter().map(|p| p.0.as_str()).collect();
                        let what = format!("argument of `{name}`");
                        self.unknown(
                            codes::UNKNOWN_ARGUMENT,
                            id.span,
                            &what,
                            &id.name,
                            &names,
                            false,
                        );
                        ok = false;
                        continue;
                    }
                },
            };
            if let Some(first) = slots[slot] {
                let first = first.span;
                self.error(
                    codes::DUPLICATE_ARGUMENT,
                    arg.span,
                    format!("`{}` is given twice", sig.params[slot].0),
                );
                self.label(first, "first given here");
                ok = false;
            } else {
                slots[slot] = Some(arg);
            }
        }
        for (slot, (param, ty)) in slots.iter().zip(&sig.params) {
            if slot.is_none() {
                let how = if *ty == Type::Seq {
                    format!("the sequence `{param}`, by position or as `{param}:`")
                } else {
                    format!("the argument `{param}:` ({})", article(ty))
                };
                self.error(
                    codes::MISSING_ARGUMENT,
                    c.name.span,
                    format!("`{name}` needs {how}; a template parameter has no default"),
                );
                ok = false;
            }
        }
        let slots: Option<Vec<&ast::Arg>> = slots.into_iter().collect();
        slots.filter(|_| ok)
    }

    /// Checks one argument against the type of its parameter. A numeric or `bool` parameter
    /// also takes a measurement of its type; what the body may do with it is checked there.
    fn template_arg(&mut self, arg: &ast::Arg, param: &str, want: &Type) -> Option<Expr> {
        let ast::ValueKind::Expr(e) = &arg.value.kind else {
            self.error(
                codes::TYPE_MISMATCH,
                arg.value.span,
                format!(
                    "`{param}` takes {}, not a list, a range or a map",
                    article(want)
                ),
            );
            return None;
        };
        let before = self.diags.len();
        let x = self.expr(e, *want == Type::Seq);
        let fits = match (want, &x.ty) {
            (_, Type::Error) => return None,
            (Type::Seq, Type::Seq) => true,
            (Type::Seq, _) => false,
            (Type::Bool, found) => matches!(found.scalar(), Type::Bool),
            (_, Type::Measurement(found)) => {
                **found == *want
                    || **found == Type::Error
                    || (*want == Type::Float && **found == Type::Int)
            }
            _ => {
                self.coerce(&x, want, param);
                return (self.diags.len() == before).then_some(x);
            }
        };
        if !fits {
            let wanted = match want {
                Type::Bool => "a bool measurement".to_string(),
                Type::Seq => "a sequence".to_string(),
                other => article(other).to_string(),
            };
            self.error(
                codes::TYPE_MISMATCH,
                e.span,
                format!("`{param}` takes {wanted}, found {}", article(&x.ty)),
            );
            return None;
        }
        Some(x)
    }

    /// A call of template `i`: the body with the arguments in the place of the parameters.
    pub fn template_call(&mut self, c: &ast::Call, span: Span, i: usize) -> Expr {
        self.templates[i].called = true;
        let Some(sig) = self.template_signature(i, c.name.span) else {
            return Expr::error(span);
        };
        let t = self.templates[i].t;
        let name = t.name.name.as_str();
        let Some(args) = self.template_args(c, &sig) else {
            return Expr::error(span);
        };
        let defining = self.defining();
        if defining {
            if let Some(frame) = self.frames.last_mut() {
                frame.depth = frame.depth.max(sig.depth + 1);
                if sig.depth + 1 > MAX_DEPTH && sig.result != Type::Error {
                    self.error(
                        codes::TEMPLATE_DEPTH,
                        c.name.span,
                        format!(
                            "template calls are nested deeper than {MAX_DEPTH}: the body of `{name}` already nests {} calls",
                            sig.depth
                        ),
                    );
                    return Expr::error(span);
                }
            }
        }

        // The arguments, in the order in which the body reads them.
        let site = self.copies;
        let count = sig.params.len();
        let mut order = sig.order.clone();
        order.extend((0..count).filter(|p| !sig.order.contains(p)));
        let mut values: Vec<Option<Expr>> = vec![None; count];
        let mut peaks = vec![site; count];
        let mut reads: Vec<Vec<u64>> = vec![Vec::new(); count];
        for p in order {
            let (param, want) = &sig.params[p];
            // What the argument copies of the parameters of the enclosing body is counted
            // apart: it is multiplied by the reads of this parameter below.
            let outer_reads: Option<Vec<u64>> =
                self.frames.last_mut().filter(|_| !defining).map(|f| {
                    f.params
                        .iter_mut()
                        .map(|b| std::mem::take(&mut b.reads))
                        .collect()
                });
            let outer_peak = std::mem::replace(&mut self.peak, site);
            values[p] = self.template_arg(args[p], param, want);
            peaks[p] = self.peak;
            self.peak = self.peak.max(outer_peak);
            if let (Some(outer), Some(frame)) = (outer_reads, self.frames.last_mut()) {
                reads[p] = frame
                    .params
                    .iter_mut()
                    .zip(outer)
                    .map(|(b, before)| std::mem::replace(&mut b.reads, before))
                    .collect();
            }
        }
        let values: Option<Vec<Expr>> = values.into_iter().collect();
        let Some(values) = values.filter(|_| sig.result != Type::Error) else {
            return Expr::error(span);
        };
        if defining {
            // The body was checked with its declaration; its values are checked by the calls.
            return unknown(&format!("{name}(...)"), span, sig.result.clone());
        }

        if self.frames.is_empty() {
            self.expansions = 0;
        }
        self.expansions += 1;
        if self.expansions > MAX_EXPANSIONS {
            if self.expansions == MAX_EXPANSIONS + 1 {
                self.error(
                    codes::EXPANSION_LIMIT,
                    c.name.span,
                    format!(
                        "one call expands more than {MAX_EXPANSIONS} templates (the calls that the bodies make are counted)"
                    ),
                );
            }
            return Expr::error(span);
        }

        let before = self.diags.len();
        self.frames.push(Frame {
            scope: t.scope.body,
            params: t
                .params
                .iter()
                .zip(values)
                .map(|(p, value)| Binding {
                    name: p.name.name.clone(),
                    span: p.name.span,
                    value,
                    reads: 0,
                })
                .collect(),
            base: site,
            defining: false,
            order: Vec::new(),
            depth: 1,
            outer_loop_vars: std::mem::take(&mut self.loop_vars),
        });
        // Defaults in the body were written out with its declaration.
        self.in_default += 1;
        let body = self.expr(&t.body, sig.result == Type::Seq);
        self.in_default -= 1;
        let Some(frame) = self.frames.pop() else {
            return Expr::error(span);
        };
        self.loop_vars = frame.outer_loop_vars;

        // A problem of the body with these arguments: reported at the call, with the place
        // in the body as a label. Once per problem, not once per copy.
        let mut found: Vec<Diagnostic> = Vec::new();
        for mut d in self.diags.split_off(before) {
            d.labels.push(Label {
                span: d.span,
                message: format!("in the body of template `{name}`"),
            });
            d.span = c.span;
            d.fix = None;
            if !found.contains(&d) {
                found.push(d);
            }
        }
        let mut failed = found.iter().any(Diagnostic::is_error);
        self.diags.extend(found);

        // The limit of section 19.5: a parameter read k times makes k copies of its argument.
        for (p, b) in frame.params.iter().enumerate() {
            let total = peaks[p].saturating_mul(b.reads);
            if total > MAX_COPIES && !failed {
                self.error(
                    codes::EXPANSION_LIMIT,
                    args[p].span,
                    format!(
                        "this call of `{name}` makes {total} copies of an expression: its body reads `{}` {} time{} and the copies multiply with the repetitions around the call and inside the argument; the limit is {MAX_COPIES}",
                        b.name,
                        b.reads,
                        if b.reads == 1 { "" } else { "s" }
                    ),
                );
                failed = true;
            }
            self.peak = self.peak.max(total.min(MAX_COPIES));
            if let Some(outer) = self.frames.last_mut() {
                for (q, n) in outer.params.iter_mut().zip(&reads[p]) {
                    q.reads = q.reads.saturating_add(n.saturating_mul(b.reads));
                }
            }
        }
        if failed || body.ty == Type::Error {
            return Expr::error(span);
        }
        Expr { span, ..body }
    }
}
