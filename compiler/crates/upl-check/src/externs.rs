//! `extern` blocks and calls of plugin functions (`compiler/spec/upl.md` section 15).
//!
//! A declared signature is converted into a [`Sig`] of the built-in signature table's own
//! representation, so that an external call goes through [`Checker::call`] like any other:
//! positional and named arguments, defaults, types, units and closed word sets are checked by
//! the same code. What is specific to externals is the plugin namespace, the flags and the
//! call argument `on_error`.

use crate::builtins::{self, Cost, Dim, Kind, MeasureOf, Res, Sig, Ty};
use crate::check::Checker;
use crate::codes;
use crate::hir::{self, DeclRef, ExternParam, ExternType};
use std::collections::HashMap;
use upl_syntax::ast::{self, DeclKind, FlagKind, PTypeKind, SigKind};
use upl_syntax::{Diagnostic, Span};

/// One declared function of a plugin.
pub(crate) struct ExternFn {
    pub span: Span,
    pub kind: SigKind,
    pub sig: &'static Sig,
    pub info: hir::External,
    pub used: bool,
}

/// One `extern NAME { ... }` block.
pub(crate) struct Plugin {
    pub span: Span,
    pub name_span: Span,
    pub name: String,
    /// Functions in source order.
    pub functions: Vec<(String, ExternFn)>,
}

impl Plugin {
    fn function(&mut self, name: &str) -> Option<&mut ExternFn> {
        self.functions
            .iter_mut()
            .find(|(n, _)| n == name)
            .map(|(_, f)| f)
    }
}

fn extern_type(ty: &ast::PType) -> ExternType {
    match &ty.kind {
        PTypeKind::Seq => ExternType::Seq,
        PTypeKind::Int => ExternType::Int,
        PTypeKind::Float => ExternType::Float,
        PTypeKind::Bool => ExternType::Bool,
        PTypeKind::Unit(u) => ExternType::Unit(*u),
        PTypeKind::Conditions => ExternType::Conditions,
        PTypeKind::Measure => ExternType::Measure,
        PTypeKind::Words(words) => {
            ExternType::Words(words.iter().map(|w| w.name.clone()).collect())
        }
    }
}

/// The parameter type in the representation of the signature table. Called only while a new
/// signature is interned, so the leaked word lists are bounded by the distinct signatures.
fn table_type(ty: &ast::PType) -> Ty {
    match &ty.kind {
        PTypeKind::Seq => Ty::Seq,
        PTypeKind::Int => Ty::Int,
        PTypeKind::Float => Ty::Float,
        PTypeKind::Bool => Ty::Enum(builtins::BOOL),
        // `%` cannot be written as a type; a unit without a dimension is read as a float.
        PTypeKind::Unit(u) => Dim::of(*u).map_or(Ty::Float, Ty::Qty),
        PTypeKind::Conditions => Ty::Conditions,
        PTypeKind::Measure => Ty::Measure(MeasureOf::Any),
        PTypeKind::Words(words) => {
            let words: Vec<&'static str> = words.iter().map(|w| builtins::leak(&w.name)).collect();
            Ty::Enum(Box::leak(words.into_boxed_slice()))
        }
    }
}

fn default_text(e: &ast::Expr) -> Option<String> {
    match &e.kind {
        ast::ExprKind::Name(n) => Some(n.clone()),
        ast::ExprKind::Number(n) => Some(n.text.clone()),
        ast::ExprKind::Quantity(q) => Some(format!("{} {}", q.number.text, q.unit.as_str())),
        ast::ExprKind::Neg(inner) => match inner.kind {
            ast::ExprKind::Number(_) | ast::ExprKind::Quantity(_) => {
                Some(format!("-{}", default_text(inner)?))
            }
            _ => None,
        },
        _ => None,
    }
}

impl<'a> Checker<'a> {
    /// Pass 0: every `extern` block, its signatures converted and registered.
    pub(crate) fn externs(&mut self, file: &'a ast::File) {
        for decl in &file.decls {
            let DeclKind::Extern(block) = &decl.kind else {
                continue;
            };
            if let Some(first) = self.plugins.iter().find(|p| p.name == block.name.name) {
                let first = first.name_span;
                self.error(
                    codes::DUPLICATE_PLUGIN,
                    block.name.span,
                    format!(
                        "plugin `{}` is declared twice; write all its functions in one `extern` block",
                        block.name.name
                    ),
                );
                self.label(first, "first declared here");
                continue;
            }
            let mut plugin = Plugin {
                span: decl.span,
                name_span: block.name.span,
                name: block.name.name.clone(),
                functions: Vec::new(),
            };
            for sig in &block.sigs {
                if let Some(first) = plugin.function(&sig.name.name).map(|f| f.span) {
                    self.error(
                        codes::DUPLICATE_SIGNATURE,
                        sig.name.span,
                        format!(
                            "`{}` is declared twice in plugin `{}` (measurements and steps share one namespace)",
                            sig.name.name, plugin.name
                        ),
                    );
                    self.label(first, "first declared here");
                    continue;
                }
                let function = self.extern_sig(&plugin.name, sig);
                plugin.functions.push((sig.name.name.clone(), function));
            }
            self.plugins.push(plugin);
        }
    }

    fn extern_sig(&mut self, plugin: &str, sig: &ast::ExternSig) -> ExternFn {
        let measure = sig.kind == SigKind::Measure;
        let mut seen: HashMap<&str, Span> = HashMap::new();
        for p in &sig.params {
            if let Some(first) = seen.insert(&p.name.name, p.name.span) {
                self.error(
                    codes::DUPLICATE_PARAMETER,
                    p.name.span,
                    format!("parameter `{}` is declared twice", p.name.name),
                );
                self.label(first, "first declared here");
            } else if measure && p.name.name == "on_error" {
                self.error(
                    codes::DUPLICATE_PARAMETER,
                    p.name.span,
                    "`on_error` is the call argument that every external measurement has (`on_error: fail | drop`); a parameter cannot have this name",
                );
            }
            match (&p.ty.kind, measure) {
                (PTypeKind::Measure, true) => self.error(
                    codes::EXTERN_PARAM_TYPE,
                    p.ty.span,
                    format!(
                        "a measurement cannot take a `measure` parameter (`{}`); only a `step` receives measurement values",
                        p.name.name
                    ),
                ),
                (PTypeKind::Seq, false) => self.error(
                    codes::EXTERN_PARAM_TYPE,
                    p.ty.span,
                    format!(
                        "a step cannot take a `seq` parameter (`{}`); it receives every oligo and part of each candidate",
                        p.name.name
                    ),
                ),
                (PTypeKind::Words(words), _) => {
                    for (i, w) in words.iter().enumerate() {
                        if words[..i].iter().any(|x| x.name == w.name) {
                            self.error(
                                codes::EXTERN_PARAM_TYPE,
                                w.span,
                                format!("the word `{}` is listed twice", w.name),
                            );
                        }
                    }
                }
                _ => {}
            }
            if let Some(default) = &p.default {
                self.extern_default(p, default);
            }
        }
        if measure && !sig.params.iter().any(|p| p.ty.kind == PTypeKind::Seq) {
            self.error(
                codes::EXTERN_PARAM_TYPE,
                sig.name.span,
                format!(
                    "measurement `{}` needs at least one `seq` parameter: a measurement is a value of each candidate's sequences",
                    sig.name.name
                ),
            );
        }
        let mut flags: Vec<FlagKind> = Vec::new();
        for flag in &sig.flags {
            let name = flag.kind.as_str();
            if flags.contains(&flag.kind) {
                self.error(
                    codes::EXTERN_FLAG,
                    flag.span,
                    format!("the flag `{name}` is given twice"),
                );
                continue;
            }
            match (flag.kind, measure) {
                (FlagKind::PerTarget, true) => self.error(
                    codes::EXTERN_FLAG,
                    flag.span,
                    "`per_target` applies to a `step`; a measurement is always computed per candidate",
                ),
                (FlagKind::Heavy, false) => self.error(
                    codes::EXTERN_FLAG,
                    flag.span,
                    "`heavy` applies to a `measure`; steps run in the order of the `select` block",
                ),
                _ => flags.push(flag.kind),
            }
        }

        let signature = upl_syntax::extern_sig_text(sig);
        let name = format!("{plugin}.{}", sig.name.name);
        let table_sig = builtins::intern(&format!("{plugin}\n{signature}"), || {
            let mut params: Vec<builtins::Param> = sig
                .params
                .iter()
                .map(|p| {
                    let default = p
                        .default
                        .as_ref()
                        .and_then(default_text)
                        .map(|t| builtins::leak(&t));
                    builtins::extern_param(builtins::leak(&p.name.name), table_type(&p.ty), default)
                })
                .collect();
            if measure {
                params.push(builtins::extern_param(
                    "on_error",
                    Ty::Enum(builtins::ON_ERROR),
                    Some("drop"),
                ));
            }
            let result = match sig.ret.as_ref().map(|r| &r.kind) {
                Some(PTypeKind::Int) => Res::Int,
                Some(PTypeKind::Float) => Res::Float,
                Some(PTypeKind::Bool) => Res::Bool,
                Some(PTypeKind::Unit(u)) => Dim::of(*u).map_or(Res::Float, Res::Qty),
                _ => Res::None,
            };
            Sig {
                name: builtins::leak(&name),
                kind: if measure {
                    Kind::Measurement
                } else {
                    Kind::Step
                },
                params: Box::leak(params.into_boxed_slice()),
                result,
            }
        });
        let info = hir::External {
            plugin: plugin.to_string(),
            function: sig.name.name.clone(),
            signature,
            cost: if flags.contains(&FlagKind::Heavy) {
                Cost::Heavy
            } else {
                Cost::Medium
            },
            needs_reference: flags.contains(&FlagKind::Reference),
            per_target: flags.contains(&FlagKind::PerTarget),
            on_error: hir::OnError::Drop,
            params: sig
                .params
                .iter()
                .map(|p| ExternParam {
                    name: p.name.name.clone(),
                    ty: extern_type(&p.ty),
                })
                .collect(),
            result: sig.ret.as_ref().map(extern_type),
        };
        ExternFn {
            span: sig.span,
            kind: sig.kind,
            sig: table_sig,
            info,
            used: false,
        }
    }

    /// A default is a constant of the declaration: a word of the set, `true`/`false`, a number
    /// or a quantity. Its type is checked by the code that checks arguments.
    fn extern_default(&mut self, p: &ast::Param, default: &ast::Expr) {
        let name = &p.name.name;
        let reason = match (&p.ty.kind, default_text(default)) {
            (PTypeKind::Seq | PTypeKind::Conditions | PTypeKind::Measure, _) => Some(format!(
                "a `{}` parameter cannot have a default; it names something of the protocol",
                p.ty.text()
            )),
            (_, None) => Some(
                "a default is a constant: a word, a number or a quantity such as `2 nt`"
                    .to_string(),
            ),
            _ => None,
        };
        if let Some(reason) = reason {
            self.error(
                codes::EXTERN_DEFAULT,
                default.span,
                format!("invalid default of `{name}`: {reason}"),
            );
            return;
        }
        let value = ast::Value {
            span: default.span,
            kind: ast::ValueKind::Expr(default.clone()),
        };
        let ty = table_type_checked(&p.ty);
        self.in_default += 1;
        self.value(&value, &ty, name);
        self.in_default -= 1;
    }

    /// Resolves `plugin.function(...)` to its signature; `want` is the kind the position needs.
    pub(crate) fn extern_call(
        &mut self,
        c: &ast::Call,
        want: SigKind,
    ) -> Option<(&'static Sig, hir::External)> {
        let namespace = c.plugin.as_ref()?;
        let Some(pi) = self.plugins.iter().position(|p| p.name == namespace.name) else {
            let names: Vec<String> = self.plugins.iter().map(|p| p.name.clone()).collect();
            let names: Vec<&str> = names.iter().map(String::as_str).collect();
            self.unknown(
                codes::UNKNOWN_PLUGIN,
                namespace.span,
                "plugin",
                &namespace.name,
                &names,
                false,
            );
            if let Some(d) = self.diags.last_mut() {
                d.message.push_str(&format!(
                    "; a plugin is declared with `extern {} {{ ... }}` (`uprobe-upl plugin describe {}` prints the block)",
                    namespace.name, namespace.name
                ));
            }
            return None;
        };
        self.used_plugins.insert(pi);
        let plugin = &mut self.plugins[pi];
        let block = plugin.span;
        let Some(f) = plugin.function(&c.name.name) else {
            let names: Vec<String> = plugin.functions.iter().map(|(n, _)| n.clone()).collect();
            let names: Vec<&str> = names.iter().map(String::as_str).collect();
            let what = format!("function of plugin `{}`", namespace.name);
            self.unknown(
                codes::UNKNOWN_PLUGIN_FUNCTION,
                c.name.span,
                &what,
                &c.name.name,
                &names,
                false,
            );
            self.label(block, "the plugin's functions are declared here");
            return None;
        };
        if f.kind != want {
            let (span, is, needs) = match want {
                SigKind::Measure => (f.span, "a step", "`measure` needs a measurement"),
                SigKind::Step => (
                    f.span,
                    "a measurement",
                    "a `select` block holds steps; declare `measure NAME = ...` and pass `NAME` to a step",
                ),
            };
            let message = format!(
                "`{}.{}` is declared as {is}; {needs}",
                namespace.name, c.name.name
            );
            self.error(codes::EXTERN_WRONG_KIND, c.name.span, message);
            self.label(span, "declared here");
            return None;
        }
        f.used = true;
        Some((f.sig, f.info.clone()))
    }

    /// A plugin call written where no external function can stand (an expression, an argument,
    /// `site =`).
    pub(crate) fn extern_misplaced(&mut self, c: &ast::Call) {
        let Some(namespace) = &c.plugin else { return };
        let kind = self
            .plugins
            .iter_mut()
            .find(|p| p.name == namespace.name)
            .and_then(|p| p.function(&c.name.name))
            .map(|f| f.kind);
        let name = format!("{}.{}", namespace.name, c.name.name);
        match kind {
            Some(SigKind::Measure) => self.error(
                codes::MEASUREMENT_OUTSIDE_MEASURE,
                c.name.span,
                format!(
                    "`{name}` is a measurement function and is called only in `measure`: declare `measure NAME = {name}(...)` and use `NAME` here"
                ),
            ),
            Some(SigKind::Step) => self.error(
                codes::EXTERN_WRONG_KIND,
                c.name.span,
                format!("`{name}` is a step and is called only inside `select {{ }}`"),
            ),
            // Reports the unknown plugin or function.
            None => {
                self.extern_call(c, SigKind::Measure);
            }
        }
    }

    /// Rules of an external call beyond its signature; fills in what the call decides.
    pub(crate) fn extern_rules(
        &mut self,
        call: &mut hir::Call,
        mut info: hir::External,
        name_span: Span,
    ) {
        if call.word("on_error") == Some("fail") {
            info.on_error = hir::OnError::Fail;
        }
        // The whole record goes over the wire, so every field without a default is needed.
        for arg in &call.args {
            let Some(hir::ExprKind::Ref {
                decl: DeclRef::Conditions(ci),
                name,
            }) = arg.value.expr().map(|e| &e.kind)
            else {
                continue;
            };
            let (ci, name, at) = (*ci, name.clone(), arg.value.span);
            for field in builtins::NO_DEFAULT_FIELDS {
                if self.conditions[ci].call.arg(field).is_some() {
                    continue;
                }
                self.error(
                    codes::CONDITIONS_FIELD,
                    at,
                    format!(
                        "`{}` receives every field of the conditions; `{name}` does not declare `{field}`",
                        call.name
                    ),
                );
                let span = self.conditions[ci].span;
                self.label(
                    span,
                    format!("`{name}` has no `{field}` and it has no default"),
                );
            }
        }
        if info.needs_reference && !self.has_reference {
            self.error(
                codes::EXTERN_NEEDS_REFERENCE,
                name_span,
                format!(
                    "`{}` has the flag `reference` and reads the bound reference, but the protocol declares no `reference`",
                    call.name
                ),
            );
        }
        call.external = Some(Box::new(info));
    }

    /// The warning for a plugin none of whose functions is called, and the HIR records.
    pub(crate) fn finish_plugins(&mut self) -> Vec<hir::Plugin> {
        let plugins = std::mem::take(&mut self.plugins);
        for (i, p) in plugins.iter().enumerate() {
            if !self.used_plugins.contains(&i) {
                self.diags.push(Diagnostic::warning(
                    codes::UNUSED_PLUGIN,
                    p.name_span,
                    format!(
                        "plugin `{}` is declared but none of its functions is called; the declaration still has to match the installed plugin",
                        p.name
                    ),
                ));
            }
        }
        plugins
            .into_iter()
            .map(|p| hir::Plugin {
                span: p.span,
                name: p.name,
                functions: p
                    .functions
                    .into_iter()
                    .map(|(name, f)| hir::PluginFn {
                        span: f.span,
                        kind: f.kind.as_str(),
                        name,
                        signature: f.info.signature,
                        used: f.used,
                    })
                    .collect(),
            })
            .collect()
    }
}

/// The type a default is checked against. Unlike [`table_type`] this is used on every check,
/// so a word set is checked through a list built here and nothing is kept.
fn table_type_checked(ty: &ast::PType) -> Ty {
    match &ty.kind {
        PTypeKind::Words(words) => {
            let key = words
                .iter()
                .map(|w| w.name.as_str())
                .collect::<Vec<_>>()
                .join("|");
            // One interned carrier signature per distinct word set.
            let carrier = builtins::intern(&format!("\nwords\n{key}"), || Sig {
                name: "",
                kind: Kind::Helper,
                params: Box::leak(Box::new([builtins::extern_param("", table_type(ty), None)])),
                result: Res::None,
            });
            carrier.params[0].ty
        }
        _ => table_type(ty),
    }
}
