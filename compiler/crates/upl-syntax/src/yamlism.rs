//! Habits of the YAML protocol format met in a UPL file (`diagnostics.md`, "YAML habits"):
//! `key: value` and `- item` where a declaration is expected, quoted keys, and YAML booleans.
//! Each gets one diagnostic that shows the UPL spelling, and the parser recovers so that the
//! same line gives no second error. (`#` comments are handled by the lexer.)

use super::*;

/// The UPL word for a boolean written the YAML or Python way.
fn yaml_boolean(word: &str) -> Option<&'static str> {
    match word {
        "True" | "TRUE" | "yes" | "Yes" | "YES" => Some("true"),
        "False" | "FALSE" | "no" | "No" | "NO" => Some("false"),
        _ => None,
    }
}

fn is_identifier(word: &str) -> bool {
    let mut chars = word.chars();
    chars
        .next()
        .is_some_and(|c| c.is_ascii_alphabetic() || c == '_')
        && chars.all(|c| c.is_ascii_alphanumeric() || c == '_')
        && Kw::lookup(word).is_none()
}

/// What a declaration looks like, for the keyword written with a colon.
const DECLARATIONS: &str = "`reference NAME`, `targets { gene NAME }`, `site = windows(...)`, \
     `oligo NAME = EXPRESSION`, `measure NAME = function(...)`, `emit NAME`";

impl Parser<'_> {
    fn token(&self, n: usize) -> &Token {
        &self.toks[(self.pos + n).min(self.toks.len() - 1)]
    }

    /// No line break between the token `n` ahead and the token before it.
    fn same_line(&self, n: usize) -> bool {
        let i = (self.pos + n).min(self.toks.len() - 1);
        i > 0 && !self.src[self.toks[i - 1].span.end..self.toks[i].span.start].contains('\n')
    }

    fn at_column_zero(&self) -> bool {
        let start = self.span().start;
        start == 0 || self.src.as_bytes()[start - 1] == b'\n'
    }

    /// The text of the token `n` ahead when it is a name, string or number that ends its line.
    fn scalar(&self, n: usize) -> Option<&str> {
        let token = self.token(n);
        let simple = matches!(
            token.kind,
            TokenKind::Ident | TokenKind::Str(_) | TokenKind::Int | TokenKind::Float
        );
        let ends_line = self.kind_at(n + 1) == &TokenKind::Eof || !self.same_line(n + 1);
        (simple && self.same_line(n) && ends_line).then(|| self.text(token.span))
    }

    /// True at `key:` (a word, a keyword or a string) or `-` where a declaration is expected.
    pub(super) fn at_yaml_line(&self) -> bool {
        match self.kind() {
            TokenKind::Minus => true,
            TokenKind::Ident | TokenKind::Kw(_) | TokenKind::Str(_) => {
                self.kind_at(1) == &TokenKind::Colon
            }
            _ => false,
        }
    }

    /// True at `key:` whose key is no keyword: the first line of a YAML protocol.
    pub(super) fn at_yaml_key(&self) -> bool {
        matches!(self.kind(), TokenKind::Ident | TokenKind::Str(_))
            && self.kind_at(1) == &TokenKind::Colon
    }

    /// Skips the value of a YAML key: up to the next declaration or the next token in the
    /// first column (the next key), whichever comes first. List items (`-`) belong to the value
    /// also in the first column.
    fn skip_yaml_value(&mut self) {
        while !self.at_decl_start() && (!self.at_column_zero() || self.at(&TokenKind::Minus)) {
            self.bump();
        }
        self.strays.clear();
        self.depth = 0;
    }

    /// The UPL spelling of a top-level key of a YAML protocol; `value` is the token index of
    /// its value.
    fn key_help(&self, key: &str, value: usize) -> Option<String> {
        let scalar = self.scalar(value);
        let name = |fallback: &str| -> String {
            scalar
                .filter(|v| is_identifier(v))
                .unwrap_or(fallback)
                .to_string()
        };
        Some(match key {
            "name" => format!(
                "the header `protocol {}`, the first line of the file",
                name("NAME")
            ),
            "description" => format!(
                "it in the header: `protocol NAME {}`",
                scalar
                    .filter(|v| v.starts_with('"'))
                    .unwrap_or("\"description\"")
            ),
            "genome" => format!(
                "`reference {}`",
                scalar
                    .filter(|v| v.starts_with('"') || is_identifier(v))
                    .unwrap_or("NAME")
            ),
            "extracts" | "target_region" => {
                "the windows as `site = windows(mrna(), length: 30 nt)`".to_string()
            }
            "encoding" => {
                "`table NAME(column: seq) { ROW = [\"ACGT\"] }`, and `gene G with NAME ROW` \
                 in `targets`"
                    .to_string()
            }
            "probes" => {
                "`part NAME = EXPRESSION`, `oligo NAME = EXPRESSION` and `emit NAME`".to_string()
            }
            "attributes" => "`measure NAME = function(...)`".to_string(),
            "post_process" | "filters" => {
                "`require CONDITION` for a filter and `select { step(...) }` for the steps"
                    .to_string()
            }
            "hybridization" => "`conditions NAME(temperature: 37 C, sodium: 390 mM)`".to_string(),
            "gene_expression" => "`sample NAME(...)`".to_string(),
            "meta" => {
                "`//` comments, and `from \"...\"` after the value a source belongs to".to_string()
            }
            _ => return None,
        })
    }

    /// The form of the declaration `kw` starts; `None` for a keyword that starts none.
    fn keyword_form(&self, kw: Kw) -> Option<String> {
        let name = || -> &str {
            self.scalar(2)
                .filter(|v| is_identifier(v))
                .unwrap_or("NAME")
        };
        Some(match kw {
            Kw::Protocol => format!("protocol {}", name()),
            Kw::Reference => format!(
                "reference {}",
                self.scalar(2)
                    .filter(|v| v.starts_with('"') || is_identifier(v))
                    .unwrap_or("NAME")
            ),
            Kw::Emit => format!("emit {}", name()),
            Kw::Extern => "extern NAME { ... }".to_string(),
            Kw::Targets => "targets { gene NAME }".to_string(),
            Kw::Table => "table NAME(column: seq) { ROW = [\"ACGT\"] }".to_string(),
            Kw::Conditions => "conditions NAME(...)".to_string(),
            Kw::Sample => "sample NAME(...)".to_string(),
            Kw::Site => "site = windows(...)".to_string(),
            Kw::Part => "part NAME = EXPRESSION".to_string(),
            Kw::Oligo => "oligo NAME = EXPRESSION".to_string(),
            Kw::Modify => "modify OLIGO(...)".to_string(),
            Kw::Measure => "measure NAME = function(...)".to_string(),
            Kw::Require => "require CONDITION".to_string(),
            Kw::Select => "select { step(...) }".to_string(),
            Kw::Summary => "summary(...)".to_string(),
            _ => return None,
        })
    }

    /// Reports the YAML line at the current token (`at_yaml_line`) and recovers: a keyword
    /// with a colon goes on as its declaration, anything else is skipped with its value.
    pub(super) fn yaml_line(&mut self, decls: &mut Vec<Decl>) {
        let span = self.span();
        let written = self.text(span).to_string();
        match self.kind().clone() {
            TokenKind::Minus => {
                self.error(
                    codes::YAML_LIST_ITEM,
                    span,
                    "`- item` is a YAML list item, not a declaration; a UPL list is `[a, b]` inside \
                     a call, and the targets are `gene NAME`, `region \"chr1:100-200\"` or \
                     `sequence NAME = \"ACGT\"` inside `targets { }`",
                );
                self.bump();
                self.skip_yaml_value();
            }
            TokenKind::Kw(kw) => self.yaml_keyword(kw, decls),
            kind => {
                let (code, what, key) = match kind {
                    TokenKind::Str(key) => (codes::QUOTED_KEY, "a quoted key (YAML or JSON)", key),
                    _ => (
                        codes::YAML_KEY,
                        "a key of the YAML protocol format",
                        written.clone(),
                    ),
                };
                let message = match self.key_help(&key, 2) {
                    Some(help) => format!(
                        "`{written}:` is {what}, not a UPL declaration; UPL writes {help} \
                         (`uprobe-upl migrate` translates a YAML protocol)"
                    ),
                    None => format!(
                        "`{written}:` is {what}, not a UPL declaration; a declaration starts with \
                         a keyword and has no `:` after it ({DECLARATIONS}); `name: value` is an \
                         argument inside `( )`"
                    ),
                };
                self.error(code, span, message);
                self.bump();
                self.bump();
                self.skip_yaml_value();
            }
        }
    }

    /// `keyword:` where a declaration is expected.
    fn yaml_keyword(&mut self, kw: Kw, decls: &mut Vec<Decl>) {
        let colon = self.token(1).span;
        if kw == Kw::Targets && self.kind_at(2) == &TokenKind::Minus {
            return self.yaml_targets(decls);
        }
        let word = kw.as_str();
        let Some(form) = self.keyword_form(kw) else {
            let message = format!(
                "`{word}:` is not a UPL declaration; a declaration starts with a keyword and has \
                 no `:` after it ({DECLARATIONS})"
            );
            self.error(codes::YAML_KEY, self.span(), message);
            self.bump();
            self.bump();
            self.skip_yaml_value();
            return;
        };
        let message = format!(
            "`{word}:` is the YAML spelling; a UPL declaration has no `:` after its keyword: \
             write `{form}`"
        );
        let d = Diagnostic::error(codes::YAML_KEY, colon, message);
        if kw == Kw::Site {
            // `site: windows(...)` goes on as `site = windows(...)`.
            self.diags.push(d.with_fix(colon, " ="));
            self.toks[self.pos + 1].kind = TokenKind::Eq;
        } else {
            // The colon is dropped and the declaration parsed as if it were not there.
            self.diags.push(d.with_fix(colon, ""));
            let mut dropped = self.toks.remove(self.pos + 1);
            let next = &mut self.toks[self.pos + 1];
            dropped.comments.append(&mut next.comments);
            next.comments = dropped.comments;
        }
    }

    /// `targets:` followed by `- NAME` lines. The names are kept as gene targets.
    fn yaml_targets(&mut self, decls: &mut Vec<Decl>) {
        let item = self.begin();
        let blank_before = item.blank_before;
        self.bump();
        let colon = self.bump();
        let mut targets = Vec::new();
        while self.at(&TokenKind::Minus) && !self.same_line(0) && self.scalar(1).is_some() {
            if !matches!(self.kind_at(1), TokenKind::Ident | TokenKind::Str(_)) {
                break;
            }
            let entry = self.begin();
            self.bump();
            let Ok(name) = self.name("a gene name") else {
                break;
            };
            let (trivia, span) = self.finish(entry, true);
            targets.push(Target {
                span,
                trivia,
                kind: TargetKind::Gene(name),
                bindings: Vec::new(),
                not_encoded: None,
                from: Vec::new(),
            });
        }
        let mut listed: Vec<String> = targets
            .iter()
            .take(4)
            .map(|t| match &t.kind {
                TargetKind::Gene(name) => format!("gene {}", self.text(name.span())),
                _ => String::new(),
            })
            .collect();
        if targets.is_empty() {
            listed.push("gene NAME".to_string());
        } else if targets.len() > 4 {
            listed.push("...".to_string());
        }
        let message = format!(
            "`targets:` with a `- NAME` list is the YAML spelling; UPL lists the targets in \
             braces, each with its kind: write `targets {{ {} }}` (a region is \
             `region \"chr1:100-200\"`, a literal sequence `sequence NAME = \"ACGT\"`)",
            listed.join(" ")
        );
        self.error(codes::YAML_KEY, colon, message);
        let (trivia, span) = self.finish(item, false);
        self.skip_yaml_value();
        if !targets.is_empty() {
            decls.push(Decl {
                span,
                trivia,
                blank_before,
                kind: DeclKind::Targets(Targets {
                    targets,
                    dangling: Vec::new(),
                }),
            });
        }
    }

    /// `- NAME` inside `targets { }`: reported, and read as `gene NAME`.
    pub(super) fn yaml_target_item(&mut self) -> bool {
        if !self.at(&TokenKind::Minus)
            || !matches!(self.kind_at(1), TokenKind::Ident | TokenKind::Str(_))
        {
            return false;
        }
        let dash = self.span();
        let name = self.text(self.token(1).span).to_string();
        let message = format!(
            "`- {name}` is a YAML list item; in UPL a target starts with its kind: write \
             `gene {name}` (or `region \"chr1:100-200\"`, `sequence NAME = \"ACGT\"`)"
        );
        self.diags
            .push(Diagnostic::error(codes::YAML_LIST_ITEM, dash, message).with_fix(dash, "gene"));
        self.toks[self.pos].kind = TokenKind::Kw(Kw::Gene);
        true
    }

    /// `step: true` / `step: false` inside `select { }`: reported and skipped.
    pub(super) fn yaml_switch(&mut self) -> bool {
        if self.kind() != &TokenKind::Ident
            || self.kind_at(1) != &TokenKind::Colon
            || self.kind_at(2) != &TokenKind::Ident
        {
            return false;
        }
        let value = self.token(2).span;
        let word = self.text(value).to_string();
        if word != "true" && word != "false" && yaml_boolean(&word).is_none() {
            return false;
        }
        let step = self.text(self.span()).to_string();
        let message = format!(
            "`{step}: {word}` is the YAML switch of a step, and a step is expected here; in UPL \
             a step runs when it is written, as a call: write `{step}(...)`, or leave it out to \
             switch it off"
        );
        self.error(codes::YAML_BOOLEAN, value, message);
        self.bump();
        self.bump();
        self.bump();
        true
    }

    /// `"name": value` in an argument list: reported, and read as `name: value`. The current
    /// token is the string; the colon is left to the caller.
    pub(super) fn quoted_arg_name(&mut self) -> PResult<Ident> {
        let span = self.span();
        let TokenKind::Str(name) = self.kind().clone() else {
            return Err(());
        };
        if !is_identifier(&name) {
            let message = format!(
                "argument names are identifiers and are not quoted (`name: value`), found {}",
                self.found()
            );
            self.error(codes::QUOTED_KEY, span, message);
            return Err(());
        }
        let message = format!(
            "`\"{name}\":` is a quoted key (YAML or JSON); argument names are not quoted: write \
             `{name}: ...`"
        );
        self.diags
            .push(Diagnostic::error(codes::QUOTED_KEY, span, message).with_fix(span, name.clone()));
        self.bump();
        Ok(Ident { span, name })
    }

    /// `name: True`, `name: yes`: a YAML or Python boolean as the whole value of a named
    /// argument. Reported; the word is then parsed like any other.
    pub(super) fn yaml_boolean_value(&mut self) {
        if self.kind() != &TokenKind::Ident
            || !matches!(self.kind_at(1), TokenKind::Comma | TokenKind::RParen)
        {
            return;
        }
        let span = self.span();
        let word = self.text(span);
        if let Some(upl) = yaml_boolean(word) {
            let message = format!(
                "`{word}` is the YAML (or Python) spelling of a boolean; UPL writes `{upl}`"
            );
            self.diags
                .push(Diagnostic::error(codes::YAML_BOOLEAN, span, message).with_fix(span, upl));
        }
    }
}
