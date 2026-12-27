//! Hand-written recursive-descent parser for the EBNF of `upl.md` section 2.
//!
//! Error recovery: a syntax error ends the current declaration; the parser skips to the next
//! token that starts a declaration (`site` only counts when `=` follows, and no keyword
//! counts when `:` follows) and goes on. Inside
//! `targets { }`, `table { }` and `select { }` it first tries to resume at the next entry of
//! the block. The parser never panics and always returns a tree.

use crate::ast::*;
use crate::diagnostic::{codes, Diagnostic};
use crate::lexer::{lex, Kw, Token, TokenKind};
use crate::span::Span;

#[path = "import.rs"]
mod import;
#[path = "yamlism.rs"]
mod yamlism;
pub use import::parse_at;

/// Deepest nesting of values, expressions and conditions that is accepted.
const MAX_DEPTH: u32 = 64;
/// The functions of a `measure` expression (`upl.md` 22.6): called there, their arguments
/// are operands of the expression.
pub const ARITH_FUNCTIONS: [&str; 3] = ["min", "max", "abs"];
/// Longest chain of `+`, `and`, `or` operands or of `.name` / `[...]` suffixes that is accepted.
const MAX_CHAIN: u32 = 256;

/// The diagnostic has already been pushed; the caller only has to recover.
type PResult<T> = Result<T, ()>;

/// The result of parsing: always a tree, plus the diagnostics found on the way.
pub struct Parse {
    pub file: File,
    /// Lexical and syntax diagnostics, sorted by position.
    pub diagnostics: Vec<Diagnostic>,
}

/// Parses a UPL source text.
pub fn parse(src: &str) -> Parse {
    let lexed = lex(src);
    let mut p = Parser {
        src,
        toks: lexed.tokens,
        pos: 0,
        diags: lexed.diagnostics,
        strays: Vec::new(),
        depth: 0,
        arith: false,
        arith_args: false,
    };
    let file = p.file();
    let mut diagnostics = p.diags;
    diagnostics.sort_by_key(|d| (d.span.start, d.span.end));
    Parse { file, diagnostics }
}

struct Parser<'a> {
    src: &'a str,
    toks: Vec<Token>,
    pos: usize,
    diags: Vec<Diagnostic>,
    /// Comments met in the interior of an item, waiting to be hoisted to its leading comments.
    strays: Vec<Comment>,
    depth: u32,
    /// Inside the expression of a `measure`, outside every argument list: `count (` opens
    /// a count of conditions there (`upl.md` section 22) and is an ordinary call elsewhere.
    arith: bool,
    /// The next argument list is that of `min`, `max` or `abs` in a `measure` expression:
    /// its arguments are operands of that expression, so `count (` stays a count in them.
    arith_args: bool,
}

/// State captured at the start of a comment-bearing item.
struct ItemStart {
    start: usize,
    blank_before: bool,
    leading: Vec<Comment>,
    mark: usize,
}

fn describe(kind: &TokenKind, text: &str) -> String {
    match kind {
        TokenKind::Ident => format!("identifier `{text}`"),
        TokenKind::Kw(k) => format!("keyword `{}`", k.as_str()),
        TokenKind::Int | TokenKind::Float => format!("number `{text}`"),
        TokenKind::Quantity { .. } => format!("quantity `{text}`"),
        TokenKind::Str(_) => "a string".to_string(),
        TokenKind::Eof => "end of file".to_string(),
        _ => format!("`{text}`"),
    }
}

impl Parser<'_> {
    // ---- token access ------------------------------------------------------------------------

    fn kind(&self) -> &TokenKind {
        &self.toks[self.pos].kind
    }

    fn kind_at(&self, n: usize) -> &TokenKind {
        &self.toks[(self.pos + n).min(self.toks.len() - 1)].kind
    }

    fn at(&self, kind: &TokenKind) -> bool {
        self.kind() == kind
    }

    fn at_kw(&self, kw: Kw) -> bool {
        self.kind() == &TokenKind::Kw(kw)
    }

    fn span(&self) -> Span {
        self.toks[self.pos].span
    }

    fn text(&self, span: Span) -> &str {
        &self.src[span.start..span.end]
    }

    fn prev_end(&self) -> usize {
        if self.pos == 0 {
            0
        } else {
            self.toks[self.pos - 1].span.end
        }
    }

    /// Consumes the current token (never the end-of-file token) and returns its span.
    fn bump(&mut self) -> Span {
        let token = &mut self.toks[self.pos];
        let span = token.span;
        if token.kind != TokenKind::Eof {
            self.strays.append(&mut token.comments);
            token.first_comment_trails = false;
            self.pos += 1;
        }
        span
    }

    fn eat(&mut self, kind: &TokenKind) -> Option<Span> {
        if self.at(kind) {
            Some(self.bump())
        } else {
            None
        }
    }

    fn found(&self) -> String {
        describe(self.kind(), self.text(self.span()))
    }

    /// True when the current token starts a declaration (or is the end of the file).
    fn at_decl_start(&self) -> bool {
        match self.kind() {
            TokenKind::Eof => true,
            TokenKind::Ident => {
                self.at_import()
                    || self.at_relax()
                    || self.at_experiment()
                    || self.at_encoding()
                    || self.at_template()
                    || self.at_complex()
            }
            // `table: ...` is a keyword misused as an argument name, not a declaration.
            TokenKind::Kw(_) if self.kind_at(1) == &TokenKind::Colon => false,
            TokenKind::Kw(Kw::Protocol) => true,
            TokenKind::Kw(Kw::Site) => self.kind_at(1) == &TokenKind::Eq,
            TokenKind::Kw(k) => k.starts_decl(),
            _ => false,
        }
    }

    /// True at `relax when`: the contextual start of a `relax` declaration.
    fn at_relax(&self) -> bool {
        self.kind() == &TokenKind::Ident
            && self.text(self.span()) == "relax"
            && self.kind_at(1) == &TokenKind::Ident
            && self.text(self.toks[(self.pos + 1).min(self.toks.len() - 1)].span) == "when"
    }

    /// True at `experiment {`: the contextual start of an `experiment` block.
    fn at_experiment(&self) -> bool {
        self.kind() == &TokenKind::Ident
            && self.text(self.span()) == "experiment"
            && self.kind_at(1) == &TokenKind::LBrace
    }

    /// True at `codebook NAME (` or `imaging NAME (`: the contextual start of an encoding
    /// declaration (`spec/encoding.md` 4, 5).
    fn at_encoding(&self) -> bool {
        self.kind() == &TokenKind::Ident
            && matches!(self.text(self.span()), "codebook" | "imaging")
            && self.kind_at(1) == &TokenKind::Ident
            && self.kind_at(2) == &TokenKind::LParen
    }

    /// True at `complex NAME (`: the contextual start of a complex declaration (`upl.md`
    /// section 23). As for `template`, the word stays an ordinary identifier elsewhere.
    fn at_complex(&self) -> bool {
        self.kind() == &TokenKind::Ident
            && self.text(self.span()) == "complex"
            && self.kind_at(1) == &TokenKind::Ident
            && self.kind_at(2) == &TokenKind::LParen
    }

    /// True at `template NAME (`: the contextual start of a template declaration
    /// (`upl.md` section 20). No other construct has two identifiers and a parenthesis in a
    /// row, so `template` stays an ordinary identifier everywhere else.
    fn at_template(&self) -> bool {
        self.kind() == &TokenKind::Ident
            && self.text(self.span()) == "template"
            && self.kind_at(1) == &TokenKind::Ident
            && self.kind_at(2) == &TokenKind::LParen
    }

    /// `"template" IDENT "(" Params ")" "=" Expr`.
    fn template(&mut self) -> PResult<Template> {
        self.bump();
        let name = self.ident("a name for the template")?;
        let open = self.expect(&TokenKind::LParen, "`(` and the parameters")?;
        let params = self.delimited(open, &TokenKind::RParen, ")", Self::param, |_, _| ())?;
        self.expect_eq()?;
        let body = self.expr()?;
        Ok(Template {
            name,
            params,
            body,
            scope: TemplateScope::default(),
        })
    }

    /// True at the first word of a line of an `experiment` block.
    fn at_experiment_item(&self) -> bool {
        self.kind() == &TokenKind::Ident
            && matches!(
                self.text(self.span()),
                "target" | "salt_model" | "hybridize" | "wash" | "image" | "amplify"
            )
    }

    /// `"experiment" "{" { ExperimentItem } "}"`.
    fn experiment(&mut self) -> PResult<Experiment> {
        self.bump();
        let open = self.expect(&TokenKind::LBrace, "`{` after `experiment`")?;
        let mut items = Vec::new();
        let dangling = loop {
            if self.at(&TokenKind::RBrace) {
                let dangling = self.take_comments();
                self.bump();
                break dangling;
            } else if self.at_decl_start() && !self.at_experiment_item() {
                self.unclosed_brace(
                    open,
                    "`target`, `salt_model`, `hybridize ... at ...`, `wash at ...`, `image ... with ...` or `amplify ...`",
                );
                return Err(());
            } else {
                match self.experiment_item() {
                    Ok(i) => items.push(i),
                    Err(()) => {
                        if !self.at_experiment_item() {
                            self.bump();
                        }
                        self.skip_in_block(Self::at_experiment_item);
                    }
                }
            }
        };
        Ok(Experiment { items, dangling })
    }

    /// `"target" IDENT | "hybridize" IDENT { "," IDENT } "at" IDENT | "wash" "at" IDENT`.
    fn experiment_item(&mut self) -> PResult<ExperimentItem> {
        let item = self.begin();
        if !self.at_experiment_item() {
            self.expected("`target`, `salt_model`, `hybridize`, `wash`, `image`, `amplify` or `}`");
            return Err(());
        }
        let word = self.text(self.span()).to_string();
        self.bump();
        let conditions = "the name of a `conditions` declaration";
        let kind = match word.as_str() {
            "salt_model" => ExperimentItemKind::SaltModel(self.ident("`auto` or `santalucia`")?),
            "target" => ExperimentItemKind::Target(self.ident("`rna`, `dna` or `cdna`")?),
            "hybridize" => {
                let mut subjects = vec![self.ident("the name of an oligo or part, or `probes`")?];
                while self.eat(&TokenKind::Comma).is_some() {
                    subjects.push(self.ident("the name of an oligo or part")?);
                }
                self.word(
                    "at",
                    "`at` and the conditions of the hybridisation (several oligos are \
                     separated by `,`)",
                )?;
                ExperimentItemKind::Hybridize {
                    subjects,
                    at: self.ident(conditions)?,
                }
            }
            "image" => {
                let subject = self.ident("the name of a codebook or an amplifier table")?;
                if self.eat(&TokenKind::Kw(Kw::With)).is_none() {
                    self.expected("`with` and the name of an `imaging` declaration");
                    return Err(());
                }
                ExperimentItemKind::Image {
                    subject,
                    with: self.ident("the name of an `imaging` declaration")?,
                }
            }
            "amplify" => ExperimentItemKind::Amplify(self.ident("the name of an amplifier table")?),
            _ => {
                self.word("at", "`at` and the conditions of the wash")?;
                ExperimentItemKind::Wash {
                    at: self.ident(conditions)?,
                }
            }
        };
        let (trivia, span) = self.finish(item, true);
        Ok(ExperimentItem { span, trivia, kind })
    }

    /// Consumes the contextual word `word`, or reports what was expected.
    fn word(&mut self, word: &str, what: &str) -> PResult<Span> {
        if self.kind() == &TokenKind::Ident && self.text(self.span()) == word {
            Ok(self.bump())
        } else {
            self.expected(what);
            Err(())
        }
    }

    fn relax(&mut self) -> PResult<Relax> {
        self.bump();
        self.bump();
        self.word("count", "`count` after `relax when`")?;
        self.expect(&TokenKind::Lt, "`<` after `relax when count`")?;
        let threshold = self.expr()?;
        let open = self.expect(&TokenKind::LBrace, "`{` after the threshold of `relax`")?;
        let mut levels = Vec::new();
        let dangling = loop {
            if self.at(&TokenKind::RBrace) {
                let dangling = self.take_comments();
                self.bump();
                break dangling;
            } else if self.at_decl_start() {
                self.unclosed_brace(open, "`level { ... }`");
                return Err(());
            } else {
                match self.level() {
                    Ok(l) => levels.push(l),
                    Err(()) => self.skip_in_block(|_| false),
                }
            }
        };
        Ok(Relax {
            threshold,
            levels,
            dangling,
        })
    }

    fn level(&mut self) -> PResult<Level> {
        let item = self.begin();
        self.word("level", "`level { ... }`")?;
        let open = self.expect(&TokenKind::LBrace, "`{` after `level`")?;
        let mut items = Vec::new();
        let dangling = loop {
            if self.at(&TokenKind::RBrace) {
                let dangling = self.take_comments();
                self.bump();
                break dangling;
            } else if self.at_kw(Kw::Require) {
                match self.level_item() {
                    Ok(i) => items.push(i),
                    Err(()) => self.skip_in_block(|p| p.at_kw(Kw::Require)),
                }
            } else if self.at_decl_start() {
                self.unclosed_brace(open, "`require ...` or a select step");
                return Err(());
            } else {
                match self.level_item() {
                    Ok(i) => items.push(i),
                    Err(()) => self.skip_in_block(|p| p.at_kw(Kw::Require)),
                }
            }
        };
        let (trivia, span) = self.finish(item, true);
        Ok(Level {
            span,
            trivia,
            items,
            dangling,
        })
    }

    fn level_item(&mut self) -> PResult<LevelItem> {
        let item = self.begin();
        let kind = if self.at_kw(Kw::Require) {
            self.bump();
            LevelItemKind::Require(self.cond()?)
        } else {
            LevelItemKind::Step(
                self.call("`require ...` or a select step such as `spacing(1 nt)`")?,
            )
        };
        let from = self.froms()?;
        let (trivia, span) = self.finish(item, true);
        Ok(LevelItem {
            span,
            trivia,
            kind,
            from,
        })
    }

    // ---- diagnostics -------------------------------------------------------------------------

    fn error(&mut self, code: &'static str, span: Span, message: impl Into<String>) {
        self.diags.push(Diagnostic::error(code, span, message));
    }

    /// `expected X, found Y` at the current token.
    fn expected(&mut self, what: &str) {
        let message = format!("expected {what}, found {}", self.found());
        self.error(codes::EXPECTED_TOKEN, self.span(), message);
    }

    fn expect(&mut self, kind: &TokenKind, what: &str) -> PResult<Span> {
        match self.eat(kind) {
            Some(span) => Ok(span),
            None => {
                self.expected(what);
                Err(())
            }
        }
    }

    /// Expects `=`; the diagnostic carries the fix of inserting it.
    fn expect_eq(&mut self) -> PResult<Span> {
        if let Some(span) = self.eat(&TokenKind::Eq) {
            return Ok(span);
        }
        let message = format!("expected `=`, found {}", self.found());
        let at = Span::at(self.span().start);
        self.diags.push(
            Diagnostic::error(codes::EXPECTED_TOKEN, self.span(), message).with_fix(at, "= "),
        );
        Err(())
    }

    fn keyword_as_name(&mut self, kw: Kw, what: &str) {
        let message = format!(
            "expected {what}, found keyword `{}`; keywords cannot be used as names",
            kw.as_str()
        );
        self.error(codes::KEYWORD_AS_NAME, self.span(), message);
    }

    /// The error for a list that does not continue with `,` or its closing delimiter.
    fn unclosed(&mut self, open: Span, close: &str) {
        let opener = self.text(open).to_string();
        let closer = matches!(
            self.kind(),
            TokenKind::RParen | TokenKind::RBracket | TokenKind::RBrace
        );
        if self.at_decl_start() || closer {
            let message = format!(
                "unclosed `{opener}`: expected `{close}`, found {}",
                self.found()
            );
            let d = Diagnostic::error(codes::UNCLOSED_DELIMITER, self.span(), message)
                .with_label(open, format!("the `{opener}` opened here is not closed"));
            self.diags.push(d);
        } else {
            self.expected(&format!("`,` or `{close}`"));
        }
    }

    /// Counts one more link of an operator chain.
    fn link(&mut self, links: &mut u32) -> PResult<()> {
        *links += 1;
        if *links > MAX_CHAIN {
            let message = format!("more than {MAX_CHAIN} operands or suffixes in one expression");
            self.error(codes::NESTING_TOO_DEEP, self.span(), message);
            return Err(());
        }
        Ok(())
    }

    fn enter(&mut self) -> PResult<()> {
        self.depth += 1;
        if self.depth > MAX_DEPTH {
            let message = format!("nesting deeper than {MAX_DEPTH} levels");
            self.error(codes::NESTING_TOO_DEEP, self.span(), message);
            return Err(());
        }
        Ok(())
    }

    // ---- comments ----------------------------------------------------------------------------

    /// Takes the comments in front of the current token.
    fn take_comments(&mut self) -> Vec<Comment> {
        let token = &mut self.toks[self.pos];
        token.first_comment_trails = false;
        std::mem::take(&mut token.comments)
    }

    /// Takes the comment that follows the previous token on its line, if there is one.
    fn take_trailing(&mut self) -> Option<Comment> {
        let token = &mut self.toks[self.pos];
        if token.first_comment_trails && !token.comments.is_empty() {
            token.first_comment_trails = false;
            Some(token.comments.remove(0))
        } else {
            None
        }
    }

    fn begin(&mut self) -> ItemStart {
        let token = &self.toks[self.pos];
        let blank_before = token
            .comments
            .first()
            .map_or(token.blank_before, |c| c.blank_before);
        let start = token.span.start;
        let leading = self.take_comments();
        ItemStart {
            start,
            blank_before,
            leading,
            mark: self.strays.len(),
        }
    }

    /// Ends an item: hoists the comments met inside it to its leading comments.
    fn finish(&mut self, item: ItemStart, trailing: bool) -> (Trivia, Span) {
        let mut leading = item.leading;
        let mark = item.mark.min(self.strays.len());
        for mut comment in self.strays.split_off(mark) {
            if let Some(last) = leading.last_mut() {
                last.blank_after = false;
            }
            comment.blank_before = false;
            comment.blank_after = false;
            leading.push(comment);
        }
        let span = Span::new(item.start, self.prev_end().max(item.start));
        let trailing = if trailing { self.take_trailing() } else { None };
        (Trivia { leading, trailing }, span)
    }

    // ---- small pieces ------------------------------------------------------------------------

    fn ident(&mut self, what: &str) -> PResult<Ident> {
        match self.kind() {
            TokenKind::Ident => {
                let span = self.bump();
                Ok(Ident {
                    span,
                    name: self.text(span).to_string(),
                })
            }
            TokenKind::Kw(kw) => {
                let kw = *kw;
                self.keyword_as_name(kw, what);
                Err(())
            }
            _ => {
                self.expected(what);
                Err(())
            }
        }
    }

    fn string(&mut self, what: &str) -> PResult<StrLit> {
        if let TokenKind::Str(value) = self.kind() {
            let value = value.clone();
            let span = self.bump();
            Ok(StrLit { span, value })
        } else {
            self.expected(what);
            Err(())
        }
    }

    fn name(&mut self, what: &str) -> PResult<Name> {
        match self.kind() {
            TokenKind::Ident => Ok(Name::Ident(self.ident(what)?)),
            TokenKind::Str(_) => Ok(Name::Str(self.string(what)?)),
            TokenKind::Kw(kw) => {
                let kw = *kw;
                self.keyword_as_name(kw, what);
                Err(())
            }
            _ => {
                let message = format!(
                    "expected {what} (an identifier or a string), found {}",
                    self.found()
                );
                self.error(codes::EXPECTED_NAME, self.span(), message);
                Err(())
            }
        }
    }

    fn froms(&mut self) -> PResult<Vec<From>> {
        let mut out = Vec::new();
        while let Some(kw) = self.eat(&TokenKind::Kw(Kw::From)) {
            let source = self.string("a string after `from`")?;
            out.push(From {
                span: kw.to(source.span),
                source,
            });
        }
        Ok(out)
    }

    fn number(&mut self) -> Number {
        let float = self.kind() == &TokenKind::Float;
        let span = self.bump();
        Number {
            span,
            text: self.text(span).to_string(),
            float,
        }
    }

    fn quantity(&mut self) -> Option<Quantity> {
        let TokenKind::Quantity {
            number_end,
            float,
            unit,
        } = *self.kind()
        else {
            return None;
        };
        let span = self.bump();
        let number_span = Span::new(span.start, number_end);
        let number = Number {
            span: number_span,
            text: self.text(number_span).to_string(),
            float,
        };
        Some(Quantity { span, number, unit })
    }

    /// Parses `item { "," item } close` after the opening delimiter at `open`.
    fn delimited<T>(
        &mut self,
        open: Span,
        close: &TokenKind,
        close_text: &str,
        item: fn(&mut Self) -> PResult<T>,
        after: fn(&mut Self, &mut T),
    ) -> PResult<Vec<T>> {
        let mut items = Vec::new();
        if self.eat(close).is_some() {
            return Ok(items);
        }
        loop {
            if self.at_decl_start() {
                self.unclosed(open, close_text);
                return Err(());
            }
            let mut it = item(self)?;
            after(self, &mut it);
            if let Some(comma) = self.eat(&TokenKind::Comma) {
                after(self, &mut it);
                items.push(it);
                if self.at(close) {
                    let d = Diagnostic::error(
                        codes::TRAILING_COMMA,
                        comma,
                        format!("trailing comma before `{close_text}`"),
                    )
                    .with_fix(comma, "");
                    self.diags.push(d);
                    self.bump();
                    return Ok(items);
                }
                continue;
            }
            items.push(it);
            if self.eat(close).is_some() {
                return Ok(items);
            }
            self.unclosed(open, close_text);
            return Err(());
        }
    }

    // ---- file and declarations ---------------------------------------------------------------

    fn file(&mut self) -> File {
        let mut protocol = None;
        if self.at_kw(Kw::Protocol) && self.kind_at(1) == &TokenKind::Colon {
            // `protocol: NAME`: reported, and read as `protocol NAME`.
            self.yaml_line(&mut Vec::new());
        }
        if self.at_kw(Kw::Protocol) || self.at_library() {
            match self.protocol() {
                Ok(p) => protocol = Some(p),
                Err(()) => self.sync(),
            }
        } else {
            let message = format!(
                "a file must start with `protocol NAME`, found {}",
                self.found()
            );
            // A YAML line is reported by the loop below; at `name: x` (or another key of a
            // YAML protocol) that diagnostic names the header, and this one would repeat it.
            if !self.at_yaml_key() {
                self.error(codes::MISSING_PROTOCOL, self.span(), message);
            }
            if !self.at_yaml_line() {
                self.sync();
            }
        }
        let mut decls = Vec::new();
        loop {
            match self.kind() {
                TokenKind::Eof => break,
                _ if self.at_yaml_line() => self.yaml_line(&mut decls),
                TokenKind::Kw(Kw::Protocol) => {
                    let span = self.span();
                    self.error(
                        codes::DUPLICATE_PROTOCOL,
                        span,
                        "`protocol` must be the first declaration and appear once",
                    );
                    self.bump();
                    self.sync();
                }
                _ if self.at_import_word() => match self.import_decl() {
                    Ok(d) => decls.push(d),
                    Err(()) => self.sync(),
                },
                _ if self.at_decl_start() => match self.decl() {
                    Ok(d) => decls.push(d),
                    Err(()) => self.sync(),
                },
                _ => {
                    // `/` and `*` are operators of a `measure` expression only; alone
                    // they are most likely a comment of another language.
                    let hint = match self.kind() {
                        TokenKind::Slash | TokenKind::Star => "; comments start with `//`",
                        _ => "",
                    };
                    let message = format!("expected a declaration, found {}{hint}", self.found());
                    self.error(codes::EXPECTED_DECLARATION, self.span(), message);
                    self.bump();
                    self.sync();
                }
            }
        }
        let dangling = self.take_comments();
        File {
            span: Span::new(0, self.src.len()),
            protocol,
            decls,
            dangling,
        }
    }

    /// Skips to the next token that starts a declaration.
    fn sync(&mut self) {
        while !self.at_decl_start() {
            self.bump();
        }
        self.strays.clear();
        self.depth = 0;
    }

    fn protocol(&mut self) -> PResult<Protocol> {
        let item = self.begin();
        let library = !self.at_kw(Kw::Protocol);
        self.bump();
        let name = self.ident(if library {
            "a library name"
        } else {
            "a protocol name"
        })?;
        let description = match self.kind() {
            // `"key": ...` on the next line is a quoted key (`E0044`), not the description.
            TokenKind::Str(_) if self.kind_at(1) != &TokenKind::Colon => {
                Some(self.string("a description")?)
            }
            _ => None,
        };
        let (trivia, span) = self.finish(item, true);
        Ok(Protocol {
            span,
            trivia,
            name,
            description,
            library,
        })
    }

    fn decl(&mut self) -> PResult<Decl> {
        let item = self.begin();
        let blank_before = item.blank_before;
        if self.at_experiment() {
            let kind = DeclKind::Experiment(self.experiment()?);
            let (trivia, span) = self.finish(item, true);
            return Ok(Decl {
                span,
                trivia,
                blank_before,
                kind,
            });
        }
        if self.at_encoding() {
            let codebook = self.text(self.span()) == "codebook";
            self.bump();
            let kind = if codebook {
                DeclKind::Codebook(self.record("a name for the codebook")?)
            } else {
                DeclKind::Imaging(self.record("a name for the imaging plan")?)
            };
            let (trivia, span) = self.finish(item, true);
            return Ok(Decl {
                span,
                trivia,
                blank_before,
                kind,
            });
        }
        if self.at_complex() {
            self.bump();
            let kind = DeclKind::Complex(self.record("a name for the complex")?);
            let (trivia, span) = self.finish(item, true);
            return Ok(Decl {
                span,
                trivia,
                blank_before,
                kind,
            });
        }
        if self.at_template() {
            let kind = DeclKind::Template(self.template()?);
            let (trivia, span) = self.finish(item, true);
            return Ok(Decl {
                span,
                trivia,
                blank_before,
                kind,
            });
        }
        if self.at_relax() {
            let kind = DeclKind::Relax(self.relax()?);
            let (trivia, span) = self.finish(item, true);
            return Ok(Decl {
                span,
                trivia,
                blank_before,
                kind,
            });
        }
        let TokenKind::Kw(kw) = *self.kind() else {
            return Err(());
        };
        self.bump();
        let kind = match kw {
            Kw::Extern => DeclKind::Extern(self.extern_block()?),
            Kw::Reference => {
                let name = self.name("a reference name")?;
                let args = if self.at(&TokenKind::LParen) {
                    Some(self.args()?)
                } else {
                    None
                };
                DeclKind::Reference(Reference {
                    name,
                    args,
                    from: self.froms()?,
                })
            }
            Kw::Targets => DeclKind::Targets(self.targets()?),
            Kw::Table => DeclKind::Table(self.table()?),
            Kw::Conditions => DeclKind::Conditions(self.record("a name for the conditions")?),
            Kw::Sample => DeclKind::Sample(self.record("a name for the sample")?),
            Kw::Modify => DeclKind::Modify(self.record("the name of an oligo")?),
            Kw::Site => {
                self.expect_eq()?;
                let call = self.call("a call such as `windows(...)`")?;
                DeclKind::Site(Site {
                    call,
                    from: self.froms()?,
                })
            }
            Kw::Part | Kw::Oligo => {
                let name = self.ident("a name")?;
                let per = if kw == Kw::Oligo {
                    self.per_clause()?
                } else {
                    None
                };
                self.expect_eq()?;
                let expr = self.expr()?;
                let accept = self.accept_clause()?;
                let def = SeqDef {
                    name,
                    per,
                    expr,
                    accept,
                    from: self.froms()?,
                };
                if kw == Kw::Part {
                    DeclKind::Part(def)
                } else {
                    DeclKind::Oligo(def)
                }
            }
            Kw::Measure => {
                let name = self.ident("a name for the measurement")?;
                self.expect_eq()?;
                if !self.at_expr_start() {
                    self.expected(
                        "a call of a measurement function or an expression over measurements",
                    );
                    return Err(());
                }
                self.arith = true;
                let body = self.expr();
                self.arith = false;
                DeclKind::Measure(Measure {
                    name,
                    body: body?,
                    from: self.froms()?,
                })
            }
            Kw::Require => {
                let cond = self.cond()?;
                DeclKind::Require(Require {
                    cond,
                    from: self.froms()?,
                })
            }
            Kw::Select => DeclKind::Select(self.select()?),
            Kw::Emit => {
                let mut names = vec![self.ident("the name of an oligo")?];
                while self.eat(&TokenKind::Comma).is_some() {
                    names.push(self.ident("the name of an oligo")?);
                }
                DeclKind::Emit(Emit { names })
            }
            Kw::Summary => DeclKind::Summary(Summary { args: self.args()? }),
            _ => return Err(()),
        };
        let (trivia, span) = self.finish(item, true);
        Ok(Decl {
            span,
            trivia,
            blank_before,
            kind,
        })
    }

    fn record(&mut self, what: &str) -> PResult<Record> {
        let name = self.ident(what)?;
        let args = self.args()?;
        Ok(Record {
            name,
            args,
            from: self.froms()?,
        })
    }

    /// Skips inside a `{ }` block until `}`, a declaration start or a token accepted by `stop`.
    fn skip_in_block(&mut self, stop: fn(&Self) -> bool) {
        self.depth = 0;
        while !self.at_decl_start() && !self.at(&TokenKind::RBrace) && !stop(self) {
            self.bump();
        }
    }

    fn at_target(&self) -> bool {
        matches!(
            self.kind(),
            TokenKind::Kw(Kw::Gene | Kw::Region | Kw::Sequence)
        ) || self.at_transcript_target()
    }

    /// `per design | per target | per row of TABLE | per element of TABLE.COLUMN` after
    /// the name of an `oligo` (`upl.md` 21). `per`, `design`, `target`, `row`, `element`
    /// and `of` are words only here: before this clause nothing but `=` could follow the
    /// name.
    fn per_clause(&mut self) -> PResult<Option<Per>> {
        if !(self.kind() == &TokenKind::Ident && self.text(self.span()) == "per") {
            return Ok(None);
        }
        let start = self.bump().start;
        let word = match self.kind() {
            TokenKind::Ident => self.text(self.span()).to_string(),
            _ => String::new(),
        };
        let level = match word.as_str() {
            "design" => {
                self.bump();
                PerLevel::Design
            }
            "target" => {
                self.bump();
                PerLevel::Target
            }
            "row" => {
                self.bump();
                if self.kind() == &TokenKind::Ident && self.text(self.span()) == "of" {
                    self.bump();
                } else {
                    self.expected("`of TABLE` after `per row`");
                    return Err(());
                }
                PerLevel::Row(self.ident("the name of a table")?)
            }
            "element" => {
                self.bump();
                if self.kind() == &TokenKind::Ident && self.text(self.span()) == "of" {
                    self.bump();
                } else {
                    self.expected("`of TABLE.COLUMN` after `per element`");
                    return Err(());
                }
                let table = self.ident("the name of a table")?;
                self.expect(
                    &TokenKind::Dot,
                    "`.COLUMN` after the table of `per element of`",
                )?;
                let column = self.ident("the name of a column")?;
                PerLevel::Element { table, column }
            }
            _ => {
                self.expected(
                    "`design`, `target`, `row of TABLE` or `element of TABLE.COLUMN` after `per`",
                );
                return Err(());
            }
        };
        Ok(Some(Per {
            span: Span::new(start, self.prev_end()),
            level,
        }))
    }

    /// `accept reference_hits "reason"` where an `oligo`, a `part` or a `table` ends
    /// (`upl.md` 21.8, parsing note 13). `accept` and `reference_hits` are words only here:
    /// an identifier in this place started no declaration before, so it was an error.
    fn accept_clause(&mut self) -> PResult<Option<Accept>> {
        if !(self.kind() == &TokenKind::Ident && self.text(self.span()) == "accept") {
            return Ok(None);
        }
        let start = self.bump().start;
        self.word(
            "reference_hits",
            "`reference_hits \"reason\"` after `accept` (the one thing a declaration can accept)",
        )?;
        let reason = self.string("a string with the reason after `accept reference_hits`")?;
        Ok(Some(Accept {
            span: Span::new(start, reason.span.end),
            reason,
        }))
    }

    /// `transcript` where a target starts: a contextual word (`upl.md` 2, note 11). Nothing
    /// else in a `targets` block starts with an identifier.
    fn at_transcript_target(&self) -> bool {
        self.kind() == &TokenKind::Ident && self.text(self.span()) == "transcript"
    }

    fn at_row(&self) -> bool {
        matches!(self.kind(), TokenKind::Ident | TokenKind::Str(_))
            && self.kind_at(1) == &TokenKind::Eq
    }

    /// Reports `{` without `}` at the current token.
    fn unclosed_brace(&mut self, open: Span, entry: &str) {
        let message = format!(
            "unclosed `{{`: expected {entry} or `}}`, found {}",
            self.found()
        );
        let d = Diagnostic::error(codes::UNCLOSED_DELIMITER, self.span(), message)
            .with_label(open, "the `{` opened here is not closed");
        self.diags.push(d);
    }

    fn targets(&mut self) -> PResult<Targets> {
        let open = self.expect(&TokenKind::LBrace, "`{` after `targets`")?;
        let mut targets = Vec::new();
        let mut failed = false;
        let dangling = loop {
            if self.at(&TokenKind::RBrace) {
                let dangling = self.take_comments();
                let close = self.bump();
                if targets.is_empty() && !failed {
                    self.error(
                        codes::EMPTY_BLOCK,
                        open.to(close),
                        "`targets` needs at least one target (`gene`, `transcript`, `region` or `sequence`)",
                    );
                }
                break dangling;
            } else if self.at_target() {
                match self.target() {
                    Ok(t) => targets.push(t),
                    Err(()) => {
                        failed = true;
                        self.skip_in_block(Self::at_target);
                    }
                }
            } else if self.yaml_target_item() {
                // `- NAME`: reported, and now read as `gene NAME`.
            } else if self.at_decl_start() {
                self.unclosed_brace(open, "a target");
                return Err(());
            } else {
                failed = true;
                self.expected("`gene`, `transcript`, `region`, `sequence` or `}`");
                self.bump();
                self.skip_in_block(Self::at_target);
            }
        };
        Ok(Targets { targets, dangling })
    }

    fn target(&mut self) -> PResult<Target> {
        let item = self.begin();
        let kw = self.kind().clone();
        self.bump();
        let kind = match kw {
            TokenKind::Ident => {
                let name = self.name("a name for the transcript target")?;
                self.expect_eq()?;
                let id = self.string("a transcript id string such as \"ENST00000356142\"")?;
                if self.kind() == &TokenKind::Ident && self.text(self.span()) == "of" {
                    self.bump();
                } else {
                    self.expected(
                        "`of GENE` after the transcript id (the gene the transcript belongs to)",
                    );
                    return Err(());
                }
                TargetKind::Transcript {
                    name,
                    id,
                    gene: self.name("a gene name")?,
                }
            }
            TokenKind::Kw(Kw::Gene) => TargetKind::Gene(self.name("a gene name")?),
            TokenKind::Kw(Kw::Region) => {
                TargetKind::Region(self.string("a region string such as \"chr1:1000-2000\"")?)
            }
            _ => {
                let name = self.name("a name for the sequence")?;
                self.expect_eq()?;
                TargetKind::Sequence {
                    name,
                    value: self.string("a sequence string")?,
                }
            }
        };
        let mut bindings = Vec::new();
        while let Some(with) = self.eat(&TokenKind::Kw(Kw::With)) {
            let table = self.ident("a table name")?;
            let row = self.name("a row name")?;
            bindings.push(Binding {
                span: with.to(row.span()),
                table,
                row,
            });
        }
        // `not encoded` (`encoded` is a contextual word).
        let mut not_encoded = None;
        if self.at_kw(Kw::Not)
            && self.kind_at(1) == &TokenKind::Ident
            && self.text(self.toks[(self.pos + 1).min(self.toks.len() - 1)].span) == "encoded"
        {
            let start = self.bump();
            let end = self.bump();
            not_encoded = Some(start.to(end));
        }
        let from = self.froms()?;
        let (trivia, span) = self.finish(item, true);
        Ok(Target {
            span,
            trivia,
            kind,
            bindings,
            not_encoded,
            from,
        })
    }

    fn table(&mut self) -> PResult<Table> {
        let name = self.ident("a table name")?;
        if self.eat(&TokenKind::Eq).is_some() {
            self.word("orthogonal", "`orthogonal`")?;
            let args = self.args()?;
            self.word("as", "`as readout` or `as seq`")?;
            let orthogonal_seq =
                self.kind() == &TokenKind::Ident && self.text(self.span()) == "seq";
            if orthogonal_seq {
                self.bump();
            } else {
                self.word("readout", "`readout` or `seq`")?;
            }
            let accept = self.accept_clause()?;
            return Ok(Table {
                name,
                orthogonal: Some(args),
                orthogonal_seq,
                columns: vec![],
                rows: vec![],
                shared: false,
                dangling: vec![],
                accept,
                from: self.froms()?,
            });
        }
        let open = self.expect(&TokenKind::LParen, "`(` and the column list")?;
        let columns = self.delimited(open, &TokenKind::RParen, ")", Self::column, |_, _| ())?;
        if columns.is_empty() {
            let span = open.to(Span::at(self.prev_end()));
            self.error(
                codes::EMPTY_BLOCK,
                span,
                "a table needs at least one column",
            );
        }
        // `shared` is a contextual word: it marks the table only between `)` and `{`.
        let shared = matches!(self.kind(), TokenKind::Ident)
            && self.text(self.span()) == "shared"
            && self.kind_at(1) == &TokenKind::LBrace;
        if shared {
            self.bump();
        }
        let open = self.expect(&TokenKind::LBrace, "`{` and the table rows")?;
        let mut rows = Vec::new();
        let mut failed = false;
        let dangling = loop {
            if self.at(&TokenKind::RBrace) {
                let dangling = self.take_comments();
                let close = self.bump();
                if rows.is_empty() && !failed {
                    self.error(
                        codes::EMPTY_BLOCK,
                        open.to(close),
                        "a table needs at least one row (`NAME = [cells]`)",
                    );
                }
                break dangling;
            } else if self.at_decl_start() {
                self.unclosed_brace(open, "a row");
                return Err(());
            } else {
                match self.row() {
                    Ok(r) => rows.push(r),
                    Err(()) => {
                        failed = true;
                        self.skip_in_block(Self::at_row);
                    }
                }
            }
        };
        let accept = self.accept_clause()?;
        Ok(Table {
            orthogonal: None,
            orthogonal_seq: false,
            name,
            columns,
            shared,
            rows,
            dangling,
            accept,
            from: self.froms()?,
        })
    }

    fn column(&mut self) -> PResult<Column> {
        let name = self.ident("a column name")?;
        self.expect(&TokenKind::Colon, "`:` and the column type")?;
        let ty_span = self.span();
        let base = match (self.kind(), self.text(ty_span)) {
            (TokenKind::Ident, "seq") => Some(BaseType::Seq),
            (TokenKind::Ident, "int") => Some(BaseType::Int),
            (TokenKind::Ident, "float") => Some(BaseType::Float),
            (TokenKind::Ident, "text") => Some(BaseType::Text),
            (TokenKind::KcalPerMol, _) => Some(BaseType::Quantity(Unit::KcalPerMol)),
            (TokenKind::Ident, word) => Unit::ALL
                .into_iter()
                .find(|u| u.as_str() == word)
                .map(BaseType::Quantity)
                .or_else(|| {
                    Component::ALL
                        .into_iter()
                        .find(|c| c.as_str() == word)
                        .map(BaseType::Component)
                }),
            _ => None,
        };
        let Some(base) = base else {
            let message = format!(
                "expected a column type (`seq`, `int`, `float`, `text`, a unit such as `nt` or `C`, or a component type such as `readout`), found {}",
                self.found()
            );
            self.error(codes::BAD_COLUMN_TYPE, ty_span, message);
            return Err(());
        };
        self.bump();
        let mut count = None;
        let mut open = false;
        if self.eat(&TokenKind::LBracket).is_some() {
            // `nt[]`: any number of elements per row (`upl.md` 22.6).
            if self.eat(&TokenKind::RBracket).is_some() {
                open = true;
            } else {
                if self.kind() != &TokenKind::Int {
                    self.expected("an element count such as `4`, or `]` for a list of any length");
                    return Err(());
                }
                count = Some(self.number());
                self.expect(&TokenKind::RBracket, "`]`")?;
            }
        }
        let ty = ColumnType {
            span: Span::new(ty_span.start, self.prev_end()),
            base,
            count,
            open,
        };
        Ok(Column {
            span: name.span.to(ty.span),
            name,
            ty,
        })
    }

    fn row(&mut self) -> PResult<Row> {
        let item = self.begin();
        let name = self.name("a row name")?;
        self.expect_eq()?;
        let open = self.expect(&TokenKind::LBracket, "`[` and the cells of the row")?;
        let cells = self.cells(open, false)?;
        let from = self.froms()?;
        let (trivia, span) = self.finish(item, true);
        Ok(Row {
            span,
            trivia,
            name,
            cells,
            from,
        })
    }

    /// The cells of a row (`list: false`) or of a list cell. A list cell may be empty: the
    /// cell of a column `T[]` for a row that has no element (`upl.md` 22.6).
    fn cells(&mut self, open: Span, list: bool) -> PResult<Vec<Cell>> {
        let cells = self.delimited(open, &TokenKind::RBracket, "]", Self::cell, |_, _| ())?;
        if cells.is_empty() && !list {
            let span = open.to(Span::at(self.prev_end()));
            self.error(codes::BAD_CELL, span, "a row needs at least one cell");
        }
        Ok(cells)
    }

    fn cell(&mut self) -> PResult<Cell> {
        let start = self.span();
        let kind = match self.kind() {
            TokenKind::Str(value) => {
                let value = value.clone();
                self.bump();
                CellKind::Str(value)
            }
            TokenKind::Int | TokenKind::Float => CellKind::Number {
                negative: false,
                number: self.number(),
            },
            TokenKind::Minus if matches!(self.kind_at(1), TokenKind::Int | TokenKind::Float) => {
                self.bump();
                CellKind::Number {
                    negative: true,
                    number: self.number(),
                }
            }
            TokenKind::LBracket => {
                self.enter()?;
                let open = self.bump();
                let cells = self.cells(open, true)?;
                self.depth -= 1;
                CellKind::List(cells)
            }
            _ => {
                let message = format!(
                    "a table cell is a string, a number or a `[...]` list, found {}",
                    self.found()
                );
                self.error(codes::BAD_CELL, start, message);
                return Err(());
            }
        };
        Ok(Cell {
            span: Span::new(start.start, self.prev_end()),
            kind,
        })
    }

    // ---- extern blocks -----------------------------------------------------------------------
    //
    // `step`, `heavy` and `per_target` are ordinary identifiers that have a meaning only here.
    // `reference` is a keyword everywhere; inside an extern block it is the flag (a declaration
    // cannot stand inside the braces), except when a name follows that cannot continue the
    // block: then the closing brace is missing and `reference NAME` is the next declaration.

    /// True at the start of a signature: `measure NAME (` or `step NAME (`.
    fn at_sig(&self) -> bool {
        let head = match self.kind() {
            TokenKind::Kw(Kw::Measure) => true,
            TokenKind::Ident => self.text(self.span()) == "step",
            _ => false,
        };
        head && self.kind_at(1) == &TokenKind::Ident && self.kind_at(2) == &TokenKind::LParen
    }

    /// The flag at the current token, if it is one.
    fn at_flag(&self) -> Option<FlagKind> {
        match self.kind() {
            TokenKind::Ident => {
                FlagKind::lookup(self.text(self.span())).filter(|f| *f != FlagKind::Reference)
            }
            TokenKind::Kw(Kw::Reference) => {
                let next = &self.toks[(self.pos + 1).min(self.toks.len() - 1)];
                let declaration = match &next.kind {
                    TokenKind::Str(_) => true,
                    TokenKind::Ident => {
                        let word = self.text(next.span);
                        word != "step" && FlagKind::lookup(word).is_none()
                    }
                    _ => false,
                };
                (!declaration).then_some(FlagKind::Reference)
            }
            _ => None,
        }
    }

    fn extern_block(&mut self) -> PResult<Extern> {
        let name = self.ident("a plugin name")?;
        let open = self.expect(&TokenKind::LBrace, "`{` after the plugin name")?;
        let mut sigs = Vec::new();
        let dangling = loop {
            if self.at(&TokenKind::RBrace) {
                let dangling = self.take_comments();
                self.bump();
                break dangling;
            } else if self.at_sig() {
                match self.extern_sig() {
                    Ok(s) => sigs.push(s),
                    Err(()) => self.skip_in_block(Self::at_sig),
                }
            } else if self.at_decl_start() && !self.at_broken_sig() {
                self.unclosed_brace(open, "a `measure` or `step` signature");
                return Err(());
            } else {
                self.expected(
                    "a signature (`measure NAME(...) -> TYPE` or `step NAME(...)`) or `}`",
                );
                self.bump();
                self.skip_in_block(Self::at_sig);
            }
        };
        Ok(Extern {
            name,
            sigs,
            dangling,
        })
    }

    /// `measure` that is not followed by `NAME =`: a malformed signature rather than the next
    /// declaration.
    fn at_broken_sig(&self) -> bool {
        self.at_kw(Kw::Measure)
            && !(self.kind_at(1) == &TokenKind::Ident && self.kind_at(2) == &TokenKind::Eq)
    }

    fn extern_sig(&mut self) -> PResult<ExternSig> {
        let item = self.begin();
        let kind = if self.at_kw(Kw::Measure) {
            SigKind::Measure
        } else {
            SigKind::Step
        };
        self.bump();
        let name = self.ident("a function name")?;
        let open = self.expect(&TokenKind::LParen, "`(` and the parameters")?;
        let params = self.delimited(open, &TokenKind::RParen, ")", Self::param, |_, _| ())?;
        let mut ret = None;
        match kind {
            SigKind::Measure => {
                self.expect(
                    &TokenKind::Arrow,
                    "`->` and the result type (`int`, `float`, `bool` or a unit)",
                )?;
                let ty = self.ptype()?;
                if !matches!(
                    ty.kind,
                    PTypeKind::Int | PTypeKind::Float | PTypeKind::Bool | PTypeKind::Unit(_)
                ) {
                    let message = format!(
                        "a measurement returns `int`, `float`, `bool` or a unit, not `{}`",
                        ty.text()
                    );
                    self.error(codes::BAD_EXTERN_TYPE, ty.span, message);
                    return Err(());
                }
                ret = Some(ty);
            }
            SigKind::Step => {
                if self.at(&TokenKind::Arrow) {
                    self.error(
                        codes::EXPECTED_TOKEN,
                        self.span(),
                        "a `step` has no result type: it returns a subset of the candidates",
                    );
                    return Err(());
                }
            }
        }
        let mut flags = Vec::new();
        while let Some(flag) = self.at_flag() {
            flags.push(Flag {
                span: self.bump(),
                kind: flag,
            });
        }
        let (trivia, span) = self.finish(item, true);
        Ok(ExternSig {
            span,
            trivia,
            kind,
            name,
            params,
            ret,
            flags,
        })
    }

    fn param(&mut self) -> PResult<Param> {
        let name = self.ident("a parameter name")?;
        self.expect(&TokenKind::Colon, "`:` and the parameter type")?;
        let ty = self.ptype()?;
        let mut default = None;
        if self.eat(&TokenKind::Eq).is_some() {
            default = Some(self.unary()?);
        }
        Ok(Param {
            span: Span::new(name.span.start, self.prev_end()),
            name,
            ty,
            default,
        })
    }

    fn ptype(&mut self) -> PResult<PType> {
        let start = self.span();
        let word = self.text(start).to_string();
        let kind = match self.kind() {
            TokenKind::Kw(Kw::Conditions) => Some(PTypeKind::Conditions),
            TokenKind::Kw(Kw::Measure) => Some(PTypeKind::Measure),
            TokenKind::KcalPerMol => Some(PTypeKind::Unit(Unit::KcalPerMol)),
            TokenKind::Ident if self.kind_at(1) == &TokenKind::Pipe => {
                let mut words = vec![self.ident("a word")?];
                while self.eat(&TokenKind::Pipe).is_some() {
                    words.push(self.ident("a word after `|`")?);
                }
                return Ok(PType {
                    span: Span::new(start.start, self.prev_end()),
                    kind: PTypeKind::Words(words),
                });
            }
            TokenKind::Ident => match word.as_str() {
                "seq" => Some(PTypeKind::Seq),
                "int" => Some(PTypeKind::Int),
                "float" => Some(PTypeKind::Float),
                "bool" => Some(PTypeKind::Bool),
                unit => Unit::ALL
                    .into_iter()
                    .find(|u| u.as_str() == unit)
                    .map(PTypeKind::Unit),
            },
            _ => None,
        };
        let Some(kind) = kind else {
            let message = format!(
                "expected a type (`seq`, `int`, `float`, `bool`, `conditions`, `measure`, a unit such as `nt`, or words `a | b`), found {}",
                self.found()
            );
            self.error(codes::BAD_EXTERN_TYPE, start, message);
            return Err(());
        };
        self.bump();
        Ok(PType { span: start, kind })
    }

    fn select(&mut self) -> PResult<Select> {
        let open = self.expect(&TokenKind::LBrace, "`{` after `select`")?;
        let mut steps = Vec::new();
        let dangling = loop {
            if self.at(&TokenKind::RBrace) {
                let dangling = self.take_comments();
                self.bump();
                break dangling;
            } else if self.at_decl_start() {
                self.unclosed_brace(open, "a select step");
                return Err(());
            } else if self.yaml_switch() {
                // `step: true`: reported and skipped.
            } else {
                match self.step() {
                    Ok(s) => steps.push(s),
                    Err(()) => self.skip_in_block(|_| false),
                }
            }
        };
        Ok(Select { steps, dangling })
    }

    fn step(&mut self) -> PResult<Step> {
        let item = self.begin();
        let call = self.call("a select step such as `spacing(0 nt)`")?;
        let from = self.froms()?;
        let (trivia, span) = self.finish(item, true);
        Ok(Step {
            span,
            trivia,
            call,
            from,
        })
    }

    // ---- calls, arguments, values ------------------------------------------------------------

    /// True at `IDENT "." IDENT "("`: a call in a plugin namespace.
    fn at_plugin_call(&self) -> bool {
        self.kind() == &TokenKind::Ident
            && self.kind_at(1) == &TokenKind::Dot
            && self.kind_at(2) == &TokenKind::Ident
            && self.kind_at(3) == &TokenKind::LParen
    }

    fn call(&mut self, what: &str) -> PResult<Call> {
        let mut plugin = None;
        if self.at_plugin_call() {
            plugin = Some(self.ident(what)?);
            self.bump();
        }
        let name = self.ident(what)?;
        if !self.at(&TokenKind::LParen) {
            self.expected(&format!("`(` after `{}`", name.name));
            return Err(());
        }
        let args = self.args()?;
        let start = plugin.as_ref().map_or(name.span, |p| p.span);
        Ok(Call {
            span: start.to(args.span),
            plugin,
            name,
            args,
        })
    }

    fn args(&mut self) -> PResult<Args> {
        let open = self.expect(&TokenKind::LParen, "`(`")?;
        // `count (` inside an argument list is a call, as it always was; the arguments of
        // `min`, `max` and `abs` of a `measure` expression are operands of it.
        let keep = std::mem::take(&mut self.arith_args);
        let arith = std::mem::replace(&mut self.arith, false);
        self.arith = arith && keep;
        let args = self.delimited(open, &TokenKind::RParen, ")", Self::arg, |p, arg| {
            if arg.trivia.trailing.is_none() {
                arg.trivia.trailing = p.take_trailing();
            }
        });
        self.arith = arith;
        let args = args?;
        if let Some(named) = args.iter().find(|a| a.name.is_some()) {
            let named = named.span;
            for arg in args
                .iter()
                .filter(|a| a.name.is_none() && a.span.start > named.start)
            {
                let d = Diagnostic::error(
                    codes::POSITIONAL_AFTER_NAMED,
                    arg.span,
                    "positional argument after a named one; positional arguments come first",
                )
                .with_label(named, "the first named argument");
                self.diags.push(d);
            }
        }
        Ok(Args {
            span: Span::new(open.start, self.prev_end()),
            args,
        })
    }

    fn arg(&mut self) -> PResult<Arg> {
        let item = self.begin();
        let mut name = None;
        if self.kind_at(1) == &TokenKind::Colon {
            match self.kind() {
                TokenKind::Ident => {
                    name = Some(self.ident("an argument name")?);
                    self.bump();
                }
                // `dimer_dg(s, with: other)`: `with` before `:` is an argument name; the
                // keyword only joins a target to a table row.
                TokenKind::Kw(Kw::With) => {
                    let span = self.bump();
                    name = Some(Ident {
                        span,
                        name: "with".to_string(),
                    });
                    self.bump();
                }
                // `complex_fraction(c, at: a, then: [b, c])`: `then` before `:` is an
                // argument name; the keyword only stands between the condition and the
                // first branch of `if`.
                TokenKind::Kw(Kw::Then) => {
                    let span = self.bump();
                    name = Some(Ident {
                        span,
                        name: "then".to_string(),
                    });
                    self.bump();
                }
                TokenKind::Kw(kw) => {
                    let kw = *kw;
                    self.keyword_as_name(kw, "an argument name");
                    return Err(());
                }
                TokenKind::Str(_) => {
                    name = Some(self.quoted_arg_name()?);
                    self.bump();
                }
                _ => {}
            }
        }
        if name.is_some() {
            self.yaml_boolean_value();
        }
        let value = self.value()?;
        let from = self.froms()?;
        let (trivia, span) = self.finish(item, false);
        Ok(Arg {
            span,
            trivia,
            name,
            value,
            from,
        })
    }

    fn value(&mut self) -> PResult<Value> {
        self.enter()?;
        let start = self.span().start;
        let kind = match (self.kind(), self.kind_at(1)) {
            (TokenKind::LBracket, _) => {
                let open = self.bump();
                let items =
                    self.delimited(open, &TokenKind::RBracket, "]", Self::value, |_, _| ())?;
                ValueKind::List(items)
            }
            (TokenKind::LBrace, _) => {
                let open = self.bump();
                let entries =
                    self.delimited(open, &TokenKind::RBrace, "}", Self::map_entry, |_, _| ())?;
                ValueKind::Map(entries)
            }
            (TokenKind::Ident, TokenKind::Quantity { .. }) => {
                let name = self.ident("a part name")?;
                let min = self.quantity().ok_or(())?;
                let mut max = None;
                if self.eat(&TokenKind::DotDot).is_some() {
                    max = self.quantity();
                    if max.is_none() {
                        let message = format!(
                            "the length range of part `{}` must end with a length such as `5 nt`, found {}",
                            name.name,
                            self.found()
                        );
                        self.error(codes::BAD_RANGE, self.span(), message);
                        return Err(());
                    }
                }
                ValueKind::PartSpec { name, min, max }
            }
            // `name TABLE.column`: a part length read from a table column. Two names in a
            // row are no value, so this is the only reading; it gets the checker's
            // explanation of a column as `length:` rather than "expected `,`".
            (TokenKind::Ident, TokenKind::Ident)
                if matches!(self.kind_at(2), TokenKind::Dot)
                    && matches!(self.kind_at(3), TokenKind::Ident) =>
            {
                let name = self.ident("a part name")?;
                let last = (self.pos + 2).min(self.toks.len() - 1);
                let column = Span::new(self.span().start, self.toks[last].span.end);
                let message = format!(
                    "the length of part `{}` cannot be read from a table column in this version: windows are the same for every target; `{}` is a per-target value",
                    name.name,
                    self.text(column)
                );
                self.error(codes::COLUMN_AS_PART_LENGTH, column, message);
                return Err(());
            }
            (TokenKind::Ident, TokenKind::Kw(dir @ (Kw::Ascending | Kw::Descending))) => {
                let direction = if *dir == Kw::Ascending {
                    Direction::Ascending
                } else {
                    Direction::Descending
                };
                let name = self.ident("a measurement name")?;
                self.bump();
                ValueKind::SortKey { name, direction }
            }
            _ => {
                let first = self.expr()?;
                // `by: a / (1 + b) descending`: a sort key is one measurement name. Said
                // here, because "expected `,`" at the direction does not say it.
                if let TokenKind::Kw(dir @ (Kw::Ascending | Kw::Descending)) = self.kind() {
                    let dir = if *dir == Kw::Ascending {
                        "ascending"
                    } else {
                        "descending"
                    };
                    let written = self.text(first.span).to_string();
                    let message = format!(
                        "expected `,` or `)`, found keyword `{dir}`: a sort key is the name of one measurement followed by `ascending` or `descending`, and `{written}` is an expression. Name it in a `measure` first: `measure score = {written}`, then `score {dir}`"
                    );
                    self.error(codes::EXPECTED_TOKEN, self.span(), message);
                    return Err(());
                }
                if self.eat(&TokenKind::DotDot).is_some() {
                    let end = self.range_end()?;
                    ValueKind::Range { start: first, end }
                } else {
                    ValueKind::Expr(first)
                }
            }
        };
        self.depth -= 1;
        Ok(Value {
            span: Span::new(start, self.prev_end()),
            kind,
        })
    }

    /// The expression after `..`; also rejects a second `..`.
    fn range_end(&mut self) -> PResult<Expr> {
        if !self.at_expr_start() {
            let message = format!("a range `a .. b` needs an end, found {}", self.found());
            self.error(codes::BAD_RANGE, self.span(), message);
            return Err(());
        }
        let end = self.expr()?;
        if self.at(&TokenKind::DotDot) {
            self.error(
                codes::BAD_RANGE,
                self.span(),
                "a range has two ends: `a .. b`; a second `..` is not allowed",
            );
            return Err(());
        }
        Ok(end)
    }

    fn at_expr_start(&self) -> bool {
        matches!(
            self.kind(),
            TokenKind::Ident
                | TokenKind::Kw(Kw::Site)
                | TokenKind::Str(_)
                | TokenKind::Int
                | TokenKind::Float
                | TokenKind::Quantity { .. }
                | TokenKind::LParen
                | TokenKind::Minus
                | TokenKind::Kw(Kw::If)
        ) && !self.at_decl_start()
    }

    fn map_entry(&mut self) -> PResult<MapEntry> {
        let key = self.name("a map key")?;
        self.expect(&TokenKind::Colon, "`:` after the map key")?;
        let value = self.value()?;
        Ok(MapEntry {
            span: key.span().to(value.span),
            key,
            value,
        })
    }

    // ---- expressions -------------------------------------------------------------------------

    fn expr(&mut self) -> PResult<Expr> {
        self.enter()?;
        if self.at_kw(Kw::If) {
            let e = self.if_expr()?;
            self.depth -= 1;
            return Ok(e);
        }
        let mut lhs = self.term()?;
        let mut links = 0;
        loop {
            let minus = match self.kind() {
                TokenKind::Plus => false,
                TokenKind::Minus => true,
                _ => break,
            };
            self.bump();
            self.link(&mut links)?;
            let (l, rhs) = (Box::new(lhs), Box::new(self.term()?));
            lhs = Expr {
                span: l.span.to(rhs.span),
                kind: if minus {
                    ExprKind::Binary {
                        op: BinOp::Sub,
                        lhs: l,
                        rhs,
                    }
                } else {
                    ExprKind::Add { lhs: l, rhs }
                },
            };
        }
        self.depth -= 1;
        Ok(lhs)
    }

    /// `Term = Unary { ( "*" | "/" ) Unary }`.
    fn term(&mut self) -> PResult<Expr> {
        let mut lhs = self.unary()?;
        let mut links = 0;
        loop {
            let op = match self.kind() {
                TokenKind::Star => BinOp::Mul,
                TokenKind::Slash => BinOp::Div,
                _ => break,
            };
            self.bump();
            self.link(&mut links)?;
            let rhs = self.unary()?;
            lhs = Expr {
                span: lhs.span.to(rhs.span),
                kind: ExprKind::Binary {
                    op,
                    lhs: Box::new(lhs),
                    rhs: Box::new(rhs),
                },
            };
        }
        Ok(lhs)
    }

    /// `count ( Cond { , Cond } )`, an operand of a `measure` expression.
    fn at_count(&self) -> bool {
        self.arith
            && self.at(&TokenKind::Ident)
            && self.text(self.span()) == "count"
            && self.kind_at(1) == &TokenKind::LParen
    }

    fn count(&mut self) -> PResult<ExprKind> {
        self.bump();
        let open = self.bump();
        let arith = std::mem::replace(&mut self.arith, false);
        let mut conds = Vec::new();
        let result = loop {
            if self.at(&TokenKind::RParen) && conds.is_empty() {
                self.error(
                    codes::EXPECTED_EXPRESSION,
                    self.span(),
                    "`count(...)` counts the conditions that hold and needs at least one: \
                     `count(gc > 60 %, hairpin < -2 kcal/mol)`",
                );
                break Err(());
            }
            match self.cond() {
                Ok(c) => conds.push(c),
                Err(()) => break Err(()),
            }
            if self.eat(&TokenKind::Comma).is_none() {
                break Ok(());
            }
        };
        self.arith = arith;
        result?;
        if self.eat(&TokenKind::RParen).is_none() {
            self.unclosed(open, ")");
            return Err(());
        }
        Ok(ExprKind::Count(conds))
    }

    /// `if Cond then Expr else Expr`. The `else` branch reaches as far as an expression can,
    /// so a conditional inside a sum stands in parentheses.
    fn if_expr(&mut self) -> PResult<Expr> {
        let start = self.bump();
        let cond = self.cond()?;
        if self.eat(&TokenKind::Kw(Kw::Then)).is_none() {
            self.expected("`then` after the condition of `if`");
            return Err(());
        }
        let then = self.expr()?;
        if self.eat(&TokenKind::Kw(Kw::Else)).is_none() {
            let message = format!(
                "expected `else`, found {}; a conditional always has both branches: `if c then a else b`",
                self.found()
            );
            self.error(codes::EXPECTED_TOKEN, self.span(), message);
            return Err(());
        }
        let otherwise = self.expr()?;
        Ok(Expr {
            span: start.to(otherwise.span),
            kind: ExprKind::If {
                cond: Box::new(cond),
                then: Box::new(then),
                otherwise: Box::new(otherwise),
            },
        })
    }

    /// Whether the tokens are `join ( for`: the comprehension, not a call.
    fn at_join(&self) -> bool {
        self.kind() == &TokenKind::Ident
            && self.text(self.span()) == "join"
            && self.kind_at(1) == &TokenKind::LParen
            && self.kind_at(2) == &TokenKind::Kw(Kw::For)
    }

    /// `join ( for IDENT in Expr .. Expr : Expr )`.
    fn join(&mut self) -> PResult<ExprKind> {
        self.bump();
        let open = self.bump();
        self.bump();
        let var = self.ident("the name of the loop variable after `for`")?;
        if self.eat(&TokenKind::Kw(Kw::In)).is_none() {
            self.expected(&format!("`in` after `for {}`", var.name));
            return Err(());
        }
        let low = self.expr()?;
        if self.eat(&TokenKind::DotDot).is_none() {
            let message = format!(
                "`for {} in` needs a range `low .. high`: expected `..`, found {}",
                var.name,
                self.found()
            );
            self.error(codes::BAD_RANGE, self.span(), message);
            return Err(());
        }
        let high = self.range_end()?;
        if self.eat(&TokenKind::Colon).is_none() {
            self.expected("`:` between the range and the body of `for`");
            return Err(());
        }
        let body = self.expr()?;
        if self.eat(&TokenKind::RParen).is_none() {
            self.unclosed(open, ")");
            return Err(());
        }
        Ok(ExprKind::Join {
            var,
            low: Box::new(low),
            high: Box::new(high),
            body: Box::new(body),
        })
    }

    fn unary(&mut self) -> PResult<Expr> {
        if let Some(minus) = self.eat(&TokenKind::Minus) {
            let operand = self.postfix()?;
            return Ok(Expr {
                span: minus.to(operand.span),
                kind: ExprKind::Neg(Box::new(operand)),
            });
        }
        self.postfix()
    }

    fn postfix(&mut self) -> PResult<Expr> {
        let mut base = self.primary()?;
        let mut links = 0;
        loop {
            if self.eat(&TokenKind::Dot).is_some() {
                self.link(&mut links)?;
                let name = self.ident("a part or column name after `.`")?;
                base = Expr {
                    span: base.span.to(name.span),
                    kind: ExprKind::Field {
                        base: Box::new(base),
                        name,
                    },
                };
            } else if let Some(open) = self.eat(&TokenKind::LBracket) {
                self.link(&mut links)?;
                let first = Box::new(self.expr()?);
                let end = match self.eat(&TokenKind::DotDot) {
                    Some(_) => Some(Box::new(self.range_end()?)),
                    None => None,
                };
                if self.eat(&TokenKind::RBracket).is_none() {
                    self.unclosed(open, "]");
                    return Err(());
                }
                let span = Span::new(base.span.start, self.prev_end());
                let base_box = Box::new(base);
                let kind = match end {
                    Some(end) => ExprKind::Slice {
                        base: base_box,
                        start: first,
                        end,
                    },
                    None => ExprKind::Index {
                        base: base_box,
                        index: first,
                    },
                };
                base = Expr { span, kind };
            } else {
                return Ok(base);
            }
        }
    }

    fn primary(&mut self) -> PResult<Expr> {
        let start = self.span();
        let kind = match self.kind() {
            TokenKind::Ident if self.at_join() => self.join()?,
            TokenKind::Ident if self.at_count() => self.count()?,
            TokenKind::Ident if self.kind_at(1) == &TokenKind::LParen || self.at_plugin_call() => {
                self.arith_args = self.arith
                    && !self.at_plugin_call()
                    && ARITH_FUNCTIONS.contains(&self.text(start));
                ExprKind::Call(self.call("a function name")?)
            }
            TokenKind::Ident => {
                self.bump();
                ExprKind::Name(self.text(start).to_string())
            }
            TokenKind::Kw(Kw::Site) if self.kind_at(1) != &TokenKind::Eq => {
                self.bump();
                ExprKind::Site
            }
            TokenKind::Str(value) => {
                let value = value.clone();
                self.bump();
                ExprKind::Str(value)
            }
            TokenKind::Int | TokenKind::Float => ExprKind::Number(self.number()),
            TokenKind::Quantity { .. } => ExprKind::Quantity(self.quantity().ok_or(())?),
            TokenKind::LParen => {
                let open = self.bump();
                let inner = self.expr()?;
                if self.eat(&TokenKind::RParen).is_none() {
                    self.unclosed(open, ")");
                    return Err(());
                }
                ExprKind::Paren(Box::new(inner))
            }
            TokenKind::DotDot => {
                self.error(
                    codes::BAD_RANGE,
                    start,
                    "a range `a .. b` needs a start before `..`",
                );
                return Err(());
            }
            TokenKind::Kw(Kw::If) => {
                self.error(
                    codes::EXPECTED_EXPRESSION,
                    start,
                    "a conditional that is an operand stands in parentheses: `a + (if c then x else y)`",
                );
                return Err(());
            }
            TokenKind::Kw(kw) if !self.at_decl_start() => {
                let message = format!(
                    "expected an expression, found keyword `{}`; keywords cannot be used as names or enumeration words",
                    kw.as_str()
                );
                self.error(codes::EXPECTED_EXPRESSION, start, message);
                return Err(());
            }
            _ => {
                let message = format!("expected an expression, found {}", self.found());
                self.error(codes::EXPECTED_EXPRESSION, start, message);
                return Err(());
            }
        };
        Ok(Expr {
            span: Span::new(start.start, self.prev_end()),
            kind,
        })
    }

    // ---- conditions --------------------------------------------------------------------------

    fn cond(&mut self) -> PResult<Cond> {
        self.enter()?;
        let mut lhs = self.cond_and()?;
        let mut links = 0;
        while self.eat(&TokenKind::Kw(Kw::Or)).is_some() {
            self.link(&mut links)?;
            let rhs = self.cond_and()?;
            lhs = Cond {
                span: lhs.span.to(rhs.span),
                kind: CondKind::Or {
                    lhs: Box::new(lhs),
                    rhs: Box::new(rhs),
                },
            };
        }
        self.depth -= 1;
        Ok(lhs)
    }

    fn cond_and(&mut self) -> PResult<Cond> {
        let mut lhs = self.cond_not()?;
        let mut links = 0;
        while self.eat(&TokenKind::Kw(Kw::And)).is_some() {
            self.link(&mut links)?;
            let rhs = self.cond_not()?;
            lhs = Cond {
                span: lhs.span.to(rhs.span),
                kind: CondKind::And {
                    lhs: Box::new(lhs),
                    rhs: Box::new(rhs),
                },
            };
        }
        Ok(lhs)
    }

    fn cond_not(&mut self) -> PResult<Cond> {
        if let Some(not) = self.eat(&TokenKind::Kw(Kw::Not)) {
            let atom = self.cond_atom()?;
            return Ok(Cond {
                span: not.to(atom.span),
                kind: CondKind::Not(Box::new(atom)),
            });
        }
        self.cond_atom()
    }

    fn cond_atom(&mut self) -> PResult<Cond> {
        let start = self.span().start;
        if let Some(open) = self.eat(&TokenKind::LParen) {
            let inner = self.cond()?;
            if self.eat(&TokenKind::RParen).is_none() {
                self.unclosed(open, ")");
                return Err(());
            }
            let span = Span::new(start, self.prev_end());
            return Ok(Cond {
                span,
                kind: CondKind::Paren(Box::new(inner)),
            });
        }
        let lhs = self.expr()?;
        let op = match self.kind() {
            TokenKind::Lt => Some(CmpOp::Lt),
            TokenKind::Le => Some(CmpOp::Le),
            TokenKind::Gt => Some(CmpOp::Gt),
            TokenKind::Ge => Some(CmpOp::Ge),
            TokenKind::EqEq => Some(CmpOp::Eq),
            _ => None,
        };
        let kind = if let Some(op) = op {
            self.bump();
            CondKind::Compare {
                lhs,
                op,
                rhs: self.expr()?,
            }
        } else if self.eat(&TokenKind::Kw(Kw::In)).is_some() {
            let low = self.expr()?;
            if self.eat(&TokenKind::DotDot).is_none() {
                let message = format!(
                    "`in` needs a range `low .. high`: expected `..`, found {}",
                    self.found()
                );
                self.error(codes::BAD_RANGE, self.span(), message);
                return Err(());
            }
            CondKind::In {
                value: lhs,
                low,
                high: self.range_end()?,
            }
        } else {
            if self.at(&TokenKind::Eq) {
                let d = Diagnostic::error(
                    codes::EXPECTED_TOKEN,
                    self.span(),
                    "expected a comparison operator, found `=`; equality is written `==`",
                )
                .with_fix(self.span(), "==");
                self.diags.push(d);
                return Err(());
            }
            CondKind::Expr(lhs)
        };
        Ok(Cond {
            span: Span::new(start, self.prev_end()),
            kind,
        })
    }
}

/// Grammar rule 6 of `upl.md` section 2: `targets`, `site` and `emit` are required (`reference`
/// only when the protocol reads the reference: checker code `E0517`);
/// they and `select`, `summary` appear at most once. Kept apart from [`parse`] so that a file
/// can be formatted while it is still incomplete.
pub fn check_structure(file: &File) -> Vec<Diagnostic> {
    let mut out = Vec::new();
    let single = [
        "reference",
        "targets",
        "site",
        "select",
        "emit",
        "summary",
        "relax",
        "experiment",
        "codebook",
    ];
    let required = ["targets", "site", "emit"];
    for keyword in single {
        let mut seen = file.decls.iter().filter(|d| d.kind.keyword() == keyword);
        let first = seen.next();
        for again in seen {
            let head = Span::new(again.span.start, again.span.start + keyword.len());
            let mut d = Diagnostic::error(
                codes::REPEATED_DECLARATION,
                head,
                format!("`{keyword}` may appear only once in a protocol"),
            );
            if let Some(first) = first {
                let first_head = Span::new(first.span.start, first.span.start + keyword.len());
                d = d.with_label(first_head, format!("the first `{keyword}`"));
            }
            out.push(d);
        }
        let library = file.protocol.as_ref().is_some_and(|p| p.library);
        if first.is_none() && required.contains(&keyword) && file.protocol.is_some() && !library {
            let span = file.protocol.as_ref().map_or(Span::at(0), |p| p.name.span);
            out.push(Diagnostic::error(
                codes::MISSING_DECLARATION,
                span,
                format!("the protocol has no `{keyword}` declaration"),
            ));
        }
    }
    out.sort_by_key(|d| (d.span.start, d.span.end));
    out
}
