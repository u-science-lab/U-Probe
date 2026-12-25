//! The UPL lexer (`upl.md` section 1).
//!
//! Every token carries its byte span. Comments are not tokens: they are kept as trivia on the
//! token that follows them (the end-of-file token collects the last ones).

use crate::ast::{Comment, Unit};
use crate::diagnostic::{codes, Diagnostic};
use crate::span::Span;

/// The reserved words.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Kw {
    Protocol,
    Extern,
    Reference,
    Targets,
    Gene,
    Region,
    Sequence,
    With,
    Table,
    Conditions,
    Sample,
    Site,
    Part,
    Oligo,
    Modify,
    Measure,
    Require,
    Select,
    Emit,
    Summary,
    From,
    And,
    Or,
    Not,
    In,
    Ascending,
    Descending,
    If,
    Then,
    Else,
    For,
}

impl Kw {
    pub const ALL: [Kw; 31] = [
        Kw::Protocol,
        Kw::Extern,
        Kw::Reference,
        Kw::Targets,
        Kw::Gene,
        Kw::Region,
        Kw::Sequence,
        Kw::With,
        Kw::Table,
        Kw::Conditions,
        Kw::Sample,
        Kw::Site,
        Kw::Part,
        Kw::Oligo,
        Kw::Modify,
        Kw::Measure,
        Kw::Require,
        Kw::Select,
        Kw::Emit,
        Kw::Summary,
        Kw::From,
        Kw::And,
        Kw::Or,
        Kw::Not,
        Kw::In,
        Kw::Ascending,
        Kw::Descending,
        Kw::If,
        Kw::Then,
        Kw::Else,
        Kw::For,
    ];

    pub fn as_str(self) -> &'static str {
        match self {
            Kw::Protocol => "protocol",
            Kw::Extern => "extern",
            Kw::Reference => "reference",
            Kw::Targets => "targets",
            Kw::Gene => "gene",
            Kw::Region => "region",
            Kw::Sequence => "sequence",
            Kw::With => "with",
            Kw::Table => "table",
            Kw::Conditions => "conditions",
            Kw::Sample => "sample",
            Kw::Site => "site",
            Kw::Part => "part",
            Kw::Oligo => "oligo",
            Kw::Modify => "modify",
            Kw::Measure => "measure",
            Kw::Require => "require",
            Kw::Select => "select",
            Kw::Emit => "emit",
            Kw::Summary => "summary",
            Kw::From => "from",
            Kw::And => "and",
            Kw::Or => "or",
            Kw::Not => "not",
            Kw::In => "in",
            Kw::Ascending => "ascending",
            Kw::Descending => "descending",
            Kw::If => "if",
            Kw::Then => "then",
            Kw::Else => "else",
            Kw::For => "for",
        }
    }

    pub fn lookup(word: &str) -> Option<Kw> {
        Kw::ALL.into_iter().find(|k| k.as_str() == word)
    }

    /// Keywords that start a declaration (`site` only when followed by `=`).
    pub fn starts_decl(self) -> bool {
        matches!(
            self,
            Kw::Extern
                | Kw::Reference
                | Kw::Targets
                | Kw::Table
                | Kw::Conditions
                | Kw::Sample
                | Kw::Site
                | Kw::Part
                | Kw::Oligo
                | Kw::Modify
                | Kw::Measure
                | Kw::Require
                | Kw::Select
                | Kw::Emit
                | Kw::Summary
        )
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum TokenKind {
    Ident,
    Kw(Kw),
    /// `INT`; the token text is the number.
    Int,
    /// `FLOAT`; the token text is the number.
    Float,
    /// `QUANTITY`: the number is the token text up to `number_end`.
    Quantity {
        number_end: usize,
        float: bool,
        unit: Unit,
    },
    /// `STRING`, with escapes resolved.
    Str(String),
    LParen,
    RParen,
    LBracket,
    RBracket,
    LBrace,
    RBrace,
    Comma,
    Colon,
    Eq,
    Dot,
    DotDot,
    Plus,
    Minus,
    /// `*` and `/`: arithmetic of a `measure` expression (`upl.md` section 22).
    Star,
    Slash,
    Lt,
    Le,
    Gt,
    Ge,
    EqEq,
    /// `->`, before the result type of an extern signature.
    Arrow,
    /// `|`, between the words of a closed set in an extern signature.
    Pipe,
    /// The unit `kcal/mol` written without a number: a type in an extern signature.
    KcalPerMol,
    Eof,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Token {
    pub kind: TokenKind,
    pub span: Span,
    /// An empty line separates the token from the token or comment before it.
    pub blank_before: bool,
    /// The comments between the previous token and this one.
    pub comments: Vec<Comment>,
    /// The first of `comments` starts on the line where the previous token ends.
    pub first_comment_trails: bool,
}

pub struct Lexed {
    /// The tokens; the last one is always `Eof`.
    pub tokens: Vec<Token>,
    pub diagnostics: Vec<Diagnostic>,
}

fn is_ident_start(b: u8) -> bool {
    b.is_ascii_alphabetic() || b == b'_'
}

fn is_ident_char(b: u8) -> bool {
    b.is_ascii_alphanumeric() || b == b'_'
}

fn unit_of_word(word: &str) -> Option<Unit> {
    Unit::ALL
        .into_iter()
        .find(|u| u.as_str() == word && !matches!(u, Unit::Percent | Unit::KcalPerMol))
}

/// A unit the writer probably meant, for the fix of an unknown-unit diagnostic.
fn suggest_unit(word: &str) -> Option<&'static str> {
    if word == "bp" || word == "nts" {
        return Some("nt");
    }
    let mut hits = Unit::ALL
        .into_iter()
        .map(Unit::as_str)
        .filter(|u| u.eq_ignore_ascii_case(word) || (word == "kcal" && *u == "kcal/mol"));
    match (hits.next(), hits.next()) {
        (Some(u), None) => Some(u),
        _ => None,
    }
}

struct Lexer<'a> {
    src: &'a str,
    bytes: &'a [u8],
    pos: usize,
    diagnostics: Vec<Diagnostic>,
}

impl Lexer<'_> {
    fn byte(&self, at: usize) -> u8 {
        self.bytes.get(at).copied().unwrap_or(0)
    }

    /// Lexes a number starting at `self.pos` and, if one follows, its unit.
    fn number(&mut self) -> (TokenKind, Span) {
        let start = self.pos;
        let mut i = start;
        while self.byte(i).is_ascii_digit() || self.byte(i) == b'_' {
            i += 1;
        }
        let mut float = false;
        if self.byte(i) == b'.' && self.byte(i + 1).is_ascii_digit() {
            i += 1;
            while self.byte(i).is_ascii_digit() {
                i += 1;
            }
            float = true;
        }
        if matches!(self.byte(i), b'e' | b'E') {
            let mut j = i + 1;
            if matches!(self.byte(j), b'+' | b'-') {
                j += 1;
            }
            if self.byte(j).is_ascii_digit() {
                while self.byte(j).is_ascii_digit() {
                    j += 1;
                }
                i = j;
                float = true;
            }
        }
        let number_end = i;
        let plain = if float {
            TokenKind::Float
        } else {
            TokenKind::Int
        };
        let quantity = |unit| TokenKind::Quantity {
            number_end,
            float,
            unit,
        };

        let mut j = number_end;
        while matches!(self.byte(j), b' ' | b'\t') {
            j += 1;
        }
        if self.byte(j) == b'%' {
            self.pos = j + 1;
            return (quantity(Unit::Percent), Span::new(start, j + 1));
        }
        if is_ident_start(self.byte(j)) {
            let mut k = j;
            while is_ident_char(self.byte(k)) {
                k += 1;
            }
            let word = &self.src[j..k];
            if word == "kcal"
                && self.src[k..].starts_with("/mol")
                && !is_ident_char(self.byte(k + 4))
            {
                self.pos = k + 4;
                return (quantity(Unit::KcalPerMol), Span::new(start, k + 4));
            }
            if let Some(unit) = unit_of_word(word) {
                self.pos = k;
                return (quantity(unit), Span::new(start, k));
            }
            if Kw::lookup(word).is_none() {
                // An identifier can never follow a number in the grammar, so this is a unit
                // that does not exist. The word is skipped and the number kept.
                let span = Span::new(j, k);
                let mut d = Diagnostic::error(
                    codes::UNKNOWN_UNIT,
                    span,
                    format!(
                        "unknown unit `{word}`; the units are nt, C, M, mM, uM, nM, kcal/mol and %"
                    ),
                );
                if let Some(unit) = suggest_unit(word) {
                    d = d.with_fix(span, unit);
                }
                self.diagnostics.push(d);
                self.pos = k;
                return (plain, Span::new(start, number_end));
            }
        }
        self.pos = number_end;
        (plain, Span::new(start, number_end))
    }

    /// Lexes a string literal starting at the opening quote.
    fn string(&mut self) -> (TokenKind, Span) {
        let start = self.pos;
        let mut value = String::new();
        let mut i = start + 1;
        loop {
            let rest = &self.src[i..];
            let Some(c) = rest.chars().next().filter(|c| *c != '\n' && *c != '\r') else {
                self.diagnostics.push(Diagnostic::error(
                    codes::UNTERMINATED_STRING,
                    Span::new(start, i),
                    "unterminated string: a string must close with `\"` on the line where it opens",
                ));
                break;
            };
            match c {
                '"' => {
                    i += 1;
                    break;
                }
                '\\' => match self.byte(i + 1) {
                    b'"' => {
                        value.push('"');
                        i += 2;
                    }
                    b'\\' => {
                        value.push('\\');
                        i += 2;
                    }
                    _ => {
                        let next = self.src[i + 1..].chars().next().filter(|c| *c != '\n');
                        let len = 1 + next.map_or(0, char::len_utf8);
                        self.diagnostics.push(
                            Diagnostic::error(
                                codes::INVALID_ESCAPE,
                                Span::new(i, i + len),
                                "invalid escape: only `\\\"` and `\\\\` are escapes in a string",
                            )
                            .with_fix(Span::new(i, i + 1), "\\\\"),
                        );
                        value.push('\\');
                        i += 1;
                    }
                },
                c => {
                    value.push(c);
                    i += c.len_utf8();
                }
            }
        }
        self.pos = i;
        (TokenKind::Str(value), Span::new(start, i))
    }

    fn punctuation(&mut self) -> Option<(TokenKind, Span)> {
        let start = self.pos;
        let (kind, len) = match (self.byte(start), self.byte(start + 1)) {
            (b'(', _) => (TokenKind::LParen, 1),
            (b')', _) => (TokenKind::RParen, 1),
            (b'[', _) => (TokenKind::LBracket, 1),
            (b']', _) => (TokenKind::RBracket, 1),
            (b'{', _) => (TokenKind::LBrace, 1),
            (b'}', _) => (TokenKind::RBrace, 1),
            (b',', _) => (TokenKind::Comma, 1),
            (b':', _) => (TokenKind::Colon, 1),
            (b'=', b'=') => (TokenKind::EqEq, 2),
            (b'=', _) => (TokenKind::Eq, 1),
            (b'.', b'.') => (TokenKind::DotDot, 2),
            (b'.', _) => (TokenKind::Dot, 1),
            (b'+', _) => (TokenKind::Plus, 1),
            (b'-', b'>') => (TokenKind::Arrow, 2),
            (b'-', _) => (TokenKind::Minus, 1),
            (b'*', _) => (TokenKind::Star, 1),
            (b'/', _) => (TokenKind::Slash, 1),
            (b'|', _) => (TokenKind::Pipe, 1),
            (b'<', b'=') => (TokenKind::Le, 2),
            (b'<', _) => (TokenKind::Lt, 1),
            (b'>', b'=') => (TokenKind::Ge, 2),
            (b'>', _) => (TokenKind::Gt, 1),
            _ => return None,
        };
        self.pos = start + len;
        Some((kind, Span::new(start, start + len)))
    }

    /// Reports a run of characters that start no token and skips it.
    fn unexpected(&mut self) {
        let start = self.pos;
        let first = self.src[start..].chars().next().unwrap_or(' ');
        let mut end = start + first.len_utf8();
        if first == '#' {
            // A YAML (or Python) comment: reported once, and the rest of the line is skipped
            // like the comment it was meant to be.
            self.pos = self.src[start..]
                .find('\n')
                .map_or(self.src.len(), |n| start + n);
            let span = Span::new(start, end);
            self.diagnostics.push(
                Diagnostic::error(
                    codes::HASH_COMMENT,
                    span,
                    "`#` does not start a comment in UPL; comments start with `//` and run to the end of the line",
                )
                .with_fix(span, "//"),
            );
            return;
        }
        if first.is_ascii() {
            self.pos = end;
            let hint = match first {
                '%' => "; `%` is a unit and must follow a number",
                '\'' => "; strings use double quotes",
                '!' | ';' | '&' => "; UPL has no such operator",
                _ => "",
            };
            self.diagnostics.push(Diagnostic::error(
                codes::UNEXPECTED_CHARACTER,
                Span::new(start, end),
                format!("unexpected character `{}`{hint}", first.escape_default()),
            ));
            return;
        }
        while let Some(c) = self.src[end..].chars().next().filter(|c| !c.is_ascii()) {
            end += c.len_utf8();
        }
        self.pos = end;
        self.diagnostics.push(Diagnostic::error(
            codes::NON_ASCII,
            Span::new(start, end),
            format!(
                "non-ASCII text `{}`: only ASCII is allowed outside string literals",
                &self.src[start..end]
            ),
        ));
    }
}

/// Splits `src` into tokens. Never fails: problems are reported as diagnostics and skipped.
pub fn lex(src: &str) -> Lexed {
    let mut lx = Lexer {
        src,
        bytes: src.as_bytes(),
        pos: 0,
        diagnostics: Vec::new(),
    };
    let mut tokens: Vec<Token> = Vec::new();
    let mut pending: Vec<Comment> = Vec::new();
    let mut first_comment_trails = false;
    // Line breaks since the last token or comment; `None` before the first one.
    let mut newlines: Option<usize> = None;
    let mut last_was_token = false;

    loop {
        while let Some(b) = lx.bytes.get(lx.pos) {
            match b {
                b' ' | b'\t' | b'\r' => {}
                b'\n' => newlines = newlines.map(|n| n + 1),
                _ => break,
            }
            lx.pos += 1;
        }
        let blank = newlines.is_some_and(|n| n >= 2);
        let start = lx.pos;

        if src[start..].starts_with("//") {
            let end = src[start..].find('\n').map_or(src.len(), |n| start + n);
            let text = src[start..end].trim_end();
            if let Some((offset, c)) = text.char_indices().find(|(_, c)| !c.is_ascii()) {
                lx.diagnostics.push(Diagnostic::error(
                    codes::NON_ASCII,
                    Span::new(start + offset, start + offset + c.len_utf8()),
                    format!("non-ASCII character `{c}` in a comment: only ASCII is allowed outside string literals"),
                ));
            }
            if blank {
                if let Some(prev) = pending.last_mut() {
                    prev.blank_after = true;
                }
            }
            if pending.is_empty() {
                first_comment_trails = last_was_token && newlines == Some(0);
            }
            pending.push(Comment {
                span: Span::new(start, start + text.len()),
                text: text.to_string(),
                blank_before: blank,
                blank_after: false,
            });
            lx.pos = end;
            newlines = Some(0);
            last_was_token = false;
            continue;
        }

        let b = lx.byte(start);
        let (kind, span) = if start >= src.len() {
            (TokenKind::Eof, Span::at(src.len()))
        } else if is_ident_start(b) {
            let mut end = start;
            while is_ident_char(lx.byte(end)) {
                end += 1;
            }
            if &src[start..end] == "kcal"
                && src[end..].starts_with("/mol")
                && !is_ident_char(lx.byte(end + 4))
            {
                lx.pos = end + 4;
                (TokenKind::KcalPerMol, Span::new(start, end + 4))
            } else {
                lx.pos = end;
                let kind = Kw::lookup(&src[start..end]).map_or(TokenKind::Ident, TokenKind::Kw);
                (kind, Span::new(start, end))
            }
        } else if b.is_ascii_digit() {
            lx.number()
        } else if b == b'"' {
            lx.string()
        } else if let Some(token) = lx.punctuation() {
            token
        } else {
            lx.unexpected();
            continue;
        };

        if blank {
            if let Some(prev) = pending.last_mut() {
                prev.blank_after = true;
            }
        }
        let eof = kind == TokenKind::Eof;
        tokens.push(Token {
            kind,
            span,
            blank_before: blank,
            comments: std::mem::take(&mut pending),
            first_comment_trails,
        });
        first_comment_trails = false;
        newlines = Some(0);
        last_was_token = true;
        if eof {
            break;
        }
    }
    Lexed {
        tokens,
        diagnostics: lx.diagnostics,
    }
}

/// The texts of all comments of `src`, in source order.
pub fn comment_texts(src: &str) -> Vec<String> {
    lex(src)
        .tokens
        .into_iter()
        .flat_map(|t| t.comments)
        .map(|c| c.text)
        .collect()
}
