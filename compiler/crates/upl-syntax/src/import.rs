//! Parsing of `import` declarations and of the `library` header (`compiler/spec/import.md`).
//!
//! `import` and `library` are contextual words, not keywords: `library` is the header word
//! only as the first token of a file, `import` starts a declaration only where a declaration
//! can start. Everywhere else both are ordinary identifiers.

use super::{PResult, Parse, Parser};
use crate::ast::{Decl, DeclKind, Import};
use crate::lexer::{Kw, TokenKind};
use crate::span::Span;

impl Parser<'_> {
    fn at_word(&self, word: &str) -> bool {
        self.kind() == &TokenKind::Ident && self.text(self.span()) == word
    }

    /// At the word `import` (between declarations: the start of an import declaration).
    pub(super) fn at_import_word(&self) -> bool {
        self.at_word("import")
    }

    /// `import NAME`: taken as the start of a declaration also inside a broken construct.
    /// No item of the grammar starts with two identifiers in a row.
    pub(super) fn at_import(&self) -> bool {
        self.at_word("import") && self.kind_at(1) == &TokenKind::Ident
    }

    /// The word `library` as the first token of the file.
    pub(super) fn at_library(&self) -> bool {
        self.pos == 0 && self.at_word("library")
    }

    /// `"import" IDENT { "," IDENT } "from" STRING`.
    pub(super) fn import_decl(&mut self) -> PResult<Decl> {
        let item = self.begin();
        let blank_before = item.blank_before;
        self.bump();
        let mut names = vec![self.ident("a name to import")?];
        while self.eat(&TokenKind::Comma).is_some() {
            names.push(self.ident("a name to import")?);
        }
        self.expect(
            &TokenKind::Kw(Kw::From),
            "`,` or `from \"FILE.upl\"` after the imported names",
        )?;
        let path = self.string("the path of a library file after `from`")?;
        let (trivia, span) = self.finish(item, true);
        Ok(Decl {
            span,
            trivia,
            blank_before,
            kind: DeclKind::Import(Import { names, path }),
        })
    }
}

/// Parses `src` as the text of a file that starts at byte `base` of a larger address space:
/// every span of the tree and of the diagnostics is shifted by `base`. Imported files are
/// parsed this way, so that one span says which file it is in (`files::FileRef`).
pub fn parse_at(src: &str, base: usize) -> Parse {
    if base == 0 {
        return super::parse(src);
    }
    let mut padded = String::with_capacity(base + src.len());
    padded.extend(std::iter::repeat_n(' ', base));
    padded.push_str(src);
    let mut parsed = super::parse(&padded);
    parsed.file.span = Span::new(base, base + src.len());
    parsed
}
