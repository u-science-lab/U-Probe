//! Base patterns, the argument of `matches(s, pattern)` (`compiler/spec/upl.md`, section 9):
//!
//! ```text
//! Pattern = Branch { "|" Branch } .
//! Branch  = [ "^" ] Item { Item } [ "$" ] .
//! Item    = ( BASE | "(" Group ")" ) [ Repeat ] .
//! Group   = Items { "|" Items } .          Items = Item { Item } .
//! Repeat  = "{" INT "}" | "{" INT "," "}" | "{" INT "," INT "}" .
//! BASE    = one of A C G T R Y S W K M B D H V N .
//! ```
//!
//! A pattern is compiled to a small non-deterministic automaton and run in time proportional
//! to sequence length times pattern size; there is no backtracking.

use std::fmt;

/// Largest repeat count accepted, and the limit on the size of a compiled pattern.
pub const MAX_REPEAT: u32 = 10_000;
const MAX_PROGRAM: usize = 200_000;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PatternError {
    /// 0-based byte offset in the pattern.
    pub offset: usize,
    pub message: String,
}

impl fmt::Display for PatternError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} (at character {})", self.message, self.offset + 1)
    }
}

impl std::error::Error for PatternError {}

/// The set of definite bases an IUPAC code stands for, as bits A=1, C=2, G=4, T=8.
const fn code_set(code: u8) -> u8 {
    match code {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' => 8,
        b'R' => 1 | 4,
        b'Y' => 2 | 8,
        b'S' => 2 | 4,
        b'W' => 1 | 8,
        b'K' => 4 | 8,
        b'M' => 1 | 2,
        b'B' => 2 | 4 | 8,
        b'D' => 1 | 4 | 8,
        b'H' => 1 | 2 | 8,
        b'V' => 1 | 2 | 4,
        b'N' => 15,
        _ => 0,
    }
}

/// A sequence base as a bit; 0 for anything that is not A, C, G or T, so that an ambiguous
/// base matches nothing. Lower case is read as upper case, as the case-insensitive filters of
/// 0.7.0 do (a UPL sequence has no lower case).
const fn base_bit(base: u8) -> u8 {
    match base {
        b'A' | b'a' => 1,
        b'C' | b'c' => 2,
        b'G' | b'g' => 4,
        b'T' | b't' => 8,
        _ => 0,
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
enum Node {
    Base(u8),
    Concat(Vec<Node>),
    Alt(Vec<Node>),
    Repeat(Box<Node>, u32, Option<u32>),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Inst {
    Base(u8),
    Split(usize, usize),
    Jump(usize),
    Match,
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct Branch {
    at_start: bool,
    at_end: bool,
    program: Vec<Inst>,
}

/// A compiled base pattern.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Pattern {
    source: String,
    branches: Vec<Branch>,
}

struct Parser<'a> {
    text: &'a [u8],
    at: usize,
}

impl Parser<'_> {
    fn peek(&self) -> Option<u8> {
        self.text.get(self.at).copied()
    }

    fn error<T>(&self, message: impl Into<String>) -> Result<T, PatternError> {
        Err(PatternError {
            offset: self.at,
            message: message.into(),
        })
    }

    fn unexpected<T>(&self) -> Result<T, PatternError> {
        match self.peek() {
            None => self.error("the pattern ends where a base or `(` is expected"),
            Some(b'^') => self.error("`^` is allowed only at the start of a branch"),
            Some(b'$') => self.error("`$` is allowed only at the end of a branch"),
            Some(b'{') => self.error("`{` must follow a base or a group"),
            Some(b'[') => self.error("`[` is not allowed in a base pattern; write `S` for `[GC]`"),
            Some(b'.') => self.error("`.` is not allowed in a base pattern; write `N`"),
            Some(c @ (b'*' | b'+' | b'?')) => self.error(format!(
                "`{}` is not allowed in a base pattern; write a repeat such as `{{1,}}`",
                c as char
            )),
            Some(c) if c.is_ascii_lowercase() => {
                self.error(format!("`{}`: base codes are upper case", c as char))
            }
            Some(c) if c.is_ascii_graphic() => {
                self.error(format!("`{}` is not a base code", c as char))
            }
            Some(_) => self.error("this character is not allowed in a base pattern"),
        }
    }

    fn items(&mut self) -> Result<Node, PatternError> {
        let mut items = Vec::new();
        loop {
            let atom = match self.peek() {
                Some(c) if code_set(c) != 0 => {
                    self.at += 1;
                    Node::Base(code_set(c))
                }
                Some(b'(') => {
                    let open = self.at;
                    self.at += 1;
                    let mut alternatives = vec![self.items()?];
                    while self.peek() == Some(b'|') {
                        self.at += 1;
                        alternatives.push(self.items()?);
                    }
                    if self.peek() != Some(b')') {
                        if matches!(self.peek(), Some(b'^' | b'$')) {
                            return self.error("an anchor is not allowed inside a group");
                        }
                        return Err(PatternError {
                            offset: open,
                            message: "this `(` is not closed".into(),
                        });
                    }
                    self.at += 1;
                    if alternatives.len() == 1 {
                        alternatives.remove(0)
                    } else {
                        Node::Alt(alternatives)
                    }
                }
                _ if items.is_empty() => return self.unexpected(),
                _ => break,
            };
            items.push(self.repeat(atom)?);
        }
        Ok(if items.len() == 1 {
            items.remove(0)
        } else {
            Node::Concat(items)
        })
    }

    fn int(&mut self) -> Result<u32, PatternError> {
        let start = self.at;
        let mut value: u32 = 0;
        while let Some(d @ b'0'..=b'9') = self.peek() {
            value = value.saturating_mul(10).saturating_add(u32::from(d - b'0'));
            self.at += 1;
        }
        if self.at == start {
            return self.error("a repeat count is expected, as in `{5}`, `{2,}` or `{2,6}`");
        }
        if value > MAX_REPEAT {
            return Err(PatternError {
                offset: start,
                message: format!("a repeat count may be at most {MAX_REPEAT}"),
            });
        }
        Ok(value)
    }

    fn repeat(&mut self, atom: Node) -> Result<Node, PatternError> {
        if self.peek() != Some(b'{') {
            return Ok(atom);
        }
        let open = self.at;
        self.at += 1;
        let min = self.int()?;
        let max = if self.peek() == Some(b',') {
            self.at += 1;
            if self.peek() == Some(b'}') {
                None
            } else {
                Some(self.int()?)
            }
        } else {
            Some(min)
        };
        if self.peek() != Some(b'}') {
            return self.error("`}` is expected at the end of a repeat");
        }
        self.at += 1;
        if max.is_some_and(|max| max < min) {
            return Err(PatternError {
                offset: open,
                message: format!(
                    "the repeat `{{{min},{}}}` has its bounds in the wrong order",
                    max.unwrap_or(0)
                ),
            });
        }
        if self.peek() == Some(b'{') {
            return self.error("a repeat cannot follow a repeat; use a group, as in `(A{2}){3}`");
        }
        Ok(Node::Repeat(Box::new(atom), min, max))
    }

    fn branch(&mut self) -> Result<(bool, bool, Node), PatternError> {
        let at_start = self.peek() == Some(b'^');
        if at_start {
            self.at += 1;
        }
        let node = self.items()?;
        let at_end = self.peek() == Some(b'$');
        if at_end {
            self.at += 1;
        }
        Ok((at_start, at_end, node))
    }
}

fn emit(node: &Node, program: &mut Vec<Inst>, offset: usize) -> Result<(), PatternError> {
    let too_large = || PatternError {
        offset,
        message: "the pattern is too large; use smaller repeat counts".into(),
    };
    if program.len() > MAX_PROGRAM {
        return Err(too_large());
    }
    match node {
        Node::Base(set) => program.push(Inst::Base(*set)),
        Node::Concat(items) => {
            for item in items {
                emit(item, program, offset)?;
            }
        }
        Node::Alt(alternatives) => {
            let mut jumps = Vec::new();
            for (i, alternative) in alternatives.iter().enumerate() {
                if i + 1 < alternatives.len() {
                    let split = program.len();
                    program.push(Inst::Split(split + 1, 0));
                    emit(alternative, program, offset)?;
                    jumps.push(program.len());
                    program.push(Inst::Jump(0));
                    program[split] = Inst::Split(split + 1, program.len());
                } else {
                    emit(alternative, program, offset)?;
                }
            }
            let end = program.len();
            for jump in jumps {
                program[jump] = Inst::Jump(end);
            }
        }
        Node::Repeat(body, min, max) => {
            for _ in 0..*min {
                emit(body, program, offset)?;
            }
            match max {
                None => {
                    let split = program.len();
                    program.push(Inst::Split(split + 1, 0));
                    emit(body, program, offset)?;
                    program.push(Inst::Jump(split));
                    program[split] = Inst::Split(split + 1, program.len());
                }
                Some(max) => {
                    let mut splits = Vec::new();
                    for _ in *min..*max {
                        splits.push(program.len());
                        program.push(Inst::Split(program.len() + 1, 0));
                        emit(body, program, offset)?;
                    }
                    let end = program.len();
                    for split in splits {
                        program[split] = Inst::Split(split + 1, end);
                    }
                }
            }
        }
    }
    if program.len() > MAX_PROGRAM {
        return Err(too_large());
    }
    Ok(())
}

/// Adds the instruction `pc` and everything reachable from it without reading a base.
fn add_thread(program: &[Inst], seen: &mut [bool], list: &mut Vec<usize>, pc: usize) {
    let mut stack = vec![pc];
    while let Some(pc) = stack.pop() {
        if seen[pc] {
            continue;
        }
        seen[pc] = true;
        match program[pc] {
            Inst::Jump(to) => stack.push(to),
            Inst::Split(a, b) => {
                stack.push(b);
                stack.push(a);
            }
            Inst::Base(_) | Inst::Match => list.push(pc),
        }
    }
}

impl Branch {
    fn occurs_in(&self, seq: &[u8]) -> bool {
        let program = &self.program;
        let mut seen = vec![false; program.len()];
        let mut current = Vec::new();
        let mut next = Vec::new();
        for at in 0..=seq.len() {
            if at == 0 || !self.at_start {
                add_thread(program, &mut seen, &mut current, 0);
            }
            seen.fill(false);
            for &pc in &current {
                match program[pc] {
                    Inst::Match => {
                        if !self.at_end || at == seq.len() {
                            return true;
                        }
                    }
                    Inst::Base(set) => {
                        if at < seq.len() && set & base_bit(seq[at]) != 0 {
                            add_thread(program, &mut seen, &mut next, pc + 1);
                        }
                    }
                    Inst::Split(..) | Inst::Jump(_) => {}
                }
            }
            std::mem::swap(&mut current, &mut next);
            next.clear();
            // `seen` now marks the instructions of `current`: a new start thread added at the
            // next position is not duplicated.
        }
        false
    }
}

impl Pattern {
    pub fn parse(text: &str) -> Result<Pattern, PatternError> {
        let mut parser = Parser {
            text: text.as_bytes(),
            at: 0,
        };
        if text.is_empty() {
            return parser.error("an empty pattern matches every sequence");
        }
        let mut branches = Vec::new();
        loop {
            let offset = parser.at;
            let (at_start, at_end, node) = parser.branch()?;
            let mut program = Vec::new();
            emit(&node, &mut program, offset)?;
            program.push(Inst::Match);
            branches.push(Branch {
                at_start,
                at_end,
                program,
            });
            match parser.peek() {
                None => break,
                Some(b'|') => parser.at += 1,
                Some(b')') => return parser.error("this `)` has no `(`"),
                Some(_) => return parser.unexpected(),
            }
        }
        Ok(Pattern {
            source: text.to_string(),
            branches,
        })
    }

    /// The pattern as written.
    pub fn as_str(&self) -> &str {
        &self.source
    }

    /// `matches(s, pattern)`: whether a branch of the pattern occurs in `seq`.
    pub fn occurs_in(&self, seq: &[u8]) -> bool {
        self.branches.iter().any(|branch| branch.occurs_in(seq))
    }
}

/// `matches(s, pattern)` for a pattern used once; compile with [`Pattern::parse`] to reuse it.
pub fn matches(seq: &[u8], pattern: &str) -> Result<bool, PatternError> {
    Ok(Pattern::parse(pattern)?.occurs_in(seq))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn m(seq: &str, pattern: &str) -> bool {
        matches(seq.as_bytes(), pattern).unwrap()
    }

    #[test]
    fn spec_examples() {
        assert!(m("ACGGGGGT", "A{5}|T{5}|C{5}|G{5}"));
        assert!(!m("ACGGGGT", "A{5}|T{5}|C{5}|G{5}"));
        assert!(m("GCAT", "^S{2}"));
        assert!(!m("AGCT", "^S{2}"));
        assert!(m("TTCCAACGTACTGGAA", "CCAN{6}TGG"));
        assert!(m("ACGT", "^N{1,}$"));
        assert!(!m("ACNT", "^N{1,}$"));
        assert!(!m("ACRT", "^N{1,}$"));
        assert!(!m("", "^N{1,}$"));
        assert!(m("", "^N{0,}$"));
    }

    #[test]
    fn groups_repeats_anchors() {
        assert!(m("TTACACG", "(A|AC){2}G"));
        assert!(m("AACG", "(A|AC){2}G"));
        assert!(!m("ACG", "(A|AC){2}G"));
        assert!(m("GGT", "^A|T$"));
        assert!(m("AGG", "^A|T$"));
        assert!(!m("GAG", "^A|T$"));
        assert!(m("C", "(A{0,}){0,}C"));
        assert!(m("G", "K{0}"));
        assert!(m("AAC", "A{1,2}C"));
        assert!(!m("ACGT", "S{3,}"));
        assert!(m("ACGCGT", "S{3,}"));
        assert!(m("ACGT", "^(ACGT){1}$"));
        assert!(!m("ACGTA", "^(ACGT){1,2}$"));
    }

    #[test]
    fn errors() {
        for (pattern, offset) in [
            ("", 0),
            ("[GC]", 0),
            ("A|", 2),
            ("A$C", 2),
            ("A^C", 1),
            ("(A", 0),
            ("A)", 1),
            ("A{2", 3),
            ("A{3,2}", 1),
            ("A{}", 2),
            ("{2}", 0),
            ("(^A)", 1),
            ("(A$)", 2),
            ("a", 0),
            ("A+", 1),
            ("A{2}{3}", 4),
            ("A{99999}", 2),
            ("()", 1),
            ("^", 1),
        ] {
            let error = Pattern::parse(pattern).unwrap_err();
            assert_eq!(error.offset, offset, "{pattern}: {error}");
        }
        assert!(Pattern::parse("((((N{1000}){1000}){1000}){1000})").is_err());
    }
}
