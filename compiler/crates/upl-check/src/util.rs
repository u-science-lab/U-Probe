//! Nearest-name suggestions and the base-pattern grammar of `matches`.

/// Levenshtein distance over bytes (names are ASCII in practice).
pub fn edit_distance(a: &str, b: &str) -> usize {
    let (a, b) = (a.as_bytes(), b.as_bytes());
    let mut row: Vec<usize> = (0..=b.len()).collect();
    for (i, ca) in a.iter().enumerate() {
        let mut diagonal = row[0];
        row[0] = i + 1;
        for (j, cb) in b.iter().enumerate() {
            let substitute = diagonal + usize::from(ca != cb);
            diagonal = row[j + 1];
            row[j + 1] = substitute.min(row[j] + 1).min(diagonal + 1);
        }
    }
    row[b.len()]
}

/// The one candidate close to `name`: within a third of its length (at least 1, at most 3) and
/// strictly closer than every other candidate. Case-only differences always count as close.
pub fn suggest<'a>(name: &str, candidates: &[&'a str]) -> Option<&'a str> {
    let limit = (name.len() / 3).clamp(1, 3);
    let mut best: Option<(usize, &str)> = None;
    let mut tie = false;
    for &c in candidates {
        if c == name {
            continue;
        }
        let d = if c.eq_ignore_ascii_case(name) {
            0
        } else {
            edit_distance(name, c)
        };
        if d > limit {
            continue;
        }
        match best {
            Some((b, _)) if d > b => {}
            Some((b, other)) if d == b => tie = tie || other != c,
            _ => {
                best = Some((d, c));
                tie = false;
            }
        }
    }
    best.filter(|_| !tie).map(|(_, c)| c)
}

/// A base-pattern error: byte range inside the pattern text.
#[derive(Debug, PartialEq, Eq)]
pub struct PatternError {
    pub start: usize,
    pub end: usize,
    /// Repeat bounds `{n,m}` with `n > m`.
    pub reversed: bool,
    pub message: String,
}

struct Pattern<'a> {
    s: &'a [u8],
    i: usize,
}

type PResult = Result<(), PatternError>;

impl Pattern<'_> {
    fn err(&self, start: usize, end: usize, message: impl Into<String>) -> PatternError {
        PatternError {
            start,
            end: end.max(start + 1).min(self.s.len().max(start)),
            reversed: false,
            message: message.into(),
        }
    }

    fn peek(&self) -> Option<u8> {
        self.s.get(self.i).copied()
    }

    /// `Items { "|" Items }`; at top level each alternative may carry `^` and `$`.
    fn alternatives(&mut self, depth: usize) -> PResult {
        loop {
            if depth == 0 && self.peek() == Some(b'^') {
                self.i += 1;
            }
            let mut items = 0;
            while let Some(c) = self.peek() {
                match c {
                    b'|' | b')' | b'$' => break,
                    _ => self.item(depth)?,
                }
                items += 1;
            }
            if items == 0 {
                return Err(self.err(self.i, self.i + 1, "a base or a group is expected here"));
            }
            if self.peek() == Some(b'$') {
                if depth > 0 {
                    return Err(self.err(
                        self.i,
                        self.i + 1,
                        "`$` is allowed only at the end of a branch",
                    ));
                }
                self.i += 1;
                if !matches!(self.peek(), None | Some(b'|')) {
                    return Err(self.err(self.i, self.i + 1, "`$` must end the branch"));
                }
            }
            if self.peek() == Some(b'|') {
                self.i += 1;
            } else {
                return Ok(());
            }
        }
    }

    fn item(&mut self, depth: usize) -> PResult {
        let start = self.i;
        match self.peek() {
            Some(b'(') => {
                if depth >= 32 {
                    return Err(self.err(start, start + 1, "groups are nested too deeply"));
                }
                self.i += 1;
                self.alternatives(depth + 1)?;
                if self.peek() != Some(b')') {
                    return Err(self.err(start, start + 1, "this `(` is never closed"));
                }
                self.i += 1;
            }
            Some(c) if b"ACGTRYSWKMBDHVN".contains(&c) => self.i += 1,
            Some(b'^') => {
                return Err(self.err(
                    start,
                    start + 1,
                    "`^` is allowed only at the start of a branch",
                ))
            }
            Some(c) => {
                let width = std::str::from_utf8(&self.s[start..])
                    .ok()
                    .and_then(|t| t.chars().next())
                    .map_or(1, char::len_utf8);
                let hint = if matches!(c, b'[' | b'.' | b'*' | b'+' | b'?' | b'\\') {
                    " (base patterns are not regular expressions)"
                } else if c == b'U' || c.is_ascii_lowercase() {
                    " (use upper-case IUPAC DNA codes)"
                } else {
                    ""
                };
                let found = String::from_utf8_lossy(&self.s[start..start + width]).into_owned();
                return Err(self.err(
                    start,
                    start + width,
                    format!("`{found}` is not a base code{hint}"),
                ));
            }
            None => return Err(self.err(start, start + 1, "a base or a group is expected here")),
        }
        if self.peek() == Some(b'{') {
            self.repeat()?;
        }
        Ok(())
    }

    fn int(&mut self) -> Option<u64> {
        let start = self.i;
        while self.peek().is_some_and(|c| c.is_ascii_digit()) {
            self.i += 1;
        }
        std::str::from_utf8(&self.s[start..self.i])
            .ok()?
            .parse()
            .ok()
    }

    fn repeat(&mut self) -> PResult {
        let start = self.i;
        self.i += 1;
        let bad = |p: &Self| p.err(start, p.i + 1, "a repeat is `{n}`, `{n,}` or `{n,m}`");
        let n = self.int().ok_or_else(|| bad(self))?;
        let mut m = Some(n);
        if self.peek() == Some(b',') {
            self.i += 1;
            m = if self.peek() == Some(b'}') {
                None
            } else {
                Some(self.int().ok_or_else(|| bad(self))?)
            };
        }
        if self.peek() != Some(b'}') {
            return Err(bad(self));
        }
        self.i += 1;
        if m.is_some_and(|m| m < n) {
            return Err(PatternError {
                reversed: true,
                ..self.err(start, self.i, "the repeat bounds are reversed")
            });
        }
        Ok(())
    }
}

/// Checks a base pattern against the grammar of `upl.md` section 9.
pub fn check_pattern(text: &str) -> Result<(), PatternError> {
    let mut p = Pattern {
        s: text.as_bytes(),
        i: 0,
    };
    if text.is_empty() {
        return Err(PatternError {
            start: 0,
            end: 0,
            reversed: false,
            message: "the pattern is empty".into(),
        });
    }
    p.alternatives(0)?;
    match p.peek() {
        None => Ok(()),
        Some(b')') => Err(p.err(p.i, p.i + 1, "this `)` closes nothing")),
        Some(_) => Err(p.err(p.i, p.i + 1, "unexpected character")),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn distance_and_suggestions() {
        assert_eq!(edit_distance("kitten", "sitting"), 3);
        assert_eq!(
            suggest("targt_gc", &["target_gc", "probe_tm"]),
            Some("target_gc")
        );
        assert_eq!(suggest("tm3", &["tm1", "tm2"]), None);
        assert_eq!(suggest("Sense", &["sense", "antisense"]), Some("sense"));
        assert_eq!(suggest("zzz", &["target_gc"]), None);
    }

    #[test]
    fn patterns() {
        for ok in [
            "A{5}|T{5}|C{5}|G{5}",
            "^S{2}",
            "CCAN{6}TGG",
            "^N{1,}$",
            "(AC|G){2,3}T",
            "^A$|^(GG(C|T)){0,}",
        ] {
            assert_eq!(check_pattern(ok), Ok(()), "{ok}");
        }
        for (bad, at) in [
            ("A{5", 1),
            ("[AC]", 0),
            ("A|", 2),
            ("(A", 0),
            ("A)", 1),
            ("A$C", 2),
            ("a", 0),
            ("A^", 1),
            ("", 0),
            ("A{,3}", 1),
        ] {
            let e = check_pattern(bad).unwrap_err();
            assert_eq!((e.start, e.reversed), (at, false), "{bad}: {e:?}");
        }
        let e = check_pattern("AC{3,2}").unwrap_err();
        assert!(e.reversed);
        assert_eq!((e.start, e.end), (2, 7));
    }
}
