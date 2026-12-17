//! Rewrites a 0.7.0 `exclude_patterns` regular expression as a UPL base pattern
//! (`compiler/spec/upl.md` section 9, `yaml-mapping.md` "Sequence patterns").

/// The result of rewriting one regular expression.
#[derive(Debug, Clone, PartialEq)]
pub enum Rewritten {
    /// A base pattern with the same matches on upper-case A/C/G/T sequences.
    Pattern(String),
    /// The pattern `N` (or `N+`): "contains an unknown base". Expressed by the caller as
    /// `require m` with `m = matches(s, "^N{1,}$")`.
    UnknownBase,
}

fn iupac(set: &[char]) -> Option<char> {
    let mut s: Vec<char> = set.to_vec();
    s.sort_unstable();
    s.dedup();
    let key: String = s.into_iter().collect();
    Some(match key.as_str() {
        "A" => 'A',
        "C" => 'C',
        "G" => 'G',
        "T" => 'T',
        "AG" => 'R',
        "CT" => 'Y',
        "CG" => 'S',
        "AT" => 'W',
        "GT" => 'K',
        "AC" => 'M',
        "CGT" => 'B',
        "AGT" => 'D',
        "ACT" => 'H',
        "ACG" => 'V',
        "ACGT" => 'N',
        _ => return None,
    })
}

struct Rx<'a> {
    chars: Vec<char>,
    pos: usize,
    src: &'a str,
}

type Res<T> = Result<T, String>;

impl Rx<'_> {
    fn peek(&self) -> Option<char> {
        self.chars.get(self.pos).copied()
    }

    fn eat(&mut self, c: char) -> bool {
        if self.peek() == Some(c) {
            self.pos += 1;
            true
        } else {
            false
        }
    }

    fn starts_with(&self, s: &str) -> bool {
        let rest: String = self.chars[self.pos..].iter().collect();
        rest.starts_with(s)
    }

    fn base(c: char) -> Res<char> {
        match c.to_ascii_uppercase() {
            b @ ('A' | 'C' | 'G' | 'T') => Ok(b),
            'U' => Ok('T'),
            'N' => Err(
                "a literal `N` matches an unknown base, which a base pattern cannot match \
                 (only the whole pattern `N` is rewritten)"
                    .into(),
            ),
            other if other.is_ascii_alphabetic() => Err(format!(
                "the literal `{other}` matches an ambiguity code in the sequence, which a base \
                 pattern cannot match"
            )),
            other => Err(format!("`{other}` is not supported in a base pattern")),
        }
    }

    fn class(&mut self) -> Res<char> {
        let negated = self.eat('^');
        let mut set = Vec::new();
        loop {
            match self.peek() {
                None => return Err("unterminated character class".into()),
                Some(']') => {
                    self.pos += 1;
                    break;
                }
                Some('-') => return Err("ranges in a character class are not supported".into()),
                Some('\\') => return Err("escapes are not supported".into()),
                Some(c) => {
                    self.pos += 1;
                    match c.to_ascii_uppercase() {
                        b @ ('A' | 'C' | 'G' | 'T') => set.push(b),
                        'U' => set.push('T'),
                        other => {
                            return Err(format!(
                                "character class member `{other}` is not one of A, C, G, T"
                            ))
                        }
                    }
                }
            }
        }
        if negated {
            set = "ACGT".chars().filter(|b| !set.contains(b)).collect();
        }
        iupac(&set).ok_or_else(|| "empty character class".to_string())
    }

    fn repeat(&mut self) -> Res<Option<String>> {
        let rep = match self.peek() {
            Some('*') => {
                self.pos += 1;
                "{0,}".to_string()
            }
            Some('+') => {
                self.pos += 1;
                "{1,}".to_string()
            }
            Some('?') => {
                self.pos += 1;
                "{0,1}".to_string()
            }
            Some('{') => {
                let close = self.chars[self.pos..]
                    .iter()
                    .position(|c| *c == '}')
                    .ok_or("unterminated `{`")?;
                let body: String = self.chars[self.pos + 1..self.pos + close].iter().collect();
                self.pos += close + 1;
                let ok = |s: &str| !s.is_empty() && s.chars().all(|c| c.is_ascii_digit());
                match body.split_once(',') {
                    None if ok(&body) => format!("{{{body}}}"),
                    Some((a, "")) if ok(a) => format!("{{{a},}}"),
                    Some(("", b)) if ok(b) => format!("{{0,{b}}}"),
                    Some((a, b)) if ok(a) && ok(b) => format!("{{{a},{b}}}"),
                    _ => return Err(format!("unsupported repeat `{{{body}}}`")),
                }
            }
            _ => return Ok(None),
        };
        if matches!(self.peek(), Some('?' | '+')) {
            return Err("lazy and possessive quantifiers are not supported".into());
        }
        Ok(Some(rep))
    }

    /// Items up to `|`, `)` or the end. `top` allows the end anchors.
    fn items(&mut self, top: bool) -> Res<String> {
        let mut out: Vec<(String, Option<String>)> = Vec::new();
        let mut prefix = String::new();
        let mut suffix = String::new();
        let mut first = true;
        while let Some(c) = self.peek() {
            if c == '|' || c == ')' {
                break;
            }
            if !suffix.is_empty() {
                return Err("`$` must end a branch".into());
            }
            self.pos += 1;
            let item = match c {
                '^' => {
                    if !(top && first) {
                        return Err("`^` is supported only at the start of a branch".into());
                    }
                    prefix.push('^');
                    if self.starts_with("(?!") {
                        // `^(?!x)`: the sequence does not start with x (one base).
                        self.pos += 3;
                        let b = self.peek().ok_or("unterminated lookahead")?;
                        self.pos += 1;
                        let base = if b == '[' {
                            self.class()?
                        } else {
                            Self::base(b)?
                        };
                        if !self.eat(')') {
                            return Err("only a single-base `(?!x)` is supported".into());
                        }
                        if !matches!(self.peek(), None | Some('|')) {
                            return Err(
                                "a lookahead followed by more pattern is not supported".into()
                            );
                        }
                        let rest: Vec<char> = "ACGT"
                            .chars()
                            .filter(|x| !expand(base).contains(x))
                            .collect();
                        let code = iupac(&rest).ok_or("lookahead excludes every base")?;
                        out.push((code.to_string(), None));
                    }
                    first = false;
                    continue;
                }
                '$' => {
                    if !top {
                        return Err("`$` inside a group is not supported".into());
                    }
                    suffix.push('$');
                    continue;
                }
                '.' => "N".to_string(),
                '[' => self.class()?.to_string(),
                '(' => {
                    if self.starts_with("?:") {
                        self.pos += 2;
                    } else if self.peek() == Some('?') {
                        return Err("lookaround and group flags are not supported".into());
                    }
                    let mut alts = vec![self.items(false)?];
                    while self.eat('|') {
                        alts.push(self.items(false)?);
                    }
                    if !self.eat(')') {
                        return Err("unterminated group".into());
                    }
                    if alts.iter().any(String::is_empty) {
                        return Err("an empty alternative in a group is not supported".into());
                    }
                    format!("({})", alts.join("|"))
                }
                '\\' => {
                    return Err("escapes and back-references are not supported".into());
                }
                '*' | '+' | '?' | '{' => return Err(format!("nothing to repeat before `{c}`")),
                other => Self::base(other)?.to_string(),
            };
            first = false;
            let rep = self.repeat()?;
            out.push((item, rep));
        }
        if out.is_empty() {
            return if top {
                Err("an empty pattern matches every sequence".into())
            } else {
                Ok(String::new())
            };
        }
        // Runs of four or more of one plain base become a repeat: AAAAA -> A{5}.
        let mut text = String::new();
        let mut i = 0;
        while i < out.len() {
            let (item, rep) = &out[i];
            let mut run = 1;
            if rep.is_none() && item.len() == 1 {
                while i + run < out.len() && out[i + run] == out[i] {
                    run += 1;
                }
            }
            if run >= 4 {
                text.push_str(&format!("{item}{{{run}}}"));
            } else {
                for _ in 0..run {
                    text.push_str(item);
                }
                if let Some(rep) = rep {
                    text.push_str(rep);
                }
            }
            i += run;
        }
        let _ = self.src;
        Ok(format!("{prefix}{text}{suffix}"))
    }
}

fn expand(code: char) -> Vec<char> {
    let s = match code {
        'A' => "A",
        'C' => "C",
        'G' => "G",
        'T' => "T",
        'R' => "AG",
        'Y' => "CT",
        'S' => "CG",
        'W' => "AT",
        'K' => "GT",
        'M' => "AC",
        'B' => "CGT",
        'D' => "AGT",
        'H' => "ACT",
        'V' => "ACG",
        _ => "ACGT",
    };
    s.chars().collect()
}

/// Rewrites one Python regular expression (matched case-insensitively by 0.7.0).
pub fn rewrite(regex: &str) -> Result<Rewritten, String> {
    if matches!(regex, "N" | "n" | "N+" | "n+" | "[Nn]" | "[N]" | "[n]") {
        return Ok(Rewritten::UnknownBase);
    }
    let mut rx = Rx {
        chars: regex.chars().collect(),
        pos: 0,
        src: regex,
    };
    let mut branches = vec![rx.items(true)?];
    while rx.eat('|') {
        branches.push(rx.items(true)?);
    }
    if rx.pos < rx.chars.len() {
        return Err("unbalanced `)`".into());
    }
    Ok(Rewritten::Pattern(branches.join("|")))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(s: &str) -> String {
        match rewrite(s).unwrap() {
            Rewritten::Pattern(p) => p,
            Rewritten::UnknownBase => "<N>".into(),
        }
    }

    #[test]
    fn mapping_table_patterns() {
        assert_eq!(p("AAAAA"), "A{5}");
        assert_eq!(p("CTCGAG"), "CTCGAG");
        assert_eq!(p("^[GC]{2}"), "^S{2}");
        assert_eq!(p("[GC]{2}$"), "S{2}$");
        assert_eq!(p("GCT[ACGT]AGC"), "GCTNAGC");
        assert_eq!(p("CCA[ACGT]{6}TGG"), "CCAN{6}TGG");
        assert_eq!(p("^[^A]*$"), "^B{0,}$");
        assert_eq!(p("^(?!G)"), "^H");
        assert_eq!(p("N"), "<N>");
        assert_eq!(p("a+c?|(?:GT){2,3}."), "A{1,}C{0,1}|(GT){2,3}N");
    }

    #[test]
    fn untranslatable_patterns() {
        for bad in [
            r"(A)\1", "A(?=C)", "A+?", "(^A)", "ANT", "[A-C]", "", "^(?!GG)", "AR",
        ] {
            assert!(rewrite(bad).is_err(), "{bad}");
        }
    }
}
