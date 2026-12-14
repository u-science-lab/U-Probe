//! Signature strings as exchanged in the handshake and written in `extern` blocks.

use serde::Serialize;

/// Whether a function is a measurement or a selection step.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Kind {
    Measure,
    Step,
}

impl Kind {
    pub fn as_str(self) -> &'static str {
        match self {
            Kind::Measure => "measure",
            Kind::Step => "step",
        }
    }
}

/// The parts of a signature string the client needs.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Signature {
    pub kind: Kind,
    pub name: String,
    /// Return type of a measurement (`int`, `float`, `bool` or a unit); `None` for a step.
    pub returns: Option<String>,
    /// Flags as written (`heavy`, `reference`, `per_target`).
    pub flags: Vec<String>,
    /// The normal form of the whole string (see [`normalize_signature`]).
    pub normal: String,
}

impl Signature {
    pub fn has_flag(&self, flag: &str) -> bool {
        self.flags.iter().any(|f| f == flag)
    }
}

fn is_word(c: char) -> bool {
    c.is_ascii_alphanumeric() || c == '_'
}

fn is_ident(s: &str) -> bool {
    let mut chars = s.chars();
    matches!(chars.next(), Some(c) if c.is_ascii_alphabetic() || c == '_') && chars.all(is_word)
}

/// The normal form of a signature: every whitespace run becomes one space, the ends are
/// trimmed, and each space that is not between two word characters (`[A-Za-z0-9_]`) is
/// deleted. Two signatures are equal when their normal forms are equal.
pub fn normalize_signature(text: &str) -> String {
    let collapsed: Vec<char> = text
        .split_whitespace()
        .collect::<Vec<_>>()
        .join(" ")
        .chars()
        .collect();
    let mut out = String::with_capacity(collapsed.len());
    for (i, &c) in collapsed.iter().enumerate() {
        if c == ' ' {
            let before = i.checked_sub(1).map(|j| collapsed[j]);
            let after = collapsed.get(i + 1).copied();
            if !(before.is_some_and(is_word) && after.is_some_and(is_word)) {
                continue;
            }
        }
        out.push(c);
    }
    out
}

/// Parse a signature string (any spacing). `None` when it is not of the form
/// `measure NAME(…) -> RET flags` or `step NAME(…) flags`.
pub fn parse_signature(text: &str) -> Option<Signature> {
    let normal = normalize_signature(text);
    let (kind_word, rest) = normal.split_once(' ')?;
    let kind = match kind_word {
        "measure" => Kind::Measure,
        "step" => Kind::Step,
        _ => return None,
    };
    let open = rest.find('(')?;
    let close = rest.find(')')?;
    if close < open {
        return None;
    }
    let name = &rest[..open];
    if !is_ident(name) {
        return None;
    }
    let tail = &rest[close + 1..];
    let (returns, flag_text) = match kind {
        Kind::Measure => {
            let tail = tail.strip_prefix("->")?;
            let mut words = tail.splitn(2, ' ');
            let returns = words.next().filter(|r| !r.is_empty())?;
            (Some(returns.to_string()), words.next().unwrap_or(""))
        }
        Kind::Step => (None, tail),
    };
    let flags: Vec<String> = flag_text.split_whitespace().map(str::to_string).collect();
    if flags
        .iter()
        .any(|f| !matches!(f.as_str(), "heavy" | "reference" | "per_target"))
    {
        return None;
    }
    Some(Signature {
        kind,
        name: name.to_string(),
        returns,
        flags,
        normal,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normalize_collapses_and_trims() {
        assert_eq!(
            normalize_signature("  measure   gc_skew( s :\tseq )  ->  float \n"),
            "measure gc_skew(s:seq)->float"
        );
    }

    #[test]
    fn normalize_keeps_spaces_between_words() {
        assert_eq!(
            normalize_signature("measure f(w: nt = 2 nt, t: C = 37 C) -> kcal/mol heavy reference"),
            "measure f(w:nt=2 nt,t:C=37 C)->kcal/mol heavy reference"
        );
    }

    #[test]
    fn normalize_word_sets_and_steps() {
        assert_eq!(
            normalize_signature("measure f(m: dna|rna = dna) -> int"),
            normalize_signature("measure f(m: dna | rna=dna)->int")
        );
        assert_eq!(
            normalize_signature("step    thin(by: measure, n: int) per_target"),
            "step thin(by:measure,n:int)per_target"
        );
    }

    #[test]
    fn normalize_distinguishes_real_differences() {
        assert_ne!(
            normalize_signature("measure f(s: seq) -> float"),
            normalize_signature("measure f(s: seq) -> int")
        );
        assert_ne!(
            normalize_signature("measure f(t: C = 37 C) -> float"),
            normalize_signature("measure f(t: C = 3 7 C) -> float")
        );
        assert_eq!(normalize_signature(""), "");
        assert_eq!(normalize_signature(" \t "), "");
    }

    #[test]
    fn parse_measure_and_step() {
        let m =
            parse_signature("measure pair_score(a: seq, b: seq, window: nt = 2 nt) -> int heavy")
                .unwrap();
        assert_eq!(m.kind, Kind::Measure);
        assert_eq!(m.name, "pair_score");
        assert_eq!(m.returns.as_deref(), Some("int"));
        assert_eq!(m.flags, ["heavy"]);

        let u = parse_signature("measure dg(a: seq) -> kcal/mol heavy reference").unwrap();
        assert_eq!(u.returns.as_deref(), Some("kcal/mol"));
        assert!(u.has_flag("reference"));

        let s = parse_signature("step    thin(by: measure, n: int) reference per_target").unwrap();
        assert_eq!(s.kind, Kind::Step);
        assert_eq!(s.name, "thin");
        assert_eq!(s.returns, None);
        assert_eq!(s.flags, ["reference", "per_target"]);

        let e = parse_signature("step all()").unwrap();
        assert!(e.flags.is_empty());
    }

    #[test]
    fn parse_rejects_malformed() {
        for bad in [
            "",
            "measure",
            "function f() -> int",
            "measure f() int",
            "measure f() ->",
            "measure 1f() -> int",
            "step f() sometimes",
            "step f",
        ] {
            assert!(parse_signature(bad).is_none(), "{bad:?}");
        }
    }
}
