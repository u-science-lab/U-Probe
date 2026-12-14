//! Parser of the 0.7.0 probe expression language (`uprobe/core/gen/expression.py`): the small
//! Python subset of string and integer literals, names and dotted names, subscripts and slices,
//! `+`, `%`, unary `-` and `rc(...)`.

#[derive(Debug, Clone, PartialEq)]
pub enum Py {
    /// A name or a dotted part name (`circle_probe.part2.barcode2`).
    Name(String),
    Int(i64),
    Str(String),
    Index(Box<Py>, Box<Py>),
    Slice(Box<Py>, [Option<Box<Py>>; 3]),
    Add(Box<Py>, Box<Py>),
    Mod(Box<Py>, Box<Py>),
    Neg(Box<Py>),
    Call(String, Box<Py>),
}

#[derive(Debug, Clone, PartialEq)]
enum Tok {
    Name(String),
    Int(i64),
    Str(String),
    Op(char),
}

fn lex(src: &str) -> Result<Vec<Tok>, String> {
    let chars: Vec<char> = src.chars().collect();
    let mut i = 0;
    let mut out = Vec::new();
    while i < chars.len() {
        let c = chars[i];
        if c.is_whitespace() {
            i += 1;
        } else if c.is_ascii_alphabetic() || c == '_' {
            let start = i;
            while i < chars.len() && (chars[i].is_ascii_alphanumeric() || chars[i] == '_') {
                i += 1;
            }
            out.push(Tok::Name(chars[start..i].iter().collect()));
        } else if c.is_ascii_digit() {
            let start = i;
            while i < chars.len() && (chars[i].is_ascii_digit() || chars[i] == '_') {
                i += 1;
            }
            if i < chars.len() && (chars[i] == '.' || chars[i].is_ascii_alphabetic()) {
                return Err("only string and integer literals are allowed".into());
            }
            let text: String = chars[start..i].iter().filter(|c| **c != '_').collect();
            out.push(Tok::Int(text.parse().map_err(|_| "integer too large")?));
        } else if c == '\'' || c == '"' {
            let mut text = String::new();
            i += 1;
            loop {
                match chars.get(i) {
                    None => return Err("unterminated string literal".into()),
                    Some(q) if *q == c => break,
                    Some('\\') => {
                        i += 1;
                        match chars.get(i) {
                            Some(e @ ('\\' | '\'' | '"')) => text.push(*e),
                            _ => return Err("unsupported escape in a string literal".into()),
                        }
                    }
                    Some(other) => text.push(*other),
                }
                i += 1;
            }
            i += 1;
            out.push(Tok::Str(text));
        } else if "[]():+-%.,*/|&^~<>=!@{}".contains(c) {
            out.push(Tok::Op(c));
            i += 1;
        } else {
            return Err(format!("unexpected character `{c}`"));
        }
    }
    Ok(out)
}

struct P {
    toks: Vec<Tok>,
    pos: usize,
}

impl P {
    fn peek(&self) -> Option<&Tok> {
        self.toks.get(self.pos)
    }

    fn eat(&mut self, c: char) -> bool {
        if self.peek() == Some(&Tok::Op(c)) {
            self.pos += 1;
            true
        } else {
            false
        }
    }

    fn expect(&mut self, c: char) -> Result<(), String> {
        if self.eat(c) {
            Ok(())
        } else {
            Err(format!("expected `{c}`"))
        }
    }

    fn expr(&mut self) -> Result<Py, String> {
        let mut left = self.term()?;
        loop {
            if self.eat('+') {
                left = Py::Add(Box::new(left), Box::new(self.term()?));
            } else if self.peek() == Some(&Tok::Op('-')) {
                return Err("operator '-' is not allowed (only '+' and '%')".into());
            } else {
                return Ok(left);
            }
        }
    }

    fn term(&mut self) -> Result<Py, String> {
        let mut left = self.unary()?;
        loop {
            if self.eat('%') {
                left = Py::Mod(Box::new(left), Box::new(self.unary()?));
            } else if let Some(Tok::Op(c @ ('*' | '/' | '@'))) = self.peek() {
                return Err(format!("operator '{c}' is not allowed (only '+' and '%')"));
            } else {
                return Ok(left);
            }
        }
    }

    fn unary(&mut self) -> Result<Py, String> {
        if self.eat('-') {
            return Ok(Py::Neg(Box::new(self.unary()?)));
        }
        if self.peek() == Some(&Tok::Op('+')) {
            return Err("operator 'unary +' is not allowed".into());
        }
        self.postfix()
    }

    fn postfix(&mut self) -> Result<Py, String> {
        let mut node = match self.toks.get(self.pos).cloned() {
            Some(Tok::Name(n)) => {
                self.pos += 1;
                Py::Name(n)
            }
            Some(Tok::Int(i)) => {
                self.pos += 1;
                Py::Int(i)
            }
            Some(Tok::Str(s)) => {
                self.pos += 1;
                Py::Str(s)
            }
            Some(Tok::Op('(')) => {
                self.pos += 1;
                let inner = self.expr()?;
                if self.peek() == Some(&Tok::Op(',')) {
                    return Err("tuple is not allowed".into());
                }
                self.expect(')')?;
                inner
            }
            Some(Tok::Op('[')) => return Err("list literal is not allowed".into()),
            Some(Tok::Op('{')) => return Err("dict literal is not allowed".into()),
            Some(Tok::Op(c)) => return Err(format!("unexpected `{c}`")),
            None => return Err("unexpected end of the expression".into()),
        };
        loop {
            if self.eat('.') {
                let Some(Tok::Name(attr)) = self.toks.get(self.pos).cloned() else {
                    return Err("expected a name after `.`".into());
                };
                self.pos += 1;
                match node {
                    Py::Name(base) => node = Py::Name(format!("{base}.{attr}")),
                    _ => return Err("attribute access is not allowed".into()),
                }
            } else if self.eat('(') {
                let Py::Name(func) = &node else {
                    return Err("method or attribute call is not allowed".into());
                };
                if func != "rc" {
                    return Err(format!(
                        "call to '{func}()' is not allowed (allowed functions: rc())"
                    ));
                }
                let arg = self.expr()?;
                if !self.eat(')') {
                    return Err("rc() takes exactly one positional argument".into());
                }
                node = Py::Call("rc".into(), Box::new(arg));
            } else if self.eat('[') {
                let mut bounds: [Option<Box<Py>>; 3] = [None, None, None];
                let mut slot = 0;
                let mut is_slice = false;
                loop {
                    if self.eat(':') {
                        is_slice = true;
                        slot += 1;
                        if slot > 2 {
                            return Err("too many `:` in a slice".into());
                        }
                    } else if self.eat(']') {
                        break;
                    } else {
                        if bounds[slot].is_some() {
                            return Err("expected `]`".into());
                        }
                        bounds[slot] = Some(Box::new(self.expr()?));
                    }
                }
                node = if is_slice {
                    Py::Slice(Box::new(node), bounds)
                } else {
                    let [key, _, _] = bounds;
                    Py::Index(Box::new(node), key.ok_or("empty subscript")?)
                };
            } else {
                return Ok(node);
            }
        }
    }
}

/// Parses an expression; the error is a short reason in the words of 0.7.0.
pub fn parse(src: &str) -> Result<Py, String> {
    let mut p = P {
        toks: lex(src.trim())?,
        pos: 0,
    };
    let node = p.expr()?;
    match p.peek() {
        None => Ok(node),
        Some(Tok::Op(c)) => Err(format!("unexpected `{c}`")),
        Some(_) => Err("unexpected token after the expression".into()),
    }
}

/// The names and dotted names an expression reads (`rc` is not a name).
pub fn names(node: &Py, out: &mut Vec<String>) {
    match node {
        Py::Name(n) => {
            if !out.contains(n) {
                out.push(n.clone());
            }
        }
        Py::Int(_) | Py::Str(_) => {}
        Py::Index(a, b) | Py::Add(a, b) | Py::Mod(a, b) => {
            names(a, out);
            names(b, out);
        }
        Py::Slice(a, bounds) => {
            names(a, out);
            for b in bounds.iter().flatten() {
                names(b, out);
            }
        }
        Py::Neg(a) | Py::Call(_, a) => names(a, out),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_the_documented_forms() {
        assert!(matches!(
            parse("rc(target_region[0:13])").unwrap(),
            Py::Call(..)
        ));
        assert!(matches!(
            parse("encoding[target]['readouts'][(probe_index + 1) % 4]").unwrap(),
            Py::Index(..)
        ));
        assert_eq!(
            parse("circle_probe.part2.barcode2").unwrap(),
            Py::Name("circle_probe.part2.barcode2".into())
        );
        assert!(matches!(
            parse("target_region[::-1]").unwrap(),
            Py::Slice(..)
        ));
        assert!(matches!(parse("'AC' + \"GT\"").unwrap(), Py::Add(..)));
        let mut n = Vec::new();
        names(&parse("rc(a.b) + encoding[target]['x']").unwrap(), &mut n);
        assert_eq!(n, ["a.b", "encoding", "target"]);
    }

    #[test]
    fn rejects_what_python_rejects() {
        for bad in [
            "a - b",
            "a * 2",
            "len(a)",
            "a.upper()",
            "[1, 2]",
            "1.5",
            "a[",
            "a b",
        ] {
            assert!(parse(bad).is_err(), "{bad}");
        }
    }
}
