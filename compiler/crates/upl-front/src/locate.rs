//! Where a YAML key path is in the file.

use upl_migrate::yaml::{Node, Val};

/// A position in the YAML file: 1-based line and column of a key (or list item), and the
/// number of characters to underline.
#[derive(Debug, Clone, PartialEq)]
pub struct Place {
    pub line: usize,
    pub column: usize,
    pub width: usize,
}

/// 1-based column of the first character of a line that is not indentation or a list dash.
pub fn first_column(text: &str, line: usize) -> usize {
    let content = text.lines().nth(line.saturating_sub(1)).unwrap_or("");
    let rest = content.trim_start_matches([' ', '-']);
    content.chars().count() - rest.chars().count() + 1
}

fn at(text: &str, line: usize, word: &str) -> Place {
    let content = text.lines().nth(line.saturating_sub(1)).unwrap_or("");
    match content.find(word).filter(|_| !word.is_empty()) {
        Some(byte) => Place {
            line,
            column: content[..byte].chars().count() + 1,
            width: word.chars().count(),
        },
        None => Place {
            line,
            column: first_column(text, line),
            width: 1,
        },
    }
}

/// The place of the deepest part of `path` (dotted keys, `[i]` list indexes) that the file
/// has. The paths of the translation leave out `parts` between a probe and its part
/// (`probes.p.bind`), name a target by its name (`targets.GAPDH`) and may end in a word that
/// is not a key (`post_process.filters.tm.condition`); all resolve to the nearest key.
pub fn locate(root: &Node, text: &str, path: &str) -> Option<Place> {
    let mut node = root;
    let mut rest = path;
    let mut found: Option<Place> = None;
    while !rest.is_empty() {
        let rest_now = rest.trim_start_matches('.');
        match &node.val {
            Val::Map(entries) => {
                // The longest key that starts the rest of the path (keys may hold dots).
                let hit = entries
                    .iter()
                    .rev()
                    .filter(|(k, _)| {
                        let key = k.key_text();
                        !key.is_empty()
                            && rest_now.strip_prefix(key.as_str()).is_some_and(|after| {
                                after.is_empty() || after.starts_with(['.', '['])
                            })
                    })
                    .max_by_key(|(k, _)| k.key_text().len());
                match hit {
                    Some((k, v)) => {
                        let key = k.key_text();
                        found = Some(at(text, k.line, &key));
                        rest = &rest_now[key.len()..];
                        node = v;
                    }
                    None => match entries.iter().find(|(k, _)| k.key_text() == "parts") {
                        Some((_, parts)) => node = parts,
                        None => break,
                    },
                }
            }
            Val::Seq(items) => {
                let index = rest_now
                    .strip_prefix('[')
                    .and_then(|r| r.split_once(']'))
                    .and_then(|(i, after)| Some((i.parse::<usize>().ok()?, after)));
                if let Some((i, after)) = index {
                    let Some(item) = items.get(i) else { break };
                    found = Some(Place {
                        line: item.line,
                        column: first_column(text, item.line),
                        width: 1,
                    });
                    rest = after;
                    node = item;
                    continue;
                }
                // A list item named by its text (`targets.GAPDH`) or by its single key.
                let name = rest_now;
                let hit = items.iter().find(|item| match &item.val {
                    Val::Map(m) => m.iter().any(|(k, _)| k.key_text() == name),
                    Val::Seq(_) => false,
                    _ => item.key_text() == name,
                });
                match hit {
                    Some(item) => found = Some(at(text, item.line, name)),
                    None => break,
                }
                break;
            }
            _ => break,
        }
    }
    found
}
