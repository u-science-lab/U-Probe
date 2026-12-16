//! The cache of external measurement results during a run (`spec/extern.md` section 7): which
//! items of a measurement are already known, storing what the plugin answers, and the counts
//! for `timings.json` and the run log. Keys and files are in `upl_plugin::cache`.
//!
//! The cache never changes a result: a hit is the value and the details the plugin gave for
//! the same key before. Its counts and warnings stay out of `summary.json` and the lock file.

use serde_json::{json, Map, Value as Json};
use std::collections::HashMap;
use std::path::Path;
use upl_plan::External;
use upl_plugin::cache::{plugin_identity, Cached, Key, Loaded, Scope, Store};
use upl_plugin::{Entry, MeasureBatch};

/// The cache directory cannot be created or written; the run goes on without the cache.
pub const NOTE_CACHE_UNAVAILABLE: &str = "W0770";
/// Results could not be written to the cache; nothing more is written in this run.
pub const NOTE_CACHE_WRITE: &str = "W0771";

/// The codes of the cache with their one-line titles.
pub const CODES: &[(&str, &str)] = &[
    (
        NOTE_CACHE_UNAVAILABLE,
        "the plugin result cache cannot be used",
    ),
    (
        NOTE_CACHE_WRITE,
        "plugin results could not be written to the cache",
    ),
];

/// Cache use of one external measurement.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Use {
    pub measure: String,
    pub plugin: String,
    pub function: String,
    /// Distinct argument tuples of the measurement.
    pub items: usize,
    pub hits: usize,
    pub misses: usize,
    /// `measure` requests sent to the plugin.
    pub plugin_calls: usize,
    /// Results written to the cache.
    pub stored: usize,
}

impl Use {
    /// The counts, for a step of `timings.json`.
    pub fn json(&self) -> Json {
        json!({
            "items": self.items, "hits": self.hits, "misses": self.misses,
            "plugin_calls": self.plugin_calls, "stored": self.stored,
        })
    }

    /// The line of the run log.
    pub fn line(&self) -> String {
        format!(
            "plugin cache: {} item(s), {} hit(s), {} miss(es), {} plugin call(s)",
            self.items, self.hits, self.misses, self.plugin_calls
        )
    }
}

/// The cache of one run.
#[derive(Default)]
pub struct Cache {
    store: Option<Store>,
    /// Stop writing after the first failure.
    read_only: bool,
    identities: HashMap<String, Json>,
    reference: Option<Json>,
    /// `(code, message)`, reported as warnings of the run (not of the summary).
    pub warnings: Vec<(&'static str, String)>,
    uses: Vec<Use>,
    last: Option<Use>,
}

/// One measurement against the cache: what was found, and where new results go.
pub struct Lookup {
    scope: Option<Scope>,
    loaded: Loaded,
    keys: Vec<Key>,
    /// Per item of the measurement: its cached result.
    pub hits: Vec<Option<Cached>>,
    used: Use,
}

impl Cache {
    /// Records the identity of a bound plugin: its registry entry and the version it reported.
    pub fn register(&mut self, entry: &Entry, version: &str) {
        self.identities
            .insert(entry.name.clone(), plugin_identity(entry, version));
    }

    /// Opens the store at `dir`. `None`: the cache is off. A directory that cannot be
    /// created or written is a warning, and the run goes on without the cache.
    pub fn open(&mut self, dir: Option<&Path>) {
        let Some(dir) = dir else { return };
        match Store::open(dir) {
            Ok(store) => self.store = Some(store),
            Err(e) => self.warnings.push((
                NOTE_CACHE_UNAVAILABLE,
                format!(
                    "the plugin result cache `{}` cannot be created or written ({e}); this run \
                     does not use the cache",
                    dir.display()
                ),
            )),
        }
    }

    /// The identity of the bound reference (`fasta` and `gtf` records of the lock file,
    /// without their paths), for functions with the flag `reference`.
    pub fn set_reference(&mut self, lock_reference: &Json) {
        let mut identity = Map::new();
        for file in ["fasta", "gtf"] {
            let mut record = lock_reference[file].clone();
            if let Some(o) = record.as_object_mut() {
                o.remove("path");
            }
            identity.insert(file.into(), record);
        }
        self.reference = Some(Json::Object(identity));
    }

    pub fn enabled(&self) -> bool {
        self.store.is_some()
    }

    /// Looks the items of a measurement up. `items`: the wire items (`k` and the sequences);
    /// `args`: the batch arguments as sent. `valid`: whether a stored value has the declared
    /// type; one that has not is a miss.
    pub fn lookup(
        &self,
        measure: &str,
        x: &External,
        needs_reference: bool,
        args: &Map<String, Json>,
        items: &[Json],
        valid: &dyn Fn(&Json) -> bool,
    ) -> Lookup {
        let mut lookup = Lookup {
            scope: None,
            loaded: Loaded::default(),
            keys: Vec::new(),
            hits: vec![None; items.len()],
            used: Use {
                measure: measure.to_string(),
                plugin: x.plugin.clone(),
                function: x.function.clone(),
                items: items.len(),
                ..Use::default()
            },
        };
        let reference = match (needs_reference, &self.reference) {
            (false, _) => Some(None),
            (true, Some(r)) => Some(Some(r)),
            // Nothing identifies the reference: such results are not cached.
            (true, None) => None,
        };
        if let (Some(store), Some(identity), Some(reference)) =
            (&self.store, self.identities.get(&x.plugin), reference)
        {
            let scope = Scope::new(identity, &x.function, &x.signature, args, reference);
            lookup.loaded = store.load(&scope);
            lookup.keys = items.iter().map(|item| scope.item_key(item)).collect();
            for (hit, key) in lookup.hits.iter_mut().zip(&lookup.keys) {
                *hit = lookup
                    .loaded
                    .entries
                    .get(key)
                    .filter(|c| valid(&c.value))
                    .cloned();
            }
            lookup.scope = Some(scope);
        }
        lookup.used.hits = lookup.hits.iter().flatten().count();
        lookup.used.misses = items.len() - lookup.used.hits;
        lookup
    }

    /// Stores the answer to one request: `sent[i]` is the index (in the measurement's items)
    /// of the i-th item of the request. Item errors are not stored. The shard is written and
    /// renamed after the plugin has answered; no lock is held at any time.
    pub fn store(&mut self, lookup: &mut Lookup, sent: &[usize], answer: &MeasureBatch) {
        lookup.used.plugin_calls += 1;
        let (Some(store), Some(scope), false) = (&self.store, &lookup.scope, self.read_only) else {
            return;
        };
        let entries: Vec<(Key, Cached)> = sent
            .iter()
            .zip(&answer.results)
            .filter_map(|(&item, result)| {
                let value = result.as_ref().ok()?.clone();
                let details = answer.details.get(&(item as i64)).cloned();
                Some((lookup.keys[item], Cached { value, details }))
            })
            .collect();
        let count = entries.len();
        match store.append(scope, &mut lookup.loaded, entries) {
            Ok(()) => lookup.used.stored += count,
            Err(e) => {
                self.read_only = true;
                self.warnings.push((
                    NOTE_CACHE_WRITE,
                    format!(
                        "results of `{}.{}` could not be written to the plugin result cache \
                         `{}` ({e}); nothing more is written to it in this run",
                        lookup.used.plugin,
                        lookup.used.function,
                        store.root().display()
                    ),
                ));
            }
        }
    }

    /// Ends a measurement: merges its shards when there are many, and keeps the counts.
    pub fn finish(&mut self, mut lookup: Lookup) {
        if let (Some(store), Some(scope), false) = (&self.store, &lookup.scope, self.read_only) {
            // A failed merge leaves the shards as they were.
            let _ = store.compact(scope, &mut lookup.loaded);
        }
        self.uses.push(lookup.used.clone());
        self.last = Some(lookup.used);
    }

    /// The counts of the measurement that just ran, once.
    pub fn take_last(&mut self) -> Option<Use> {
        self.last.take()
    }

    /// The object `plugin_cache` of `timings.json`; `Null` when no external measurement ran.
    pub fn report(&self) -> Json {
        if self.uses.is_empty() {
            return Json::Null;
        }
        let total = |f: fn(&Use) -> usize| self.uses.iter().map(f).sum::<usize>();
        json!({
            "enabled": self.enabled(),
            "dir": self.store.as_ref().map(|s| s.root().display().to_string()),
            "items": total(|u| u.items),
            "hits": total(|u| u.hits),
            "misses": total(|u| u.misses),
            "plugin_calls": total(|u| u.plugin_calls),
            "stored": total(|u| u.stored),
            "measures": self.uses.iter().map(|u| {
                let mut entry = u.json();
                entry["measure"] = json!(u.measure);
                entry["plugin"] = json!(u.plugin);
                entry["function"] = json!(u.function);
                entry
            }).collect::<Vec<_>>(),
        })
    }
}
