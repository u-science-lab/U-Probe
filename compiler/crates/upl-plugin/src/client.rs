//! The wire-protocol client: one child process, JSON lines, every answer validated.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{BufRead, BufReader, Read, Write};
use std::process::{Child, Command, ExitStatus, Stdio};
use std::sync::mpsc::{self, Receiver, RecvTimeoutError, Sender};
use std::thread;
use std::time::{Duration, Instant};

use serde::{Deserialize, Serialize};
use serde_json::{Map, Value};

use crate::error::{io_error, PluginError};
use crate::registry::Entry;
use crate::signature::{normalize_signature, parse_signature, Kind, Signature};

/// The protocol version this client speaks.
pub const PROTOCOL: u64 = 1;

/// How long a plugin gets to exit after `bye` or after closing its output.
const EXIT_GRACE: Duration = Duration::from_secs(2);

/// Receives each line the plugin writes to its standard error (without the line end).
pub type StderrSink = Box<dyn Fn(&str) + Send>;

/// Options of [`Client::start_with`].
#[derive(Default)]
pub struct Options {
    /// Where standard-error lines go. Default: the process's standard error, as
    /// `[plugin NAME] line`.
    pub stderr: Option<StderrSink>,
    /// Per-request timeout. Default: the entry's `timeout_secs`.
    pub timeout: Option<Duration>,
    /// Extra environment variables of the child process.
    pub env: Vec<(String, String)>,
}

/// The plugin's answer to `hello`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Hello {
    pub plugin: String,
    pub version: String,
    pub protocol: u64,
    pub signatures: Vec<String>,
}

/// A declared signature the installed plugin does not provide in that form.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Mismatch {
    /// Kind and name as declared, e.g. `measure gc_skew`.
    pub function: String,
    /// The declaration, as given.
    pub declared: String,
    /// The plugin's signature of that name, as reported; `None` when it has no such function.
    pub installed: Option<String>,
}

/// The validated answer to one measurement batch.
#[derive(Debug, Clone, PartialEq)]
pub struct MeasureBatch {
    /// One entry per sent item, in the order of the items: the value, or the item's error.
    pub results: Vec<Result<Value, String>>,
    /// Detail values by item `k`.
    pub details: BTreeMap<i64, Value>,
}

/// A running plugin.
pub struct Client {
    name: String,
    child: Child,
    to_plugin: Option<Sender<String>>,
    from_plugin: Receiver<Result<String, String>>,
    next_id: u64,
    timeout: Duration,
    hello: Hello,
    functions: HashMap<String, (Signature, String)>,
    /// Set once the child is gone; later requests fail with `Exited`.
    finished: Option<Option<ExitStatus>>,
}

fn excerpt(line: &str) -> String {
    const MAX: usize = 200;
    if line.chars().count() <= MAX {
        line.to_string()
    } else {
        let head: String = line.chars().take(MAX).collect();
        format!("{head}…")
    }
}

fn read_lines(mut reader: impl BufRead, mut each: impl FnMut(Result<String, String>) -> bool) {
    let mut buffer = Vec::new();
    loop {
        buffer.clear();
        match reader.read_until(b'\n', &mut buffer) {
            Ok(0) | Err(_) => return,
            Ok(_) => {}
        }
        while matches!(buffer.last(), Some(b'\n' | b'\r')) {
            buffer.pop();
        }
        let line = match std::str::from_utf8(&buffer) {
            Ok(text) => Ok(text.to_string()),
            Err(_) => Err(String::from_utf8_lossy(&buffer).into_owned()),
        };
        if !each(line) {
            return;
        }
    }
}

impl Client {
    /// Verify the entry's hashes, spawn the plugin and perform the handshake.
    pub fn start(entry: &Entry) -> Result<Client, PluginError> {
        Client::start_with(entry, Options::default())
    }

    pub fn start_with(entry: &Entry, options: Options) -> Result<Client, PluginError> {
        entry.verify()?;
        let name = entry.name.clone();
        let mut command = Command::new(&entry.command);
        command
            .args(&entry.args)
            .envs(options.env.iter().map(|(k, v)| (k, v)))
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped());
        let mut child = command.spawn().map_err(|e| {
            io_error(
                format!("plugin `{name}`: cannot start `{}`", entry.command),
                e,
            )
        })?;
        let mut stdin = child.stdin.take().expect("stdin is piped");
        let stdout = child.stdout.take().expect("stdout is piped");
        let stderr = child.stderr.take().expect("stderr is piped");

        // Writer: the request is handed over and written while the caller already waits for
        // the answer, so a plugin that writes much before it reads cannot block both sides.
        let (to_plugin, requests) = mpsc::channel::<String>();
        thread::spawn(move || {
            for line in requests {
                if stdin.write_all(line.as_bytes()).is_err() || stdin.flush().is_err() {
                    break;
                }
            }
        });

        // Reader: the channel closes when the plugin closes its standard output.
        let (lines, from_plugin) = mpsc::channel::<Result<String, String>>();
        thread::spawn(move || read_lines(BufReader::new(stdout), |line| lines.send(line).is_ok()));

        let sink: StderrSink = match options.stderr {
            Some(sink) => sink,
            None => {
                let label = name.clone();
                Box::new(move |line| eprintln!("[plugin {label}] {line}"))
            }
        };
        thread::spawn(move || forward_stderr(stderr, sink));

        let mut client = Client {
            timeout: options
                .timeout
                .unwrap_or(Duration::from_secs(entry.timeout_secs)),
            name,
            child,
            to_plugin: Some(to_plugin),
            from_plugin,
            next_id: 0,
            hello: Hello {
                plugin: String::new(),
                version: String::new(),
                protocol: PROTOCOL,
                signatures: Vec::new(),
            },
            functions: HashMap::new(),
            finished: None,
        };
        client.handshake()?;
        Ok(client)
    }

    fn handshake(&mut self) -> Result<(), PluginError> {
        let mut body = Map::new();
        body.insert("op".into(), "hello".into());
        body.insert("protocol".into(), PROTOCOL.into());
        body.insert("compiler".into(), env!("CARGO_PKG_VERSION").into());
        let response = self.request("the handshake", body)?;
        let hello: Hello = serde_json::from_value(Value::Object(response))
            .map_err(|e| self.fatal_protocol(format!("bad answer to `hello`: {e}")))?;
        if hello.protocol != PROTOCOL {
            return Err(self.fatal_protocol(format!(
                "the plugin speaks protocol {}, this compiler speaks protocol {PROTOCOL}",
                hello.protocol
            )));
        }
        if hello.plugin != self.name {
            return Err(self.fatal_protocol(format!(
                "the plugin reports the name `{}`, but it is registered as `{}`",
                hello.plugin, self.name
            )));
        }
        let mut functions = HashMap::new();
        for text in &hello.signatures {
            let Some(signature) = parse_signature(text) else {
                return Err(self.fatal_protocol(format!("unreadable signature `{text}`")));
            };
            let function = signature.name.clone();
            if functions
                .insert(function.clone(), (signature, text.clone()))
                .is_some()
            {
                return Err(
                    self.fatal_protocol(format!("the function `{function}` is reported twice"))
                );
            }
        }
        self.functions = functions;
        self.hello = hello;
        Ok(())
    }

    /// The plugin's handshake answer.
    pub fn hello(&self) -> &Hello {
        &self.hello
    }

    /// The registered name of the plugin.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// Process id of the child.
    pub fn pid(&self) -> u32 {
        self.child.id()
    }

    /// The per-request timeout in force.
    pub fn timeout(&self) -> Duration {
        self.timeout
    }

    /// Compare declared signatures (from an `extern` block) with the installed plugin. Each
    /// declaration the plugin lacks or has in another form gives one [`Mismatch`]; functions
    /// the plugin has beyond the declared ones are ignored.
    pub fn bind(&self, declared: &[String]) -> Vec<Mismatch> {
        let mut mismatches = Vec::new();
        for text in declared {
            let normal = normalize_signature(text);
            let (function, installed) = match parse_signature(text) {
                Some(sig) => (
                    format!("{} {}", sig.kind.as_str(), sig.name),
                    self.functions.get(&sig.name),
                ),
                None => (normal.clone(), None),
            };
            match installed {
                Some((sig, _)) if sig.normal == normal => {}
                other => mismatches.push(Mismatch {
                    function,
                    declared: text.clone(),
                    installed: other.map(|(_, reported)| reported.clone()),
                }),
            }
        }
        mismatches
    }

    /// Run one measurement batch. Each item is an object with an integer `k` and the
    /// per-candidate (`seq`) parameters; `args` holds the batch-wide arguments.
    pub fn measure_batch(
        &mut self,
        function: &str,
        args: &Map<String, Value>,
        items: &[Value],
        reference: Option<&Value>,
    ) -> Result<MeasureBatch, PluginError> {
        let kind = Kind::Measure;
        let signature = self.function(function, kind, reference)?;
        let returns = signature.returns.unwrap_or_default();
        let invalid = |message: String| self.invalid(kind, function, message);

        let mut position: HashMap<i64, usize> = HashMap::with_capacity(items.len());
        for (i, item) in items.iter().enumerate() {
            let k = item
                .as_object()
                .and_then(|o| o.get("k"))
                .and_then(Value::as_i64)
                .ok_or_else(|| invalid(format!("the item at position {i} has no integer `k`")))?;
            if position.insert(k, i).is_some() {
                return Err(invalid(format!("item {k} is sent twice")));
            }
        }

        let mut body = Map::new();
        body.insert("op".into(), "measure".into());
        body.insert("fn".into(), function.into());
        body.insert("args".into(), Value::Object(args.clone()));
        body.insert("items".into(), Value::Array(items.to_vec()));
        if let Some(reference) = reference {
            body.insert("reference".into(), reference.clone());
        }
        let mut response = self.request(&format!("measure `{function}`"), body)?;
        let invalid = |message: String| self.invalid(kind, function, message);

        let Some(Value::Array(answers)) = response.remove("results") else {
            return Err(invalid("the answer has no `results` array".into()));
        };
        let mut results: Vec<Option<Result<Value, String>>> = vec![None; items.len()];
        for answer in answers {
            let Value::Object(mut answer) = answer else {
                return Err(invalid("a result is not an object".into()));
            };
            let k = answer
                .get("k")
                .and_then(Value::as_i64)
                .ok_or_else(|| invalid("a result has no integer `k`".into()))?;
            let Some(&at) = position.get(&k) else {
                return Err(invalid(format!("item {k} was answered but never sent")));
            };
            if results[at].is_some() {
                return Err(invalid(format!("item {k} was answered twice")));
            }
            let result = match (answer.remove("v"), answer.remove("error")) {
                (Some(v), None) => {
                    if !fits(&returns, &v) {
                        return Err(invalid(format!(
                            "item {k}: the value {} is not {}",
                            excerpt(&v.to_string()),
                            describe_type(&returns)
                        )));
                    }
                    Ok(v)
                }
                (None, Some(Value::String(message))) => Err(message),
                (None, Some(_)) => {
                    return Err(invalid(format!("item {k}: `error` is not a string")))
                }
                (Some(_), Some(_)) => {
                    return Err(invalid(format!("item {k} has both `v` and `error`")))
                }
                (None, None) => {
                    return Err(invalid(format!("item {k} has neither `v` nor `error`")))
                }
            };
            results[at] = Some(result);
        }
        let missing: Vec<i64> = items
            .iter()
            .zip(&results)
            .filter(|(_, r)| r.is_none())
            .filter_map(|(item, _)| item.get("k").and_then(Value::as_i64))
            .collect();
        if let Some(first) = missing.first() {
            return Err(invalid(match missing.len() {
                1 => format!("item {first} was not answered"),
                n => format!("item {first} and {} more were not answered", n - 1),
            }));
        }

        let mut details = BTreeMap::new();
        match response.remove("details") {
            None | Some(Value::Null) => {}
            Some(Value::Object(map)) => {
                for (key, value) in map {
                    let k = key
                        .parse::<i64>()
                        .ok()
                        .filter(|k| position.contains_key(k))
                        .ok_or_else(|| {
                            invalid(format!("`details` names `{key}`, which is not a sent item"))
                        })?;
                    details.insert(k, value);
                }
            }
            Some(_) => return Err(invalid("`details` is not an object".into())),
        }
        Ok(MeasureBatch {
            results: results.into_iter().flatten().collect(),
            details,
        })
    }

    /// Run one selection step. Each candidate is an object with a string `id`. Returns the
    /// kept identifiers in the plugin's order: a subset of the sent ones, without repeats.
    pub fn step(
        &mut self,
        function: &str,
        args: &Map<String, Value>,
        candidates: &[Value],
        reference: Option<&Value>,
    ) -> Result<Vec<String>, PluginError> {
        let kind = Kind::Step;
        self.function(function, kind, reference)?;
        let invalid = |message: String| self.invalid(kind, function, message);

        let mut sent: HashSet<&str> = HashSet::with_capacity(candidates.len());
        for (i, candidate) in candidates.iter().enumerate() {
            let id = candidate
                .as_object()
                .and_then(|o| o.get("id"))
                .and_then(Value::as_str)
                .ok_or_else(|| {
                    invalid(format!("the candidate at position {i} has no string `id`"))
                })?;
            if !sent.insert(id) {
                return Err(invalid(format!("candidate `{id}` is sent twice")));
            }
        }

        let mut body = Map::new();
        body.insert("op".into(), "step".into());
        body.insert("fn".into(), function.into());
        body.insert("args".into(), Value::Object(args.clone()));
        body.insert("candidates".into(), Value::Array(candidates.to_vec()));
        if let Some(reference) = reference {
            body.insert("reference".into(), reference.clone());
        }
        let mut response = self.request(&format!("step `{function}`"), body)?;
        let invalid = |message: String| self.invalid(kind, function, message);

        let Some(Value::Array(keep)) = response.remove("keep") else {
            return Err(invalid("the answer has no `keep` array".into()));
        };
        let mut kept: Vec<String> = Vec::with_capacity(keep.len());
        let mut seen: HashSet<String> = HashSet::with_capacity(keep.len());
        for value in keep {
            let Value::String(id) = value else {
                return Err(invalid(format!(
                    "`keep` holds {}, which is not a string",
                    excerpt(&value.to_string())
                )));
            };
            if !sent.contains(id.as_str()) {
                return Err(invalid(format!(
                    "the step returned `{id}`, which is not one of the candidates it received"
                )));
            }
            if !seen.insert(id.clone()) {
                return Err(invalid(format!("the step returned `{id}` twice")));
            }
            kept.push(id);
        }
        Ok(kept)
    }

    /// Send `bye`, give the plugin a moment to exit, then kill it. Returns the exit status.
    pub fn shutdown(mut self) -> Option<ExitStatus> {
        if let Some(status) = self.finished {
            return status;
        }
        if let Some(sender) = self.to_plugin.take() {
            let line = format!("{{\"id\":{},\"op\":\"bye\"}}\n", self.next_id);
            let _ = sender.send(line);
            // Dropping the sender closes the plugin's standard input after the line.
        }
        let status = self.reap(EXIT_GRACE);
        self.finished = Some(status);
        status
    }

    // ---- internals ----

    fn invalid(&self, kind: Kind, function: &str, message: String) -> PluginError {
        PluginError::Invalid {
            plugin: self.name.clone(),
            kind: kind.as_str(),
            function: function.to_string(),
            message,
        }
    }

    /// Checks made before anything is sent: the function exists, has the right kind, and a
    /// reference is given exactly when the signature asks for one.
    fn function(
        &self,
        function: &str,
        kind: Kind,
        reference: Option<&Value>,
    ) -> Result<Signature, PluginError> {
        let Some((signature, _)) = self.functions.get(function) else {
            return Err(self.invalid(
                kind,
                function,
                "the installed plugin has no such function".into(),
            ));
        };
        if signature.kind != kind {
            let message = match signature.kind {
                Kind::Step => "this is a selection step, not a measurement",
                Kind::Measure => "this is a measurement, not a selection step",
            };
            return Err(self.invalid(kind, function, message.into()));
        }
        match (signature.has_flag("reference"), reference.is_some()) {
            (true, false) => Err(self.invalid(
                kind,
                function,
                "the function has the flag `reference`, but no reference was given".into(),
            )),
            (false, true) => Err(self.invalid(
                kind,
                function,
                "a reference was given, but the function does not have the flag `reference`".into(),
            )),
            _ => Ok(signature.clone()),
        }
    }

    /// Wait up to `grace` for the child to exit by itself, then kill and reap it.
    fn reap(&mut self, grace: Duration) -> Option<ExitStatus> {
        let deadline = Instant::now() + grace;
        loop {
            match self.child.try_wait() {
                Ok(Some(status)) => return Some(status),
                Ok(None) if Instant::now() < deadline => thread::sleep(Duration::from_millis(5)),
                _ => break,
            }
        }
        let _ = self.child.kill();
        self.child.wait().ok()
    }

    fn kill(&mut self) {
        self.to_plugin = None;
        if self.finished.is_none() {
            let status = self.reap(Duration::ZERO);
            self.finished = Some(status);
        }
    }

    fn exited(&mut self) -> PluginError {
        self.to_plugin = None;
        let status = match self.finished {
            Some(status) => status,
            None => {
                let status = self.reap(EXIT_GRACE);
                self.finished = Some(status);
                status
            }
        };
        PluginError::Exited {
            plugin: self.name.clone(),
            status,
        }
    }

    /// A protocol violation leaves the conversation out of step: the plugin is killed.
    fn fatal_protocol(&mut self, message: String) -> PluginError {
        self.kill();
        PluginError::Protocol {
            plugin: self.name.clone(),
            message,
        }
    }

    /// Send one request and wait for its answer. Returns the answer object of an `ok` answer.
    fn request(
        &mut self,
        what: &str,
        mut body: Map<String, Value>,
    ) -> Result<Map<String, Value>, PluginError> {
        if self.finished.is_some() {
            return Err(self.exited());
        }
        let id = self.next_id;
        self.next_id += 1;
        body.insert("id".into(), id.into());
        let mut line = Value::Object(body).to_string();
        line.push('\n');
        let sent = self
            .to_plugin
            .as_ref()
            .is_some_and(|sender| sender.send(line).is_ok());
        if !sent {
            return Err(self.exited());
        }

        let deadline = Instant::now() + self.timeout;
        let line = loop {
            let remaining = deadline.saturating_duration_since(Instant::now());
            match self.from_plugin.recv_timeout(remaining) {
                Ok(Ok(line)) if line.trim().is_empty() => continue,
                Ok(Ok(line)) => break line,
                Ok(Err(lossy)) => {
                    return Err(self.fatal_protocol(format!(
                        "an output line is not UTF-8: {}",
                        excerpt(&lossy)
                    )))
                }
                Err(RecvTimeoutError::Timeout) => {
                    self.kill();
                    return Err(PluginError::Timeout {
                        plugin: self.name.clone(),
                        request: what.to_string(),
                        after: self.timeout,
                    });
                }
                Err(RecvTimeoutError::Disconnected) => return Err(self.exited()),
            }
        };

        let mut response = match serde_json::from_str::<Value>(&line) {
            Ok(Value::Object(map)) => map,
            Ok(_) => {
                return Err(self.fatal_protocol(format!(
                    "an output line is not a JSON object: {}",
                    excerpt(&line)
                )))
            }
            Err(e) => {
                let hint = if line.contains("NaN") || line.contains("Infinity") {
                    " (NaN and Infinity are not JSON numbers)"
                } else {
                    ""
                };
                return Err(self.fatal_protocol(format!(
                    "an output line is not JSON{hint}: {e}: {}",
                    excerpt(&line)
                )));
            }
        };
        if response.get("id").and_then(Value::as_u64) != Some(id) {
            let got = response.get("id").cloned().unwrap_or(Value::Null);
            return Err(
                self.fatal_protocol(format!("the answer to request {id} carries the id {got}"))
            );
        }
        match response.remove("ok") {
            Some(Value::Bool(true)) => Ok(response),
            Some(Value::Bool(false)) => Err(PluginError::Failed {
                plugin: self.name.clone(),
                request: what.to_string(),
                message: match response.remove("error") {
                    Some(Value::String(message)) => message,
                    Some(other) => other.to_string(),
                    None => "the plugin gave no message".to_string(),
                },
            }),
            _ => {
                Err(self.fatal_protocol(format!("the answer to request {id} has no boolean `ok`")))
            }
        }
    }
}

impl Drop for Client {
    fn drop(&mut self) {
        self.kill();
    }
}

fn forward_stderr(stderr: impl Read, sink: StderrSink) {
    read_lines(BufReader::new(stderr), |line| {
        match line {
            Ok(text) | Err(text) => sink(&text),
        }
        true
    });
}

/// Does `value` fit the declared return type? serde_json numbers are always finite.
fn fits(returns: &str, value: &Value) -> bool {
    match returns {
        "bool" => value.is_boolean(),
        "int" => value.is_i64() || value.is_u64(),
        _ => value.as_f64().is_some_and(f64::is_finite),
    }
}

fn describe_type(returns: &str) -> String {
    match returns {
        "bool" => "a boolean (declared `bool`)".to_string(),
        "int" => "an integer (declared `int`)".to_string(),
        "float" => "a finite number (declared `float`)".to_string(),
        unit => format!("a finite number (declared `{unit}`)"),
    }
}
