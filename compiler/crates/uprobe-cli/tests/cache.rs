//! The cache of plugin results (`compiler/spec/extern.md` section 7) through `uprobe-upl run`
//! and `uprobe-upl cache`, against a wrapper of the demo plugin that writes every `measure`
//! request it receives to a file. The tests need `python3` on `PATH` and are skipped with a
//! message when it is missing. Every test has its own configuration and cache directory.

use serde_json::Value;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn compiler_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .unwrap()
}

fn python3() -> Option<PathBuf> {
    let found = std::env::split_paths(&std::env::var_os("PATH")?)
        .map(|dir| dir.join("python3"))
        .find(|p| p.is_file());
    if found.is_none() {
        eprintln!("skipped: python3 not found on PATH");
    }
    found
}

fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).to_string()
}

const TARGET: &str =
    "ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGCTAAGCTTCGGATCCAAGGTTCACGGATTCAGGCATCAAGCTT";
/// Windows inside this tail have no G or C: `demo.gc_skew` fails on them.
const AT_TAIL: &str = "ATATTATAATTATATATTAATATATTATAATATATATTATAATTATATATTAAT";

/// Three external measurements and an external step on literal targets.
fn protocol(tail: &str, window: u32) -> String {
    format!(
        "protocol cache_demo \"Single oligos scored and thinned by the demo plugin\"
extern demo {{
  measure gc_skew(s: seq) -> float
  measure toy_tm(s: seq, at: conditions, model: basic | salt = basic) -> C
  measure pair_score(a: seq, b: seq, window: nt = 2 nt) -> int heavy
  step    thin(by: measure, keep_every: int, seed: int)
}}
reference none
targets {{
  sequence first = \"{TARGET}{TARGET}{tail}\" with panel abundant
  sequence second = \"GGATCCAAGGTTCACGGATTCAGGCATCAAGCTTATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGCTAAGCTTCGGATCGATCGGCTAGCTAGGCTTAGGCAT\" with panel rare
}}
table panel(count: int, min_tm: C, binding: int) {{
  abundant = [6, 80, 30]
  rare = [4, 95.5, 36]
}}
conditions hyb(temperature: 37 C, sodium: 0.39 M, probe: 2.6 nM, formamide: 10 %)
site = windows(literal(), length: 40 nt, parts: [left 20 nt, right 20 nt])
part binding = rc(site)[1 .. panel.binding]
oligo probe = binding + \"TTTT\"
measure skew = demo.gc_skew(site)
measure tm_est = demo.toy_tm(binding, at: hyb, model: salt)
measure hairpin = demo.pair_score(site.left, site.right, window: {window} nt, on_error: fail)
require skew in -0.3 .. 0.3
require tm_est >= panel.min_tm
require hairpin <= 12
select {{
  spacing(2 nt)
  demo.thin(by: tm_est, keep_every: 2, seed: 7)
  take_evenly(panel.count)
}}
emit probe
"
    )
}

/// One test's directory: the plugin registry, the wrapper plugin, the cache, the outputs.
struct Bench {
    dir: PathBuf,
    python: PathBuf,
}

struct RunOut {
    out: Output,
    dir: PathBuf,
}

impl RunOut {
    fn file(&self, name: &str) -> String {
        std::fs::read_to_string(self.dir.join(name))
            .unwrap_or_else(|e| panic!("{name}: {e}\n{}", text(&self.out.stderr)))
    }

    /// The object `plugin_cache` of `timings.json`.
    fn cache(&self) -> Value {
        let timings: Value = serde_json::from_str(&self.file("timings.json")).unwrap();
        timings["plugin_cache"].clone()
    }

    /// `(items, hits, misses, plugin_calls)` of a measurement.
    fn counts(&self, measure: &str) -> (u64, u64, u64, u64) {
        let cache = self.cache();
        let m = cache["measures"]
            .as_array()
            .unwrap()
            .iter()
            .find(|m| m["measure"] == measure)
            .unwrap_or_else(|| panic!("no measure `{measure}` in {cache:#}"));
        let n = |key: &str| m[key].as_u64().unwrap();
        (n("items"), n("hits"), n("misses"), n("plugin_calls"))
    }

    /// The files whose bytes must not depend on the cache.
    fn results(&self) -> [String; 3] {
        [
            self.file("cache_demo_probes.tsv"),
            self.file("summary.json"),
            self.file("cache_demo.lock.json"),
        ]
    }
}

impl Bench {
    fn new(test: &str) -> Option<Bench> {
        let python = python3()?;
        let dir =
            std::env::temp_dir().join(format!("uprobe-upl-cache-{}-{test}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(dir.join("plugin")).unwrap();
        let bench = Bench { dir, python };
        bench.write_plugin("");
        bench.register();
        Some(bench)
    }

    fn script(&self) -> PathBuf {
        self.dir.join("plugin/logged_demo.py")
    }

    fn log(&self) -> PathBuf {
        self.dir.join("requests.log")
    }

    /// The demo plugin in a file of this test: it reports the version of
    /// `UPL_TEST_PLUGIN_VERSION`, appends `FUNCTION ITEMS` to the request log for every
    /// `measure` request, and gives `gc_skew` a detail with a number that has no short
    /// decimal form.
    fn write_plugin(&self, suffix: &str) {
        let python_dir = compiler_dir().join("python");
        let source = format!(
            "import os, sys
sys.path.insert(0, {examples:?})
sys.path.insert(0, {helper:?})
import demo_plugin as demo
demo.p.version = os.environ.get('UPL_TEST_PLUGIN_VERSION', '0.1.0')
inner = demo.p.handle
def handle(request):
    response = inner(request)
    if isinstance(request, dict) and request.get('op') == 'measure':
        with open({log:?}, 'a') as log:
            log.write('%s %d\\n' % (request['fn'], len(request['items'])))
        if request['fn'] == 'gc_skew' and response.get('ok'):
            response['details'] = dict(
                (str(r['k']), {{'third': r['v'] / 3.0, 'sign': 'plus' if r['v'] >= 0 else 'minus'}})
                for r in response['results'] if 'v' in r)
    return response
demo.p.handle = handle
demo.p.run()
{suffix}",
            examples = python_dir.join("examples"),
            helper = python_dir,
            log = self.log(),
        );
        std::fs::write(self.script(), source).unwrap();
    }

    fn command(&self, args: &[&str]) -> Command {
        let mut command = Command::new(env!("CARGO_BIN_EXE_uprobe-upl"));
        command
            .args(args)
            .env("UPL_CONFIG_DIR", self.dir.join("config"))
            .env("UPL_CACHE_DIR", self.dir.join("cache"))
            .env_remove("UPL_TEST_PLUGIN_VERSION")
            .env_remove("UPL_DEMO_FAULT");
        command
    }

    fn register(&self) {
        let script = self.script();
        let out = self
            .command(&[
                "plugin",
                "add",
                "demo",
                "--timeout",
                "60",
                "--",
                self.python.to_str().unwrap(),
                script.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    }

    fn file(&self, name: &str, text: &str) -> String {
        let path = self.dir.join(name);
        std::fs::write(&path, text).unwrap();
        path.display().to_string()
    }

    fn run_command(&self, protocol: &str, out_name: &str, extra: &[&str]) -> (Command, PathBuf) {
        let out_dir = self.dir.join(out_name);
        let mut args = vec![
            "run",
            protocol,
            "--timings",
            "-o",
            out_dir.to_str().unwrap(),
        ];
        args.extend_from_slice(extra);
        (self.command(&args), out_dir)
    }

    /// `uprobe-upl run PROTOCOL --timings -o <dir>/<out_name> EXTRA...`; the run must design
    /// probes.
    fn run(&self, protocol: &str, out_name: &str, extra: &[&str]) -> RunOut {
        self.run_with(protocol, out_name, extra, &[])
    }

    fn run_with(
        &self,
        protocol: &str,
        out_name: &str,
        extra: &[&str],
        env: &[(&str, &str)],
    ) -> RunOut {
        let (mut command, dir) = self.run_command(protocol, out_name, extra);
        for (key, value) in env {
            command.env(key, value);
        }
        let out = command.output().unwrap();
        assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
        RunOut { out, dir }
    }

    /// The `measure` requests the plugin has received since the last call, as
    /// `FUNCTION ITEMS` lines.
    fn requests(&self) -> Vec<String> {
        let lines = std::fs::read_to_string(self.log())
            .unwrap_or_default()
            .lines()
            .map(str::to_string)
            .collect();
        let _ = std::fs::remove_file(self.log());
        lines
    }

    fn stats(&self, extra: &[&str]) -> Value {
        let mut args = vec!["cache", "stats", "--json"];
        args.extend_from_slice(extra);
        let out = self.command(&args).output().unwrap();
        assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
        serde_json::from_slice(&out.stdout).unwrap()
    }
}

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

#[test]
fn a_second_run_sends_no_measure_request() {
    let Some(bench) = Bench::new("warm") else {
        return;
    };
    let protocol = bench.file("p.upl", &protocol("", 3));
    let cold = bench.run(&protocol, "cold", &[]);
    let cold_requests = bench.requests();
    assert_eq!(cold_requests.len(), 3, "{cold_requests:?}");
    let cache = cold.cache();
    assert_eq!(cache["enabled"], true);
    assert_eq!(cache["hits"], 0);
    assert_eq!(cache["plugin_calls"], 3);
    assert_eq!(cache["stored"], cache["items"]);
    assert!(cache["items"].as_u64().unwrap() > 100, "{cache:#}");
    assert!(
        text(&cold.out.stderr).contains("plugin cache: "),
        "{}",
        text(&cold.out.stderr)
    );
    // The cache is in the directory of UPL_CACHE_DIR, not in the output directory.
    assert!(bench.dir.join("cache/plugins/demo/toy_tm").is_dir());
    assert!(!cold.dir.join("plugins").exists());

    let warm = bench.run(&protocol, "warm", &[]);
    // The plugin was started and bound, and received no `measure` request.
    assert_eq!(bench.requests(), Vec::<String>::new());
    for measure in ["skew", "tm_est", "hairpin"] {
        let (items, hits, misses, calls) = warm.counts(measure);
        assert!(items > 0);
        assert_eq!(
            (hits, misses, calls),
            (items, 0, 0),
            "{measure}: {:#}",
            warm.cache()
        );
        assert_eq!(cold.counts(measure), (items, 0, items, 1));
    }
    assert_eq!(warm.cache()["stored"], 0);
    // Table (with the detail columns of `skew`), summary and lock file: the same bytes.
    assert_eq!(cold.results(), warm.results());
    assert!(cold.results()[0].lines().count() > 1);
    assert!(
        cold.results()[0].contains("third"),
        "{}",
        &cold.results()[0][..200]
    );
    // Neither file mentions the cache.
    for file in &warm.results()[1..] {
        assert!(
            !file.contains("plugin_cache") && !file.contains("hits"),
            "{file}"
        );
    }
    // Steps of timings.json carry the counts of their measurement.
    let timings: Value = serde_json::from_str(&warm.file("timings.json")).unwrap();
    let step = timings["steps"]
        .as_array()
        .unwrap()
        .iter()
        .find(|s| s["step"] == "measure `tm_est`")
        .unwrap();
    assert_eq!(step["cache"]["plugin_calls"], 0);
    assert_eq!(step["cache"]["hits"], step["cache"]["items"]);

    // The unoptimised plan measures before it filters: only the candidates the optimised
    // plan never measured are sent, and the table is the same.
    let literal = bench.run(&protocol, "noopt", &["--no-opt"]);
    let requests = bench.requests();
    assert!(
        requests.iter().all(|r| r.starts_with("pair_score ")),
        "{requests:?}"
    );
    let (items, hits, _, _) = literal.counts("hairpin");
    assert!(hits > 0 && hits < items, "{:#}", literal.cache());
    assert_eq!(literal.counts("tm_est").2, 0);
    assert_eq!(literal.results()[0], cold.results()[0]);
}

#[test]
fn no_cache_calls_the_plugin_again_and_writes_nothing() {
    let Some(bench) = Bench::new("nocache") else {
        return;
    };
    let protocol = bench.file("p.upl", &protocol("", 3));
    let first = bench.run(&protocol, "first", &["--no-cache"]);
    assert_eq!(bench.requests().len(), 3);
    assert_eq!(first.cache()["enabled"], false);
    assert_eq!(first.cache()["stored"], 0);
    assert!(!bench.dir.join("cache").exists());
    assert_eq!(bench.stats(&[])["entries"], 0);

    let cached = bench.run(&protocol, "cached", &[]);
    assert_eq!(bench.requests().len(), 3);
    // A warm cache is not read with --no-cache.
    let again = bench.run(&protocol, "again", &["--no-cache"]);
    assert_eq!(bench.requests().len(), 3);
    assert_eq!(again.cache()["hits"], 0);
    assert_eq!(again.cache()["plugin_calls"], 3);
    assert_eq!(first.results(), cached.results());
    assert_eq!(first.results(), again.results());
}

#[test]
fn arguments_plugin_version_and_plugin_file_are_part_of_the_key() {
    let Some(bench) = Bench::new("invalidate") else {
        return;
    };
    let p3 = bench.file("p3.upl", &protocol("", 3));
    let p4 = bench.file("p4.upl", &protocol("", 4));
    let base = bench.run(&p3, "base", &[]);
    assert_eq!(bench.requests().len(), 3);

    // Another `window:` for `hairpin`: that measurement is computed, the others are hits.
    let other = bench.run(&p4, "window4", &[]);
    let requests = bench.requests();
    assert_eq!(requests.len(), 1, "{requests:?}");
    assert!(requests[0].starts_with("pair_score "), "{requests:?}");
    let (items, hits, misses, calls) = other.counts("hairpin");
    assert_eq!((hits, misses, calls), (0, items, 1));
    let (items, hits, _, calls) = other.counts("tm_est");
    assert_eq!((hits, calls), (items, 0));
    // Both argument sets are now cached.
    bench.run(&p3, "window3", &[]);
    bench.run(&p4, "window4b", &[]);
    assert_eq!(bench.requests(), Vec::<String>::new());

    // The same files, another version in the handshake: nothing is reused.
    let version = [("UPL_TEST_PLUGIN_VERSION", "0.2.0")];
    let newer = bench.run_with(&p3, "v2", &[], &version);
    assert_eq!(bench.requests().len(), 3);
    assert_eq!(newer.cache()["hits"], 0);
    assert!(newer.file("cache_demo.lock.json").contains("0.2.0"));
    assert_eq!(newer.results()[0], base.results()[0]);
    let newer_again = bench.run_with(&p3, "v2b", &[], &version);
    assert_eq!(bench.requests(), Vec::<String>::new());
    assert_eq!(newer.results(), newer_again.results());
    // The results of the first version are still there.
    bench.run(&p3, "v1", &[]);
    assert_eq!(bench.requests(), Vec::<String>::new());

    // An edited plugin file, registered again: other hashes, nothing is reused.
    bench.write_plugin("# edited\n");
    bench.register();
    let edited = bench.run(&p3, "edited", &[]);
    assert_eq!(bench.requests().len(), 3);
    assert_eq!(edited.cache()["hits"], 0);
    assert_eq!(edited.results(), base.results());
}

#[test]
fn item_errors_are_not_cached() {
    let Some(bench) = Bench::new("errors") else {
        return;
    };
    let protocol = bench.file("p.upl", &protocol(AT_TAIL, 3));
    let cold = bench.run(&protocol, "cold", &[]);
    assert!(
        text(&cold.out.stderr).contains("W0741"),
        "{}",
        text(&cold.out.stderr)
    );
    let cold_cache = cold.cache();
    let failed = cold_cache["items"].as_u64().unwrap() - cold_cache["stored"].as_u64().unwrap();
    assert!(failed > 0, "{cold_cache:#}");
    bench.requests();

    let warm = bench.run(&protocol, "warm", &[]);
    // Only the failed items of `skew` are asked again; they fail again and are dropped again.
    assert_eq!(bench.requests(), vec![format!("gc_skew {failed}")]);
    let (items, hits, misses, calls) = warm.counts("skew");
    assert_eq!((items - hits, misses, calls), (failed, failed, 1));
    assert_eq!(warm.cache()["stored"], 0);
    assert_eq!(cold.results(), warm.results());
    assert!(text(&warm.out.stderr).contains("W0741"));
}

#[test]
fn stats_and_clear() {
    let Some(bench) = Bench::new("stats") else {
        return;
    };
    let empty = bench.stats(&[]);
    assert_eq!(empty["entries"], 0);
    assert_eq!(empty["functions"], serde_json::json!([]));

    let protocol = bench.file("p.upl", &protocol("", 3));
    let run = bench.run(&protocol, "out", &[]);
    let stats = bench.stats(&[]);
    assert_eq!(stats["entries"], run.cache()["stored"]);
    assert!(stats["bytes"].as_u64().unwrap() > 0);
    assert!(stats["dir"].as_str().unwrap().ends_with("plugins"));
    let functions: Vec<(&str, &str)> = stats["functions"]
        .as_array()
        .unwrap()
        .iter()
        .map(|f| {
            (
                f["plugin"].as_str().unwrap(),
                f["function"].as_str().unwrap(),
            )
        })
        .collect();
    assert_eq!(
        functions,
        [
            ("demo", "gc_skew"),
            ("demo", "pair_score"),
            ("demo", "toy_tm")
        ]
    );
    for f in stats["functions"].as_array().unwrap() {
        assert_eq!(f["scopes"], 1, "{f:#}");
        assert!(f["entries"].as_u64().unwrap() > 0);
    }
    let shown = bench.command(&["cache", "stats"]).output().unwrap();
    assert_eq!(shown.status.code(), Some(0));
    let shown = text(&shown.stdout);
    assert!(shown.contains("demo.toy_tm: "), "{shown}");
    assert!(shown.contains("total: "), "{shown}");

    // Another plugin's results are not there; clearing them removes nothing.
    let out = bench
        .command(&["cache", "clear", "--plugin", "other"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    assert!(text(&out.stdout).starts_with("removed 0 entries"));
    assert_eq!(bench.stats(&[])["entries"], stats["entries"]);

    let out = bench
        .command(&["cache", "clear", "--plugin", "demo"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    assert!(
        text(&out.stdout).starts_with(&format!("removed {} entries", stats["entries"])),
        "{}",
        text(&out.stdout)
    );
    assert_eq!(bench.stats(&[])["entries"], 0);
    // A cleared cache: the plugin computes again.
    bench.requests();
    bench.run(&protocol, "after", &[]);
    assert_eq!(bench.requests().len(), 3);

    // --cache-dir names another cache, used by `run`, `stats` and `clear` alike.
    let other = bench.dir.join("elsewhere");
    let other = other.to_str().unwrap();
    assert_eq!(bench.stats(&["--cache-dir", other])["entries"], 0);
    let elsewhere = bench.run(&protocol, "elsewhere-out", &["--cache-dir", other]);
    assert_eq!(elsewhere.cache()["hits"], 0);
    assert!(Path::new(other).join("plugins/demo").is_dir());
    assert_eq!(
        bench.stats(&["--cache-dir", other])["entries"],
        stats["entries"]
    );
    let out = bench
        .command(&["cache", "clear", "--cache-dir", other])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    assert_eq!(bench.stats(&["--cache-dir", other])["entries"], 0);
    assert_eq!(bench.stats(&[])["entries"], stats["entries"]);
}

#[test]
fn concurrent_runs_share_a_cache() {
    let Some(bench) = Bench::new("concurrent") else {
        return;
    };
    let protocol = bench.file("p.upl", &protocol(AT_TAIL, 3));
    let children: Vec<(std::process::Child, PathBuf)> = (0..4)
        .map(|i| {
            let (mut command, dir) = bench.run_command(&protocol, &format!("out{i}"), &[]);
            let child = command
                .stdout(std::process::Stdio::piped())
                .stderr(std::process::Stdio::piped())
                .spawn()
                .unwrap();
            (child, dir)
        })
        .collect();
    let runs: Vec<RunOut> = children
        .into_iter()
        .map(|(child, dir)| {
            let out = child.wait_with_output().unwrap();
            assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
            RunOut { out, dir }
        })
        .collect();
    for run in &runs[1..] {
        assert_eq!(run.results(), runs[0].results());
    }
    // No temporary file is left, and the cache serves a later run completely (apart from
    // the items that fail).
    let leftovers: Vec<PathBuf> = walk(&bench.dir.join("cache"))
        .into_iter()
        .filter(|p| {
            p.file_name()
                .is_some_and(|n| n.to_string_lossy().starts_with('.'))
        })
        .collect();
    assert_eq!(leftovers, Vec::<PathBuf>::new());
    bench.requests();
    let later = bench.run(&protocol, "later", &[]);
    let requests = bench.requests();
    assert_eq!(requests.len(), 1, "{requests:?}");
    assert!(requests[0].starts_with("gc_skew "));
    assert_eq!(later.results(), runs[0].results());
}

fn walk(dir: &Path) -> Vec<PathBuf> {
    let mut out = Vec::new();
    for entry in std::fs::read_dir(dir).into_iter().flatten().flatten() {
        let path = entry.path();
        if path.is_dir() {
            out.extend(walk(&path));
        } else {
            out.push(path);
        }
    }
    out
}

#[test]
fn an_unusable_cache_directory_is_a_warning() {
    let Some(bench) = Bench::new("unusable") else {
        return;
    };
    let protocol = bench.file("p.upl", &protocol("", 3));
    let good = bench.run(&protocol, "good", &["--no-cache"]);
    // A file where the cache directory should be.
    let blocked = bench.file("blocked", "not a directory");
    let run = bench.run(&protocol, "out", &["--cache-dir", &blocked]);
    let stderr = text(&run.out.stderr);
    assert!(stderr.contains("warning[W0770]"), "{stderr}");
    assert_eq!(run.cache()["enabled"], false);
    assert_eq!(run.cache()["plugin_calls"], 3);
    // The warning is not part of the result.
    assert_eq!(run.results(), good.results());
    assert!(!run.results()[1].contains("W0770"));
}

#[test]
fn damaged_cache_files_are_recomputed() {
    let Some(bench) = Bench::new("damaged") else {
        return;
    };
    let protocol = bench.file("p.upl", &protocol("", 3));
    let cold = bench.run(&protocol, "cold", &[]);
    bench.requests();
    // Truncate every shard in the middle of its last entry, as a copy cut short would.
    let mut cut = 0;
    for shard in walk(&bench.dir.join("cache")) {
        if shard.extension().is_some_and(|x| x == "jsonl") {
            let bytes = std::fs::read(&shard).unwrap();
            std::fs::write(&shard, &bytes[..bytes.len() - 25]).unwrap();
            cut += 1;
        }
    }
    assert_eq!(cut, 3);
    let warm = bench.run(&protocol, "warm", &[]);
    // One item of each measurement is asked again; the rest are hits.
    let mut requests = bench.requests();
    requests.sort();
    assert_eq!(requests, ["gc_skew 1", "pair_score 1", "toy_tm 1"]);
    assert_eq!(cold.results(), warm.results());
    bench.run(&protocol, "healed", &[]);
    assert_eq!(bench.requests(), Vec::<String>::new());
}
