//! Reference registries and genomes through the command line: where the registry is found
//! (`-g`, `$UPL_GENOMES`, `./genomes.yaml`, the user's registry), `genome fetch | add | list`
//! against a local HTTP server laid out like the Ensembl FTP site, and inline references
//! (`reference NAME(fasta: ..., gtf: ...)`). Every command runs with `HOME` and
//! `XDG_CONFIG_HOME` in a scratch directory: the user's own configuration is never read.

use std::io::{BufRead, BufReader, Write};
use std::net::TcpListener;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::{Arc, Mutex};

fn offt() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../upl-exec/tests/refs/offt")
}

/// A scratch directory with `home/`, `xdg/` and `work/`.
struct Scratch {
    root: PathBuf,
}

impl Scratch {
    fn new(name: &str) -> Scratch {
        let root =
            std::env::temp_dir().join(format!("uprobe-upl-genome-{}-{name}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        for sub in ["home", "xdg", "work"] {
            std::fs::create_dir_all(root.join(sub)).unwrap();
        }
        Scratch { root }
    }

    fn work(&self) -> PathBuf {
        self.root.join("work")
    }

    fn user_registry(&self) -> PathBuf {
        self.root.join("xdg/uprobe/genomes.yaml")
    }

    /// `uprobe-upl ARGS` in `work/`, with `env` set on top of the scratch HOME and XDG.
    fn run(&self, args: &[&str], env: &[(&str, &str)]) -> Ran {
        let mut command = Command::new(env!("CARGO_BIN_EXE_uprobe-upl"));
        command
            .current_dir(self.work())
            .args(args)
            .env("HOME", self.root.join("home"))
            .env("XDG_CONFIG_HOME", self.root.join("xdg"))
            .env_remove("UPL_GENOMES");
        for (k, v) in env {
            command.env(k, v);
        }
        let out = command.output().unwrap();
        Ran {
            code: out.status.code().unwrap_or(-1),
            stdout: String::from_utf8_lossy(&out.stdout).into_owned(),
            stderr: String::from_utf8_lossy(&out.stderr).into_owned(),
        }
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.root);
    }
}

#[derive(Debug)]
struct Ran {
    code: i32,
    stdout: String,
    stderr: String,
}

// ---------------------------------------------------------------------------------------------
// A local HTTP server

/// Serves the files under `root` over HTTP/1.1 on 127.0.0.1, with `Range: bytes=N-`; records
/// the requests (`GET /path [range]`). The thread ends with the test process.
fn serve(root: PathBuf) -> (String, Arc<Mutex<Vec<String>>>) {
    let listener = TcpListener::bind("127.0.0.1:0").unwrap();
    let base = format!("http://{}", listener.local_addr().unwrap());
    let log = Arc::new(Mutex::new(Vec::new()));
    let seen = Arc::clone(&log);
    std::thread::spawn(move || {
        for stream in listener.incoming() {
            let Ok(mut stream) = stream else { continue };
            let mut reader = BufReader::new(stream.try_clone().unwrap());
            let mut request = String::new();
            if reader.read_line(&mut request).is_err() {
                continue;
            }
            let mut range: Option<u64> = None;
            loop {
                let mut line = String::new();
                if reader.read_line(&mut line).unwrap_or(0) == 0 || line.trim().is_empty() {
                    break;
                }
                let lower = line.to_ascii_lowercase();
                if let Some(v) = lower.strip_prefix("range: bytes=") {
                    range = v.trim().trim_end_matches('-').parse().ok();
                }
            }
            let path = request.split_whitespace().nth(1).unwrap_or("/").to_string();
            seen.lock().unwrap().push(match range {
                Some(r) => format!("GET {path} range {r}"),
                None => format!("GET {path}"),
            });
            let file = root.join(path.trim_start_matches('/'));
            let head = |status: &str, length: usize, extra: &str| {
                format!(
                    "HTTP/1.1 {status}\r\nContent-Length: {length}\r\nConnection: close\r\n{extra}\r\n"
                )
            };
            let response: Vec<u8> = match std::fs::read(&file) {
                Err(_) => head("404 Not Found", 0, "").into_bytes(),
                Ok(bytes) => match range {
                    Some(from) if from as usize >= bytes.len() => {
                        head("416 Range Not Satisfiable", 0, "").into_bytes()
                    }
                    Some(from) => {
                        let body = &bytes[from as usize..];
                        let extra = format!(
                            "Content-Range: bytes {from}-{}/{}\r\n",
                            bytes.len() - 1,
                            bytes.len()
                        );
                        let mut out = head("206 Partial Content", body.len(), &extra).into_bytes();
                        out.extend_from_slice(body);
                        out
                    }
                    None => {
                        let mut out = head("200 OK", bytes.len(), "").into_bytes();
                        out.extend_from_slice(&bytes);
                        out
                    }
                },
            };
            let _ = stream.write_all(&response);
            let _ = stream.flush();
        }
    });
    (base, log)
}

fn gzip(bytes: &[u8]) -> Vec<u8> {
    let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    encoder.write_all(bytes).unwrap();
    encoder.finish().unwrap()
}

/// BSD `sum` as Ensembl's CHECKSUMS lists it.
fn bsd_sum(bytes: &[u8]) -> String {
    let mut checksum = 0u32;
    for &b in bytes {
        checksum = (((checksum >> 1) | ((checksum & 1) << 15)) + u32::from(b)) & 0xFFFF;
    }
    format!("{checksum:05} {}", bytes.len().div_ceil(1024))
}

const FASTA_GZ: &str = "Toy_species.TOY1.dna.toplevel.fa.gz";
const GTF_GZ: &str = "Toy_species.TOY1.110.gtf.gz";
const NAME: &str = "toy_species_TOY1_e110";

/// An Ensembl-like site under `root`: release 110 with the species `toy_species`, whose genome
/// is the test reference `offt`. `corrupt`: the FASTA's CHECKSUMS entry is wrong.
fn ensembl_site(root: &Path, corrupt: bool) -> Vec<u8> {
    let release = root.join("release-110");
    let dna = release.join("fasta/toy_species/dna");
    let gtf = release.join("gtf/toy_species");
    std::fs::create_dir_all(&dna).unwrap();
    std::fs::create_dir_all(&gtf).unwrap();
    std::fs::write(root.join("VERSION"), "110\n").unwrap();
    std::fs::write(
        release.join("species_EnsemblVertebrates.txt"),
        "#name\tspecies\tdivision\ttaxonomy_id\tassembly\tcore_db\n\
         Toy\ttoy_species\tEnsemblVertebrates\t99999\tTOY1\ttoy_species_core_110_1\n",
    )
    .unwrap();
    let fasta = gzip(&std::fs::read(offt().join("offt.fa")).unwrap());
    let annotation = gzip(&std::fs::read(offt().join("offt.gtf")).unwrap());
    let fasta_sum = if corrupt {
        "00001 1".to_string()
    } else {
        bsd_sum(&fasta)
    };
    std::fs::write(dna.join(FASTA_GZ), &fasta).unwrap();
    std::fs::write(dna.join("CHECKSUMS"), format!("{fasta_sum} {FASTA_GZ}\n")).unwrap();
    std::fs::write(gtf.join(GTF_GZ), &annotation).unwrap();
    std::fs::write(
        gtf.join("CHECKSUMS"),
        format!("{} {GTF_GZ}\n", bsd_sum(&annotation)),
    )
    .unwrap();
    fasta
}

/// In canonical form (`fmt`).
const PROTOCOL: &str = "protocol tiny\n\nreference REF\n\ntargets {\n  gene ISO1\n}\n\n\
site = windows(mrna(), length: 30 nt, step: 10 nt)\n\noligo probe = rc(site)\n\nemit probe\n";

fn lock_registry(dir: &Path) -> serde_json::Value {
    let text = std::fs::read_to_string(dir.join("tiny.lock.json")).unwrap();
    let lock: serde_json::Value = serde_json::from_str(&text).unwrap();
    lock["reference"]["registry"].clone()
}

// ---------------------------------------------------------------------------------------------

#[test]
fn fetch_writes_the_user_registry_that_run_then_finds() {
    let s = Scratch::new("fetch");
    let site = s.root.join("site");
    ensembl_site(&site, false);
    let (base, log) = serve(site);
    let fetched = s.run(
        &["genome", "fetch", "--species", "Toy", "--mirror", &base],
        &[],
    );
    assert_eq!(fetched.code, 0, "{fetched:?}");
    // No ./genomes.yaml and no $UPL_GENOMES: the user's registry is created.
    let registry = std::fs::read_to_string(s.user_registry()).unwrap();
    assert!(registry.starts_with(&format!("{NAME}:\n")), "{registry}");
    assert!(registry.contains("  species: toy_species\n"), "{registry}");
    assert!(registry.contains("    release: 110\n"), "{registry}");
    assert!(
        fetched.stdout.contains(&format!("use `reference {NAME}`")),
        "{fetched:?}"
    );
    assert!(fetched.stderr.contains("checksum OK"), "{fetched:?}");
    let dir = s.work().join("genomes").join(NAME);
    assert_eq!(
        std::fs::read(dir.join("Toy_species.TOY1.dna.toplevel.fa")).unwrap(),
        std::fs::read(offt().join("offt.fa")).unwrap()
    );
    assert!(dir.join("Toy_species.TOY1.110.gtf").is_file());
    assert!(!dir.join(FASTA_GZ).exists(), "the .gz is removed");
    let manifest: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("genome_source.json")).unwrap())
            .unwrap();
    assert_eq!(manifest["release"], 110);
    assert_eq!(manifest["files"]["fasta"]["file"], FASTA_GZ);

    // A second fetch downloads nothing.
    let downloads = |log: &Arc<Mutex<Vec<String>>>| {
        log.lock()
            .unwrap()
            .iter()
            .filter(|r| r.ends_with(".gz") || r.contains(".gz range"))
            .count()
    };
    let before = downloads(&log);
    let again = s.run(
        &["genome", "fetch", "-s", "toy_species", "--mirror", &base],
        &[],
    );
    assert_eq!(again.code, 0, "{again:?}");
    assert!(
        again.stderr.contains("already present and verified"),
        "{again:?}"
    );
    assert_eq!(downloads(&log), before);
    assert_eq!(
        std::fs::read_to_string(s.user_registry()).unwrap(),
        registry
    );

    // `genome list` reads the same registry.
    let listed = s.run(&["genome", "list", "--json"], &[]);
    assert_eq!(listed.code, 0, "{listed:?}");
    let rows: serde_json::Value = serde_json::from_str(&listed.stdout).unwrap();
    assert_eq!(rows[0]["name"], NAME);
    assert_eq!(rows[0]["fasta_exists"], true);
    assert_eq!(rows[0]["source"]["release"], "110");
    assert!(listed.stderr.contains("the user's registry"), "{listed:?}");

    // `run` without -g finds the user's registry, says so, and records it in the lock.
    std::fs::write(s.work().join("tiny.upl"), PROTOCOL.replace("REF", NAME)).unwrap();
    let ran = s.run(&["run", "tiny.upl", "-o", "out"], &[]);
    assert_eq!(ran.code, 0, "{ran:?}");
    let note = format!(
        "note: reference registry {} (the user's registry)",
        s.user_registry().display()
    );
    assert!(ran.stderr.contains(&note), "{ran:?}");
    assert!(
        !ran.stderr.contains("W0600"),
        "fetch keys are understood: {ran:?}"
    );
    assert_eq!(
        lock_registry(&s.work().join("out")),
        s.user_registry().display().to_string()
    );

    // ./genomes.yaml comes before the user's registry, $UPL_GENOMES before both.
    std::fs::copy(s.user_registry(), s.work().join("genomes.yaml")).unwrap();
    let ran = s.run(&["run", "tiny.upl", "-o", "out"], &[]);
    assert_eq!(ran.code, 0, "{ran:?}");
    assert!(
        ran.stderr.contains(
            "note: reference registry genomes.yaml (genomes.yaml of the current directory)"
        ),
        "{ran:?}"
    );
    assert_eq!(lock_registry(&s.work().join("out")), "genomes.yaml");
    let ran = s.run(
        &["run", "tiny.upl", "-o", "out"],
        &[("UPL_GENOMES", "elsewhere.yaml")],
    );
    assert_eq!(ran.code, 1, "{ran:?}");
    assert!(ran.stderr.contains("named by $UPL_GENOMES"), "{ran:?}");
    assert!(ran.stderr.contains("error[E0600]"), "{ran:?}");
    assert!(ran.stderr.contains("elsewhere.yaml"), "{ran:?}");

    // None at all: E0600 lists the places searched.
    std::fs::remove_file(s.work().join("genomes.yaml")).unwrap();
    std::fs::remove_file(s.user_registry()).unwrap();
    let ran = s.run(&["run", "tiny.upl", "-o", "out"], &[]);
    assert_eq!(ran.code, 1, "{ran:?}");
    assert!(ran.stderr.contains("error[E0600]"), "{ran:?}");
    assert!(ran.stderr.contains("$UPL_GENOMES (not set)"), "{ran:?}");
    assert!(
        ran.stderr
            .contains(&format!("{} (not found)", s.user_registry().display())),
        "{ran:?}"
    );
}

#[test]
fn fetch_resumes_a_partial_download_and_builds_the_native_index() {
    let s = Scratch::new("resume");
    let site = s.root.join("site");
    let fasta_gz = ensembl_site(&site, false);
    let (base, log) = serve(site);
    // An interrupted download: the first half of the FASTA.
    let dir = s.work().join("genomes/toy");
    std::fs::create_dir_all(&dir).unwrap();
    let half = fasta_gz.len() / 2;
    std::fs::write(dir.join(format!("{FASTA_GZ}.part")), &fasta_gz[..half]).unwrap();
    let registry = s.root.join("reg/genomes.yaml");
    let registry_arg = registry.display().to_string();
    let fetched = s.run(
        &[
            "genome",
            "fetch",
            "-s",
            "toy",
            "-r",
            "110",
            "--name",
            "toy",
            "--mirror",
            &base,
            "-g",
            &registry_arg,
            "--index",
            "native",
            "-t",
            "1",
        ],
        &[],
    );
    assert_eq!(fetched.code, 0, "{fetched:?}");
    assert!(fetched.stderr.contains("Resuming"), "{fetched:?}");
    let requests = log.lock().unwrap().clone();
    assert!(
        requests
            .iter()
            .any(|r| r.ends_with(&format!("{FASTA_GZ} range {half}"))),
        "{requests:?}"
    );
    // An explicit release: no VERSION request.
    assert!(
        !requests.iter().any(|r| r.contains("VERSION")),
        "{requests:?}"
    );
    assert_eq!(
        std::fs::read(dir.join("Toy_species.TOY1.dna.toplevel.fa")).unwrap(),
        std::fs::read(offt().join("offt.fa")).unwrap()
    );
    assert!(registry.is_file(), "-g FILE is created");
    assert!(!s.user_registry().exists());
    // `--index native`: `reference build` ran on the new entry.
    assert!(fetched.stdout.contains("native"), "{fetched:?}");
    assert!(dir.join("upl_transcript").is_dir(), "{fetched:?}");
    let listed = s.run(&["genome", "list", "-g", &registry_arg], &[]);
    assert!(
        listed
            .stdout
            .contains("native ready, native:genome missing"),
        "{listed:?}"
    );
}

#[test]
fn a_checksum_mismatch_fails_and_keeps_nothing() {
    let s = Scratch::new("corrupt");
    let site = s.root.join("site");
    ensembl_site(&site, true);
    let (base, _) = serve(site);
    let fetched = s.run(
        &[
            "genome",
            "fetch",
            "-s",
            "toy",
            "--mirror",
            &base,
            "-g",
            "genomes.yaml",
        ],
        &[],
    );
    assert_eq!(fetched.code, 1, "{fetched:?}");
    assert!(fetched.stderr.contains("checksum mismatch"), "{fetched:?}");
    let dir = s.work().join("genomes").join(NAME);
    assert!(!dir.join(FASTA_GZ).exists());
    assert!(!dir.join("Toy_species.TOY1.dna.toplevel.fa").exists());
    assert!(
        !s.work().join("genomes.yaml").exists(),
        "nothing registered"
    );

    // A dry run resolves the plan and downloads nothing.
    let dry = s.run(
        &[
            "genome",
            "fetch",
            "-s",
            "toy",
            "--mirror",
            &base,
            "--dry-run",
        ],
        &[],
    );
    assert_eq!(dry.code, 0, "{dry:?}");
    assert!(dry.stdout.contains("# Dry run"), "{dry:?}");
    assert!(dry.stdout.contains(&format!(
        "{base}/release-110/fasta/toy_species/dna/{FASTA_GZ}"
    )));
    assert!(!s.user_registry().exists());

    // An unknown species gets suggestions.
    let unknown = s.run(
        &["genome", "fetch", "-s", "toy_specie", "--mirror", &base],
        &[],
    );
    assert_eq!(unknown.code, 1);
    assert!(
        unknown.stderr.contains("Did you mean: toy_species"),
        "{unknown:?}"
    );
    let found = s.run(&["genome", "search", "toy", "--mirror", &base], &[]);
    assert_eq!(found.code, 0, "{found:?}");
    assert_eq!(found.stdout, "toy_species\tToy\tTOY1\ttaxid 99999\n");
}

#[test]
fn add_writes_an_entry_and_keeps_the_rest_of_the_registry() {
    let s = Scratch::new("add");
    let registry = s.work().join("genomes.yaml");
    let before = "# my genomes\nhg38:\n  fasta: /data/hg38.fa  # keep\n  gtf: /data/hg38.gtf\n\n# mouse\nmm39: {fasta: /data/mm39.fa}\n";
    std::fs::write(&registry, before).unwrap();
    let fasta = offt().join("offt.fa").display().to_string();
    let gtf = offt().join("offt.gtf").display().to_string();
    let added = s.run(
        &[
            "genome",
            "add",
            "mine",
            "--fasta",
            &fasta,
            "--gtf",
            &gtf,
            "--description",
            "test: a genome",
        ],
        &[],
    );
    assert_eq!(added.code, 0, "{added:?}");
    // ./genomes.yaml exists: it is the one written.
    assert!(
        added
            .stderr
            .contains("genomes.yaml of the current directory"),
        "{added:?}"
    );
    let text = std::fs::read_to_string(&registry).unwrap();
    assert!(text.starts_with(before), "{text}");
    assert!(
        text.contains("mine:\n  description: 'test: a genome'\n"),
        "{text}"
    );
    // Replacing `hg38` keeps the comments around it and the other entries.
    let again = s.run(
        &[
            "genome",
            "add",
            "hg38",
            "--fasta",
            &fasta,
            "--align-index",
            "bowtie2",
        ],
        &[],
    );
    assert_eq!(again.code, 0, "{again:?}");
    let text = std::fs::read_to_string(&registry).unwrap();
    assert!(text.starts_with("# my genomes\nhg38:\n  fasta: "), "{text}");
    assert!(
        text.contains("\n\n# mouse\nmm39: {fasta: /data/mm39.fa}\n"),
        "{text}"
    );
    assert!(!text.contains("/data/hg38"), "{text}");
    let listed = s.run(&["genome", "list"], &[]);
    assert_eq!(listed.code, 0, "{listed:?}");
    assert!(
        listed
            .stdout
            .contains("mine\n  description: test: a genome\n"),
        "{listed:?}"
    );
    assert!(
        listed.stdout.contains(&format!("  fasta: {fasta} (ok)")),
        "{listed:?}"
    );
    assert!(
        listed
            .stdout
            .contains("mm39\n  fasta: /data/mm39.fa (MISSING)"),
        "{listed:?}"
    );
    // The transcriptome form of 0.7.0 is refused with a pointer.
    let tx = s.run(
        &[
            "genome",
            "add",
            "tx",
            "--transcriptome",
            &fasta,
            "--records",
            &gtf,
        ],
        &[],
    );
    assert_eq!(tx.code, 2, "{tx:?}");
    assert!(tx.stderr.contains("uprobe genome add"), "{tx:?}");
    let empty = s.run(&["genome", "list"], &[("UPL_GENOMES", "none.yaml")]);
    assert_eq!(empty.code, 1, "{empty:?}");
}

#[test]
fn an_inline_reference_runs_without_a_registry() {
    let s = Scratch::new("inline");
    let refs = s.work().join("project/refs");
    std::fs::create_dir_all(&refs).unwrap();
    for f in ["offt.fa", "offt.gtf"] {
        std::fs::copy(offt().join(f), refs.join(f)).unwrap();
    }
    let protocol = PROTOCOL.replace(
        "reference REF",
        "reference offt(fasta: \"refs/offt.fa\", gtf: \"refs/offt.gtf\")",
    );
    std::fs::write(s.work().join("project/tiny.upl"), &protocol).unwrap();
    // Paths are relative to the protocol file, not to the working directory.
    let ran = s.run(&["run", "project/tiny.upl", "-o", "out"], &[]);
    assert_eq!(ran.code, 0, "{ran:?}");
    assert!(ran.stderr.contains("warning[W0016]"), "{ran:?}");
    assert!(!ran.stderr.contains("reference registry"), "{ran:?}");
    assert_eq!(
        lock_registry(&s.work().join("out")),
        serde_json::Value::Null
    );
    let lock: serde_json::Value = serde_json::from_str(
        &std::fs::read_to_string(s.work().join("out/tiny.lock.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(lock["reference"]["name"], "offt");
    assert!(lock["reference"]["fasta"]["path"]
        .as_str()
        .unwrap()
        .ends_with("project/refs/offt.fa"));

    let checked = s.run(&["check", "project/tiny.upl"], &[]);
    assert_eq!(checked.code, 0, "{checked:?}");
    assert!(checked.stdout.contains("ok, 1 warning(s)"), "{checked:?}");
    let explained = s.run(&["explain", "--json", "project/tiny.upl"], &[]);
    let json: serde_json::Value = serde_json::from_str(&explained.stdout).unwrap();
    assert_eq!(json["reference"]["files"]["fasta"], "refs/offt.fa");
    assert_eq!(
        json["reference"]["files"]["index_dir"],
        serde_json::Value::Null
    );
    let text = s.run(&["explain", "project/tiny.upl"], &[]);
    assert!(
        text.stdout
            .contains("reference offt(fasta: \"refs/offt.fa\", gtf: \"refs/offt.gtf\")\n"),
        "{text:?}"
    );
    let formatted = s.run(&["fmt", "--check", "project/tiny.upl"], &[]);
    assert_eq!(formatted.code, 0, "{formatted:?}");
    let plan = s.run(&["plan", "project/tiny.upl"], &[]);
    assert!(
        plan.stdout
            .starts_with("plan tiny: reference offt (inline)"),
        "{plan:?}"
    );

    // `reference build --protocol` builds the indexes of the inline reference, and `--fasta`
    // names one without a registry.
    let built = s.run(
        &[
            "reference",
            "build",
            "--protocol",
            "project/tiny.upl",
            "--index",
            "native",
        ],
        &[],
    );
    assert_eq!(built.code, 0, "{built:?}");
    assert!(refs.join("upl_transcript").is_dir(), "{built:?}");
    let shown = s.run(
        &[
            "reference",
            "--fasta",
            "project/refs/offt.fa",
            "--gtf",
            "project/refs/offt.gtf",
        ],
        &[],
    );
    assert_eq!(shown.code, 0, "{shown:?}");
    assert!(shown.stdout.contains("gene name(s)"), "{shown:?}");
}
