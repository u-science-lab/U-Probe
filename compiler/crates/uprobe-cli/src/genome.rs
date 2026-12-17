//! `uprobe-upl genome fetch | add | list | search`: download reference genomes and manage the
//! reference registry, after `uprobe genome` of U-Probe 0.7.0 (`uprobe/core/genome_fetch.py`).
//! The registry written is the one the other commands read (`-g`, `$UPL_GENOMES`,
//! `./genomes.yaml`, else the user's registry, created); divergences from 0.7.0 are listed in
//! `compiler/spec/yaml.md`, "Genome commands".

use crate::{reference_build, RefTarget};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::{Duration, Instant};
use upl_ref::registry::{self, Value};

const ENSEMBL_FTP: &str = "https://ftp.ensembl.org/pub";
const ENSEMBL_GENOMES_FTP: &str = "https://ftp.ensemblgenomes.ebi.ac.uk/pub";
const ENSEMBL_REST: &str = "https://rest.ensembl.org";
/// CLI division name and Ensembl division id (as in `species_<id>.txt`).
const DIVISIONS: [(&str, &str); 5] = [
    ("vertebrates", "EnsemblVertebrates"),
    ("plants", "EnsemblPlants"),
    ("fungi", "EnsemblFungi"),
    ("metazoa", "EnsemblMetazoa"),
    ("protists", "EnsemblProtists"),
];
const MANIFEST_NAME: &str = "genome_source.json";
const CHECKSUM_ALGORITHM: &str = "BSD sum (16-bit checksum, 1 KiB blocks)";
/// Folders and files derived from a genome next to it (removed by `fetch --force`).
pub(crate) const DERIVED: [&str; 10] = [
    "bowtie2_genome",
    "blast_genome",
    "mmseqs_genome",
    "bowtie2_transcript",
    "bowtie_transcript",
    "blast_transcript",
    "jf_genome",
    "upl_transcript",
    "upl_genome",
    "transcript.fa",
];
const ATTEMPTS: u32 = 3;
const CHUNK: usize = 1 << 20;

// Parsed once per process: the size of the `add` variant does not matter.
#[allow(clippy::large_enum_variant)]
#[derive(clap::Subcommand)]
pub enum GenomeCommand {
    /// Download an Ensembl genome FASTA and GTF and register them in the registry. Prefers
    /// the primary assembly FASTA, else toplevel; unmasked unless --soft-masked. Files are
    /// verified against Ensembl's CHECKSUMS, decompressed, and recorded with their release
    /// and URLs; a re-run skips verified files and resumes partial downloads. The entry is
    /// printed to standard output as YAML
    Fetch {
        /// Ensembl species name (homo_sapiens), display name (human) or taxonomy id (9606)
        #[arg(short, long)]
        species: String,
        /// Ensembl release number, or `latest` (resolved and recorded)
        #[arg(short, long, default_value = "latest")]
        release: String,
        /// Ensembl division; Ensembl Genomes divisions have their own release numbers
        #[arg(short, long, default_value = "vertebrates",
              value_parser = ["vertebrates", "plants", "fungi", "metazoa", "protists"])]
        division: String,
        /// Directory for genome files; each genome gets a sub-directory
        #[arg(short, long, default_value = "./genomes")]
        out: PathBuf,
        /// The registry to create or update [default: $UPL_GENOMES, ./genomes.yaml when it
        /// exists, else the user's registry ($XDG_CONFIG_HOME/uprobe/genomes.yaml or
        /// ~/.config/uprobe/genomes.yaml)]
        #[arg(short, long)]
        genomes: Option<PathBuf>,
        /// Entry name in the registry [default: <species>_<assembly>_e<release>]
        #[arg(long)]
        name: Option<String>,
        /// Comma-separated aligners recorded in the entry (`align_index` of U-Probe 0.7.0)
        /// [default: keep the existing value, else bowtie2, plus bowtie if bowtie-build is
        /// installed]
        #[arg(long)]
        align_index: Option<String>,
        /// Record `jellyfish: true` [default: keep the existing value, else on if jellyfish
        /// is installed]
        #[arg(long, conflicts_with = "no_jellyfish")]
        jellyfish: bool,
        /// Record `jellyfish: false`
        #[arg(long)]
        no_jellyfish: bool,
        /// Download the soft-masked FASTA (Ensembl dna_sm: repeats in lower case) instead of
        /// the unmasked one; the default name ends in _sm
        #[arg(long)]
        soft_masked: bool,
        /// Build indexes afterwards, as `uprobe-upl reference build NAME` does (its default
        /// set, or the --index list)
        #[arg(long)]
        build_index: bool,
        /// The indexes --build-index builds, as `reference build --index` takes them
        /// (e.g. `native`); implies --build-index
        #[arg(long, value_delimiter = ',')]
        index: Vec<String>,
        /// The back end the indexes are for, as `reference build --backend`
        #[arg(long, value_parser = ["external", "native", "auto"], default_value = "native")]
        backend: String,
        /// Threads of the index builders
        #[arg(short, long, default_value_t = 10)]
        threads: usize,
        /// Keep the downloaded .gz files
        #[arg(long)]
        keep_compressed: bool,
        /// Re-download verified files, and replace a different genome already in the target
        /// directory
        #[arg(long)]
        force: bool,
        /// Resolve release, species and URLs, print the plan, download nothing
        #[arg(long)]
        dry_run: bool,
        /// Base URL replacing https://ftp.ensembl.org/pub (or
        /// https://ftp.ensemblgenomes.ebi.ac.uk/pub for other divisions)
        #[arg(long)]
        mirror: Option<String>,
    },
    /// Register a genome FASTA and its GTF (files already on disk) as a registry entry; or,
    /// with --transcriptome and --records, a transcriptome FASTA and a transcript table: every
    /// FASTA record becomes a single-exon transcript of a synthetic GTF carrying the table's
    /// gene names, gene ids and MANE_Select / Ensembl_canonical tags, written with
    /// transcript.fa to the entry's own directory (as `uprobe genome add` of U-Probe 0.7.0)
    Add {
        /// Entry name in the registry
        name: String,
        /// The genome FASTA
        #[arg(
            long,
            required_unless_present = "transcriptome",
            conflicts_with = "transcriptome"
        )]
        fasta: Option<PathBuf>,
        /// The annotation (GTF)
        #[arg(long, conflicts_with = "transcriptome")]
        gtf: Option<PathBuf>,
        /// Transcriptome FASTA, one record per transcript (plain text; the header up to the
        /// first space is the transcript id)
        #[arg(long, requires = "records")]
        transcriptome: Option<PathBuf>,
        /// Transcript table (TSV, or CSV when named .csv; gzipped when named .gz) with the
        /// transcript id and gene name, and optionally gene id, tags (MANE_Select,
        /// Ensembl_canonical) and CDS start/end in the transcript
        #[arg(long, requires = "transcriptome")]
        records: Option<PathBuf>,
        /// With --transcriptome: directory for the files derived from the inputs; the entry
        /// gets a sub-directory [default: ./genomes]
        #[arg(short, long, requires = "transcriptome")]
        out: Option<PathBuf>,
        /// The registry to create or update [default: as `genome fetch`]
        #[arg(short, long)]
        genomes: Option<PathBuf>,
        /// Directory for the indexes and transcript.fa [default: next to the FASTA; with
        /// --transcriptome, the entry directory]
        #[arg(long)]
        index_dir: Option<PathBuf>,
        /// An index that already exists, e.g. bowtie_transcript=/data/bowtie/transcripts (the
        /// prefix given to bowtie); it is never rebuilt. Repeatable
        #[arg(long = "existing-index", value_name = "ALIGNER_KIND=PREFIX")]
        existing: Vec<String>,
        /// Table column with the transcript ids (FASTA record names)
        #[arg(long, requires = "transcriptome")]
        transcript_column: Option<String>,
        /// Table column with the gene names that targets are written with
        #[arg(long, requires = "transcriptome")]
        gene_column: Option<String>,
        /// Table column with gene ids [default: the gene name]
        #[arg(long, requires = "transcriptome")]
        gene_id_column: Option<String>,
        /// Table column with comma-separated GTF tags, e.g. MANE_Select,Ensembl_canonical
        #[arg(long, requires = "transcriptome")]
        tag_column: Option<String>,
        /// Table column that marks MANE Select transcripts (1/true/yes, or a value containing
        /// "Select")
        #[arg(long, requires = "transcriptome")]
        mane_column: Option<String>,
        /// Table column that marks Ensembl canonical transcripts (1/true/yes)
        #[arg(long, requires = "transcriptome")]
        canonical_column: Option<String>,
        /// FASTA records missing from the table: leave them out of the annotation and the
        /// off-target index, or keep each as a gene of its own [default: skip]
        #[arg(long, value_parser = ["skip", "include"], requires = "transcriptome")]
        unlisted: Option<String>,
        /// Comma-separated aligners recorded in the entry (`align_index` of U-Probe 0.7.0)
        #[arg(long)]
        align_index: Option<String>,
        /// Record `jellyfish: true`
        #[arg(long, conflicts_with = "no_jellyfish")]
        jellyfish: bool,
        /// Record `jellyfish: false`
        #[arg(long)]
        no_jellyfish: bool,
        /// Species recorded in the entry
        #[arg(long)]
        species: Option<String>,
        /// Description recorded in the entry
        #[arg(long, conflicts_with = "transcriptome")]
        description: Option<String>,
        /// Print the entry, write nothing
        #[arg(long)]
        dry_run: bool,
    },
    /// Show the registry's entries and whether their files and indexes exist
    List {
        /// The registry [default: $UPL_GENOMES, ./genomes.yaml, the user's registry]
        #[arg(short, long)]
        genomes: Option<PathBuf>,
        /// Print machine-readable JSON
        #[arg(long)]
        json: bool,
    },
    /// Find Ensembl species names by name, common name or taxonomy id
    Search {
        query: String,
        #[arg(short, long, default_value = "vertebrates",
              value_parser = ["vertebrates", "plants", "fungi", "metazoa", "protists"])]
        division: String,
        /// Ensembl release number or `latest`
        #[arg(short, long, default_value = "latest")]
        release: String,
        /// Maximum number of matches
        #[arg(long, default_value_t = 20)]
        limit: usize,
        /// Base URL replacing the Ensembl FTP `pub` URL
        #[arg(long)]
        mirror: Option<String>,
    },
}

pub fn run(command: &GenomeCommand) -> Result<ExitCode, ExitCode> {
    let fail = |e: String| {
        eprintln!("error: {e}");
        ExitCode::from(1)
    };
    match command {
        GenomeCommand::Fetch {
            species,
            release,
            division,
            out,
            genomes,
            name,
            align_index,
            jellyfish,
            no_jellyfish,
            soft_masked,
            build_index,
            index,
            backend,
            threads,
            keep_compressed,
            force,
            dry_run,
            mirror,
        } => {
            let request = FetchRequest {
                species,
                release,
                division,
                out,
                genomes: genomes.as_deref(),
                name: name.as_deref(),
                align_index: align_index.as_deref().map(split_list),
                jellyfish: flag(*jellyfish, *no_jellyfish),
                soft_masked: *soft_masked,
                keep_compressed: *keep_compressed,
                force: *force,
                dry_run: *dry_run,
                mirror: mirror.as_deref(),
            };
            let fetched = fetch(&request).map_err(fail)?;
            let build = *build_index || !index.is_empty();
            if *dry_run || !build {
                return Ok(ExitCode::SUCCESS);
            }
            let target = RefTarget {
                entry: fetched.entry,
                origin: fetched.registry.display().to_string(),
                registry: Some(fetched.registry),
            };
            let backend = upl_align::Backend::parse(backend).expect("clap: one of the three");
            reference_build(&target, index, None, *threads, None, backend).inspect_err(|_| {
                eprintln!(
                    "error: genome `{}` was downloaded and registered, but building indexes \
                     failed; re-run `uprobe-upl reference build {}`",
                    target.entry.name, target.entry.name
                );
            })
        }
        GenomeCommand::Add {
            name,
            fasta,
            gtf,
            transcriptome,
            records,
            out,
            genomes,
            index_dir,
            existing,
            transcript_column,
            gene_column,
            gene_id_column,
            tag_column,
            mane_column,
            canonical_column,
            unlisted,
            align_index,
            jellyfish,
            no_jellyfish,
            species,
            description,
            dry_run,
        } => {
            if let (Some(transcriptome), Some(records)) = (transcriptome, records) {
                let request = crate::transcriptome::Request {
                    name,
                    fasta: transcriptome,
                    records,
                    out: out.as_deref().unwrap_or(Path::new("./genomes")),
                    genomes: genomes.as_deref(),
                    index_dir: index_dir.as_deref(),
                    existing,
                    columns: crate::transcriptome::Columns {
                        transcript: transcript_column.as_deref(),
                        gene: gene_column.as_deref(),
                        gene_id: gene_id_column.as_deref(),
                        tag: tag_column.as_deref(),
                        mane: mane_column.as_deref(),
                        canonical: canonical_column.as_deref(),
                    },
                    unlisted_include: unlisted.as_deref() == Some("include"),
                    align_index: align_index
                        .as_deref()
                        .filter(|a| !a.is_empty())
                        .map(split_list),
                    jellyfish: flag(*jellyfish, *no_jellyfish).unwrap_or(false),
                    species: species.as_deref(),
                    dry_run: *dry_run,
                };
                crate::transcriptome::add(&request).map_err(fail)?;
                return Ok(ExitCode::SUCCESS);
            }
            let request = AddRequest {
                name,
                fasta: fasta.as_deref().expect("clap: required"),
                gtf: gtf.as_deref(),
                genomes: genomes.as_deref(),
                index_dir: index_dir.as_deref(),
                existing,
                align_index: align_index.as_deref().map(split_list),
                jellyfish: flag(*jellyfish, *no_jellyfish),
                species: species.as_deref(),
                description: description.as_deref(),
                dry_run: *dry_run,
            };
            add(&request).map_err(fail)?;
            Ok(ExitCode::SUCCESS)
        }
        GenomeCommand::List { genomes, json } => list(genomes.as_deref(), *json),
        GenomeCommand::Search {
            query,
            division,
            release,
            limit,
            mirror,
        } => search(query, division, release, *limit, mirror.as_deref()).map_err(fail),
    }
}

fn flag(on: bool, off: bool) -> Option<bool> {
    match (on, off) {
        (true, _) => Some(true),
        (_, true) => Some(false),
        _ => None,
    }
}

fn split_list(text: &str) -> Vec<String> {
    text.split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(String::from)
        .collect()
}

pub(crate) fn valid_name(name: &str) -> bool {
    let mut chars = name.chars();
    chars.next().is_some_and(|c| c.is_ascii_alphanumeric())
        && chars.all(|c| c.is_ascii_alphanumeric() || "._-".contains(c))
}

fn absolute(path: &Path) -> PathBuf {
    if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()
            .map(|d| d.join(path))
            .unwrap_or_else(|_| path.to_path_buf())
    }
}

/// `path` without `.` components, made absolute.
fn clean(path: &Path) -> PathBuf {
    absolute(path)
        .components()
        .filter(|c| !matches!(c, std::path::Component::CurDir))
        .collect()
}

fn on_path(program: &str) -> bool {
    std::env::var_os("PATH")
        .is_some_and(|paths| std::env::split_paths(&paths).any(|dir| dir.join(program).is_file()))
}

/// `align_index` of a new entry: bowtie2, plus bowtie when Bowtie 1 is installed (0.7.0).
pub(crate) fn default_align_index() -> Vec<String> {
    let mut out = vec!["bowtie2".to_string()];
    if on_path("bowtie-build") {
        out.push("bowtie".into());
    }
    out
}

// ---------------------------------------------------------------------------------------------
// HTTP

struct Http {
    agent: ureq::Agent,
}

enum Got {
    Text(String),
    Missing,
}

impl Http {
    fn new() -> Http {
        // `ring` keeps the build free of OpenSSL and of aws-lc's C toolchain; rustls deprecates
        // it only for its lack of post-quantum key exchange, which public downloads do not need.
        #[allow(deprecated)]
        let provider = std::sync::Arc::new(rustls::crypto::ring::default_provider());
        let tls = ureq::tls::TlsConfig::builder()
            .unversioned_rustls_crypto_provider(provider)
            .build();
        let agent = ureq::Agent::config_builder()
            .http_status_as_error(false)
            .timeout_connect(Some(Duration::from_secs(60)))
            .timeout_recv_response(Some(Duration::from_secs(60)))
            .user_agent(format!("uprobe-upl/{}", env!("CARGO_PKG_VERSION")))
            .tls_config(tls)
            .build()
            .into();
        Http { agent }
    }

    /// A small text file; `Missing` for HTTP 404.
    fn get_text(&self, url: &str, attempts: u32) -> Result<Got, String> {
        for attempt in 1..=attempts {
            match self.agent.get(url).call() {
                Ok(mut response) => {
                    let status = response.status().as_u16();
                    if status == 404 {
                        return Ok(Got::Missing);
                    }
                    if status != 200 {
                        return Err(format!("HTTP {status} for {url}"));
                    }
                    return response
                        .body_mut()
                        .with_config()
                        .limit(64 << 20)
                        .read_to_string()
                        .map(Got::Text)
                        .map_err(|e| format!("cannot read {url}: {e}"));
                }
                Err(e) if attempt == attempts => {
                    return Err(format!(
                        "cannot reach {url}: {e}. Check the network connection, or use --mirror"
                    ));
                }
                Err(_) => std::thread::sleep(Duration::from_secs(u64::from(attempt))),
            }
        }
        unreachable!("attempts >= 1")
    }

    fn text(&self, url: &str) -> Result<Option<String>, String> {
        Ok(match self.get_text(url, ATTEMPTS)? {
            Got::Text(t) => Some(t),
            Got::Missing => None,
        })
    }

    /// Downloads `url` to `dest` through `dest.part`, resuming a partial file with a range
    /// request; the part file is renamed when the transfer is complete.
    fn download(&self, url: &str, dest: &Path, size_hint: u64) -> Result<(), String> {
        let part = with_suffix(dest, ".part");
        let name = file_name(dest);
        for attempt in 1..=ATTEMPTS {
            let mut offset = std::fs::metadata(&part).map_or(0, |m| m.len());
            let mut request = self.agent.get(url);
            if offset > 0 {
                request = request.header("Range", format!("bytes={offset}-"));
            }
            let result = (|| -> Result<bool, Transfer> {
                let mut response = request.call().map_err(|e| Transfer::Retry(e.to_string()))?;
                let status = response.status().as_u16();
                if status == 416 && offset > 0 {
                    // The part file is complete already; the checksum decides.
                    return Ok(true);
                }
                if status != 200 && status != 206 {
                    return Err(Transfer::Fatal(format!(
                        "download failed: HTTP {status} for {url}"
                    )));
                }
                if offset > 0 && status != 206 {
                    offset = 0; // the server ignored the range: start over
                } else if offset > 0 {
                    eprintln!("Resuming {name} at {}", progress(offset, None));
                }
                let length = response
                    .headers()
                    .get("content-length")
                    .and_then(|v| v.to_str().ok())
                    .and_then(|v| v.parse::<u64>().ok());
                let total = length.map_or(size_hint, |l| offset + l);
                let mut file = std::fs::OpenOptions::new()
                    .create(true)
                    .write(true)
                    .append(offset > 0)
                    .truncate(offset == 0)
                    .open(&part)
                    .map_err(|e| {
                        Transfer::Fatal(format!("cannot write {}: {e}", part.display()))
                    })?;
                let mut reader = response.body_mut().as_reader();
                let mut buffer = vec![0u8; CHUNK];
                let (mut done, mut last) = (offset, Instant::now());
                loop {
                    let n = reader
                        .read(&mut buffer)
                        .map_err(|e| Transfer::Retry(e.to_string()))?;
                    if n == 0 {
                        break;
                    }
                    file.write_all(&buffer[..n]).map_err(|e| {
                        Transfer::Fatal(format!("cannot write {}: {e}", part.display()))
                    })?;
                    done += n as u64;
                    if last.elapsed() >= Duration::from_secs(10) {
                        last = Instant::now();
                        eprintln!("  {name}: {}", progress(done, Some(total)));
                    }
                }
                file.flush().map_err(|e| {
                    Transfer::Fatal(format!("cannot write {}: {e}", part.display()))
                })?;
                if length.is_some_and(|l| done < offset + l) {
                    return Err(Transfer::Retry("the transfer ended early".into()));
                }
                eprintln!("  {name}: {} downloaded", progress(done, Some(total)));
                Ok(true)
            })();
            match result {
                Ok(_) => {
                    return std::fs::rename(&part, dest)
                        .map_err(|e| format!("cannot rename {}: {e}", part.display()));
                }
                Err(Transfer::Fatal(e)) => return Err(e),
                Err(Transfer::Retry(e)) if attempt == ATTEMPTS => {
                    return Err(format!(
                        "download of {url} failed: {e}. Re-run the same command to resume from {}",
                        part.display()
                    ));
                }
                Err(Transfer::Retry(e)) => {
                    eprintln!(
                        "warning: download interrupted ({e}); retrying ({attempt}/{})",
                        ATTEMPTS - 1
                    );
                    std::thread::sleep(Duration::from_secs(2 * u64::from(attempt)));
                }
            }
        }
        unreachable!("attempts >= 1")
    }
}

enum Transfer {
    Retry(String),
    Fatal(String),
}

fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(suffix);
    PathBuf::from(s)
}

fn file_name(path: &Path) -> String {
    path.file_name()
        .map_or(String::new(), |n| n.to_string_lossy().into_owned())
}

fn progress(done: u64, total: Option<u64>) -> String {
    let mib = |n: u64| n as f64 / f64::from(1u32 << 20);
    match total.filter(|t| *t > 0) {
        Some(t) => format!(
            "{:.1} / {:.1} MiB ({:.0}%)",
            mib(done),
            mib(t),
            100.0 * done as f64 / t as f64
        ),
        None => format!("{:.1} MiB", mib(done)),
    }
}

// ---------------------------------------------------------------------------------------------
// Release, species, files

fn division_id(division: &str) -> Result<&'static str, String> {
    DIVISIONS
        .iter()
        .find(|(d, _)| *d == division)
        .map(|(_, id)| *id)
        .ok_or_else(|| {
            format!(
                "unsupported division `{division}`; choose from: vertebrates, plants, fungi, \
                 metazoa, protists (Ensembl Bacteria is not supported)"
            )
        })
}

fn base_url(division: &str, mirror: Option<&str>) -> String {
    let base = mirror.unwrap_or(if division == "vertebrates" {
        ENSEMBL_FTP
    } else {
        ENSEMBL_GENOMES_FTP
    });
    base.trim_end_matches('/').to_string()
}

fn release_root(division: &str, release: u32, mirror: Option<&str>) -> String {
    let base = base_url(division, mirror);
    if division == "vertebrates" {
        format!("{base}/release-{release}")
    } else {
        format!("{base}/{division}/release-{release}")
    }
}

/// An explicit release number; `latest` is read from the `VERSION` file of the FTP site, else
/// (without --mirror) from Ensembl REST.
fn resolve_release(
    http: &Http,
    release: &str,
    division: &str,
    mirror: Option<&str>,
) -> Result<u32, String> {
    let text = release.trim().to_ascii_lowercase();
    if text != "latest" && text != "current" {
        let number = text.trim_start_matches("release-");
        return number
            .parse::<u32>()
            .ok()
            .filter(|n| *n > 0)
            .ok_or_else(|| {
                format!("invalid release `{release}`: use a release number (e.g. 116) or `latest`")
            });
    }
    let base = base_url(division, mirror);
    match http.get_text(&format!("{base}/VERSION"), ATTEMPTS) {
        Ok(Got::Text(t)) if t.trim().parse::<u32>().is_ok() => {
            return Ok(t.trim().parse().expect("checked"));
        }
        Ok(_) => {}
        Err(e) => eprintln!("warning: cannot read {base}/VERSION: {e}"),
    }
    if mirror.is_none() {
        let endpoint = if division == "vertebrates" {
            "info/data"
        } else {
            "info/eg_version"
        };
        let url = format!("{ENSEMBL_REST}/{endpoint}?content-type=application/json");
        if let Ok(Got::Text(t)) = http.get_text(&url, 1) {
            let json: serde_json::Value = serde_json::from_str(&t).unwrap_or_default();
            let number = json["releases"]
                .as_array()
                .and_then(|r| r.iter().filter_map(serde_json::Value::as_u64).max())
                .or_else(|| json["version"].as_str().and_then(|v| v.parse().ok()))
                .or_else(|| json["version"].as_u64());
            if let Some(n) = number.and_then(|n| u32::try_from(n).ok()) {
                return Ok(n);
            }
        }
    }
    Err("cannot resolve the latest Ensembl release; pass an explicit --release number".into())
}

type Row = std::collections::BTreeMap<String, String>;

/// The rows of `species_<Division>.txt` of the release (empty when it is absent).
fn species_table(
    http: &Http,
    division: &str,
    release: u32,
    mirror: Option<&str>,
) -> Result<Vec<Row>, String> {
    let url = format!(
        "{}/species_{}.txt",
        release_root(division, release, mirror),
        division_id(division)?
    );
    let Some(text) = http.text(&url)? else {
        eprintln!("warning: species list not found ({url}); the species name is used as given");
        return Ok(Vec::new());
    };
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let Some(header) = lines.next() else {
        return Ok(Vec::new());
    };
    let header: Vec<&str> = header.trim_start_matches('#').split('\t').collect();
    Ok(lines
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            header
                .iter()
                .zip(l.split('\t'))
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect()
        })
        .collect())
}

fn norm(text: &str) -> String {
    let mut out = String::new();
    let mut gap = false;
    for c in text.trim().to_lowercase().chars() {
        if c.is_whitespace() || c == '-' {
            gap = true;
        } else {
            if gap {
                out.push('_');
            }
            gap = false;
            out.push(c);
        }
    }
    if gap {
        out.push('_');
    }
    out
}

fn field<'r>(row: &'r Row, key: &str) -> &'r str {
    row.get(key).map_or("", String::as_str)
}

/// Similarity of two words, 0 to 1: one minus the edit distance over the longer length.
fn similarity(a: &str, b: &str) -> f64 {
    let (a, b): (Vec<char>, Vec<char>) = (a.chars().collect(), b.chars().collect());
    let longest = a.len().max(b.len());
    if longest == 0 {
        return 1.0;
    }
    let mut previous: Vec<usize> = (0..=b.len()).collect();
    for (i, ca) in a.iter().enumerate() {
        let mut current = vec![i + 1];
        for (j, cb) in b.iter().enumerate() {
            let cost = usize::from(ca != cb);
            current.push(
                (previous[j] + cost)
                    .min(previous[j + 1] + 1)
                    .min(current[j] + 1),
            );
        }
        previous = current;
    }
    1.0 - previous[b.len()] as f64 / longest as f64
}

/// Species whose name, display name or taxonomy id matches `query`, then close spellings.
fn search_species<'t>(query: &str, table: &'t [Row], limit: usize) -> Vec<&'t Row> {
    let q = norm(query);
    let mut hits: Vec<&Row> = table
        .iter()
        .filter(|r| {
            field(r, "species").contains(&q)
                || norm(field(r, "name")).contains(&q)
                || field(r, "taxonomy_id") == q
        })
        .collect();
    hits.sort_by_key(|r| {
        let species = field(r, "species");
        (
            !(species == q || norm(field(r, "name")) == q),
            !species.starts_with(&q),
            species.len(),
        )
    });
    let mut close: Vec<(f64, &Row)> = table
        .iter()
        .filter(|r| !hits.iter().any(|h| std::ptr::eq(*h, *r)))
        .map(|r| {
            let score =
                similarity(&q, field(r, "species")).max(similarity(&q, &norm(field(r, "name"))));
            (score, r)
        })
        .filter(|(score, _)| *score >= 0.6)
        .collect();
    close.sort_by(|a, b| b.0.total_cmp(&a.0));
    hits.extend(close.into_iter().map(|(_, r)| r));
    hits.truncate(limit);
    hits
}

/// The row of a production name (homo_sapiens), display name (Human) or taxonomy id.
fn resolve_species(
    query: &str,
    table: &[Row],
    division: &str,
    release: u32,
) -> Result<Row, String> {
    let q = norm(query);
    if table.is_empty() {
        return Ok(Row::from([
            ("species".to_string(), q),
            ("name".to_string(), query.to_string()),
        ]));
    }
    let mut matches: Vec<&Row> = table.iter().filter(|r| field(r, "species") == q).collect();
    if matches.is_empty() {
        matches = table
            .iter()
            .filter(|r| norm(field(r, "name")) == q)
            .collect();
    }
    if matches.is_empty() && q.chars().all(|c| c.is_ascii_digit()) {
        matches = table
            .iter()
            .filter(|r| field(r, "taxonomy_id") == q)
            .collect();
    }
    let place = format!("Ensembl {division} release {release}");
    match matches.as_slice() {
        [one] => Ok((*one).clone()),
        [] => {
            let mut message = format!("species `{query}` not found in {place}.");
            let suggestions = search_species(query, table, 5);
            if !suggestions.is_empty() {
                let names: Vec<String> = suggestions
                    .iter()
                    .map(|r| format!("{} ({})", field(r, "species"), field(r, "name")))
                    .collect();
                message.push_str(&format!(" Did you mean: {}?", names.join(", ")));
            }
            message.push_str(&format!(
                " Search with `uprobe-upl genome search <term> --division {division}`; \
                 non-vertebrates need --division plants|fungi|metazoa|protists."
            ));
            Err(message)
        }
        several => {
            let names: Vec<&str> = several
                .iter()
                .take(10)
                .map(|r| field(r, "species"))
                .collect();
            Err(format!(
                "`{query}` matches several species in {place}: {}. Pass one of them to --species",
                names.join(", ")
            ))
        }
    }
}

/// Ensembl Genomes keeps many species in `<division>_<clade>_collection/` directories.
fn species_path(row: &Row) -> String {
    let core_db = field(row, "core_db");
    let species = field(row, "species");
    match core_db.split_once("_core_") {
        Some((collection, _)) if core_db.contains("_collection_core_") => {
            format!("{collection}/{species}")
        }
        _ => species.to_string(),
    }
}

/// `{file name: (checksum, 1 KiB blocks)}` of a CHECKSUMS file.
fn parse_checksums(text: &str) -> Vec<(String, (u32, u64))> {
    text.lines()
        .filter_map(|line| {
            let mut parts = line.split_whitespace();
            let sum = parts.next()?.parse::<u32>().ok()?;
            let blocks = parts.next()?.parse::<u64>().ok()?;
            let name = parts.collect::<Vec<_>>().join(" ");
            (!name.is_empty()).then_some((name, (sum, blocks)))
        })
        .collect()
}

fn fmt_checksum(value: (u32, u64)) -> String {
    format!("{:05} {}", value.0, value.1)
}

/// BSD `sum` of a file: (16-bit rotating checksum, size in 1 KiB blocks), as Ensembl's
/// CHECKSUMS files list it.
pub fn bsd_sum(path: &Path) -> std::io::Result<(u32, u64)> {
    let mut file = std::fs::File::open(path)?;
    let mut buffer = vec![0u8; CHUNK];
    let (mut checksum, mut size) = (0u32, 0u64);
    loop {
        let n = file.read(&mut buffer)?;
        if n == 0 {
            break;
        }
        size += n as u64;
        for &byte in &buffer[..n] {
            checksum = (((checksum >> 1) | ((checksum & 1) << 15)) + u32::from(byte)) & 0xFFFF;
        }
    }
    Ok((checksum, size.div_ceil(1024)))
}

struct Remote {
    kind: &'static str,
    url: String,
    name: String,
    checksum: (u32, u64),
}

impl Remote {
    fn local_name(&self) -> &str {
        self.name.strip_suffix(".gz").unwrap_or(&self.name)
    }
}

struct Plan {
    division: String,
    release: u32,
    species: String,
    display_name: String,
    assembly: String,
    sequence: String,
    masking: &'static str,
    fasta: Remote,
    gtf: Remote,
}

impl Plan {
    fn to_entry(&self) -> Vec<(String, Value)> {
        let file = |f: &Remote| {
            Value::Map(vec![
                ("url".into(), Value::Str(f.url.clone())),
                ("checksum".into(), Value::Str(fmt_checksum(f.checksum))),
                (
                    "compressed_mib".into(),
                    Value::Raw(format!("{:.1}", f.checksum.1 as f64 / 1024.0)),
                ),
            ])
        };
        vec![
            ("division".into(), Value::Str(self.division.clone())),
            ("release".into(), Value::Int(i64::from(self.release))),
            ("species".into(), Value::Str(self.species.clone())),
            ("display_name".into(), Value::Str(self.display_name.clone())),
            ("assembly".into(), Value::Str(self.assembly.clone())),
            ("sequence".into(), Value::Str(self.sequence.clone())),
            ("masking".into(), Value::Str(self.masking.into())),
            (
                "files".into(),
                Value::Map(vec![
                    ("fasta".into(), file(&self.fasta)),
                    ("gtf".into(), file(&self.gtf)),
                ]),
            ),
        ]
    }
}

/// (sequence type, FASTA name, GTF name, assembly) from the CHECKSUMS listings. The primary
/// assembly is preferred; most non-human genomes have only the toplevel FASTA.
fn select_files(
    dna: &[(String, (u32, u64))],
    gtf: &[(String, (u32, u64))],
    release: u32,
    soft_masked: bool,
) -> Result<(String, String, String, String), String> {
    let kind = if soft_masked { "dna_sm" } else { "dna" };
    let mut chosen = None;
    for sequence in ["primary_assembly", "toplevel"] {
        let suffix = format!(".{kind}.{sequence}.fa.gz");
        let mut names: Vec<&str> = dna
            .iter()
            .map(|(n, _)| n.as_str())
            .filter(|n| n.ends_with(&suffix))
            .collect();
        names.sort_unstable();
        if let Some(first) = names.first() {
            chosen = Some((sequence, first.to_string(), suffix));
            break;
        }
    }
    let Some((sequence, fasta, suffix)) = chosen else {
        return Err(format!(
            "no *.{kind}.primary_assembly.fa.gz or *.{kind}.toplevel.fa.gz file is listed in \
             CHECKSUMS"
        ));
    };
    let prefix = fasta[..fasta.len() - suffix.len()].to_string(); // <Species>.<Assembly>
    let mut gtf_name = format!("{prefix}.{release}.gtf.gz");
    if !gtf.iter().any(|(n, _)| *n == gtf_name) {
        // The plain annotation is <Species>.<Assembly>.<N>.gtf.gz; variants (.chr, .abinitio,
        // .chr_patch_hapl_scaff) end otherwise. Worm, fly and yeast in Ensembl use the
        // Ensembl Genomes release as N.
        let names: Vec<&str> = gtf
            .iter()
            .map(|(n, _)| n.as_str())
            .filter(|n| {
                n.strip_prefix(&format!("{prefix}."))
                    .and_then(|rest| rest.strip_suffix(".gtf.gz"))
                    .is_some_and(|mid| !mid.is_empty() && mid.chars().all(|c| c.is_ascii_digit()))
            })
            .collect();
        let [only] = names.as_slice() else {
            let all: Vec<&str> = gtf.iter().map(|(n, _)| n.as_str()).collect();
            return Err(format!(
                "cannot identify the GTF for {prefix} among: {}",
                if all.is_empty() {
                    "none".to_string()
                } else {
                    all.join(", ")
                }
            ));
        };
        gtf_name = only.to_string();
    }
    let assembly = prefix.split_once('.').map_or("", |(_, a)| a).to_string();
    Ok((sequence.to_string(), fasta, gtf_name, assembly))
}

fn plan_fetch(http: &Http, r: &FetchRequest) -> Result<Plan, String> {
    division_id(r.division)?;
    let release = resolve_release(http, r.release, r.division, r.mirror)?;
    let root = release_root(r.division, release, r.mirror);
    let table = species_table(http, r.division, release, r.mirror)?;
    let row = resolve_species(r.species, &table, r.division, release)?;
    let path = species_path(&row);
    let species = field(&row, "species").to_string();
    let (dna_dir, gtf_dir) = (
        format!("{root}/fasta/{path}/dna"),
        format!("{root}/gtf/{path}"),
    );
    let Some(dna_text) = http.text(&format!("{dna_dir}/CHECKSUMS"))? else {
        return Err(format!(
            "no genome FASTA for `{species}` in Ensembl {} release {release} ({dna_dir}/CHECKSUMS \
             not found). Check the species (`uprobe-upl genome search`), --division and \
             --release; Ensembl Genomes divisions have their own release numbers",
            r.division
        ));
    };
    let Some(gtf_text) = http.text(&format!("{gtf_dir}/CHECKSUMS"))? else {
        return Err(format!(
            "no GTF annotation for `{species}` in Ensembl {} release {release} \
             ({gtf_dir}/CHECKSUMS not found)",
            r.division
        ));
    };
    let (dna_sums, gtf_sums) = (parse_checksums(&dna_text), parse_checksums(&gtf_text));
    let (sequence, fasta, gtf, assembly) =
        select_files(&dna_sums, &gtf_sums, release, r.soft_masked)?;
    let sum = |list: &[(String, (u32, u64))], name: &str| {
        list.iter()
            .find(|(n, _)| n == name)
            .map(|(_, s)| *s)
            .expect("selected from the list")
    };
    let display_name = match field(&row, "name") {
        "" => species.clone(),
        name => name.to_string(),
    };
    Ok(Plan {
        division: r.division.to_string(),
        release,
        species,
        display_name,
        assembly,
        sequence,
        masking: if r.soft_masked { "soft" } else { "none" },
        fasta: Remote {
            kind: "fasta",
            url: format!("{dna_dir}/{fasta}"),
            checksum: sum(&dna_sums, &fasta),
            name: fasta,
        },
        gtf: Remote {
            kind: "gtf",
            url: format!("{gtf_dir}/{gtf}"),
            checksum: sum(&gtf_sums, &gtf),
            name: gtf,
        },
    })
}

/// e.g. homo_sapiens_GRCh38_e116; Ensembl Genomes: arabidopsis_thaliana_TAIR10_eg63;
/// soft-masked: ..._sm.
fn default_name(plan: &Plan) -> String {
    let tag = if plan.division == "vertebrates" {
        "e"
    } else {
        "eg"
    };
    let release = format!("{tag}{}", plan.release);
    let parts = [
        plan.species.as_str(),
        plan.assembly.as_str(),
        release.as_str(),
        if plan.masking == "soft" { "sm" } else { "" },
    ];
    parts
        .iter()
        .filter(|p| !p.is_empty())
        .copied()
        .collect::<Vec<_>>()
        .join("_")
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || "._-".contains(c) {
                c
            } else {
                '_'
            }
        })
        .collect()
}

// ---------------------------------------------------------------------------------------------
// fetch

struct FetchRequest<'a> {
    species: &'a str,
    release: &'a str,
    division: &'a str,
    out: &'a Path,
    genomes: Option<&'a Path>,
    name: Option<&'a str>,
    align_index: Option<Vec<String>>,
    jellyfish: Option<bool>,
    soft_masked: bool,
    keep_compressed: bool,
    force: bool,
    dry_run: bool,
    mirror: Option<&'a str>,
}

struct Fetched {
    entry: upl_ref::Entry,
    registry: PathBuf,
}

/// UTC time as `2026-12-16T10:00:00+00:00`.
fn now_utc() -> String {
    let seconds = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs());
    let (days, rest) = (seconds / 86_400, seconds % 86_400);
    // Days to civil date (H. Hinnant's algorithm).
    let z = days as i64 + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = yoe + era * 400 + i64::from(month <= 2);
    format!(
        "{year:04}-{month:02}-{day:02}T{:02}:{:02}:{:02}+00:00",
        rest / 3600,
        rest / 60 % 60,
        rest % 60
    )
}

fn read_manifest(directory: &Path) -> serde_json::Value {
    let path = directory.join(MANIFEST_NAME);
    match std::fs::read_to_string(&path) {
        Ok(text) => match serde_json::from_str::<serde_json::Value>(&text) {
            Ok(v) if v.is_object() => v,
            _ => {
                eprintln!("warning: ignoring unreadable {}", path.display());
                serde_json::json!({})
            }
        },
        Err(_) => serde_json::json!({}),
    }
}

fn write_manifest(directory: &Path, manifest: &serde_json::Value) -> Result<(), String> {
    registry::write_atomic(&directory.join(MANIFEST_NAME), &format!("{manifest:#}\n"))
        .map_err(|e| e.to_string())
}

/// Whether `directory` holds another genome or release, which `--force` replaces.
fn needs_replace(
    directory: &Path,
    manifest: &serde_json::Value,
    plan: &Plan,
    force: bool,
) -> Result<bool, String> {
    if manifest.as_object().is_none_or(|m| m.is_empty()) {
        return Ok(false);
    }
    let same = manifest["division"] == plan.division
        && manifest["release"] == plan.release
        && manifest["species"] == plan.species
        && manifest["assembly"] == plan.assembly
        && manifest["sequence"] == plan.sequence
        && manifest["masking"].as_str().unwrap_or("none") == plan.masking;
    if same {
        return Ok(false);
    }
    let text = |key: &str| match &manifest[key] {
        serde_json::Value::String(s) => s.clone(),
        other => other.to_string(),
    };
    let held = format!(
        "{} {} (Ensembl {} release {}, {}{})",
        text("species"),
        text("assembly"),
        text("division"),
        text("release"),
        text("sequence"),
        if manifest["masking"] == "soft" {
            ", soft-masked"
        } else {
            ""
        }
    );
    if !force {
        return Err(format!(
            "{} already holds {held}. Choose another --name or --out, or pass --force to replace \
             it (its files and indexes are deleted)",
            directory.display()
        ));
    }
    eprintln!(
        "warning: --force: {held} in {} is replaced",
        directory.display()
    );
    Ok(true)
}

/// Deletes a previous genome's files and the indexes derived from them.
fn clear_directory(directory: &Path, manifest: &serde_json::Value) {
    if let Some(files) = manifest["files"].as_object() {
        for record in files.values() {
            if let Some(path) = record["path"].as_str() {
                let _ = std::fs::remove_file(directory.join(path));
            }
        }
    }
    for name in DERIVED {
        let path = directory.join(name);
        if path.is_dir() {
            let _ = std::fs::remove_dir_all(&path);
        } else {
            let _ = std::fs::remove_file(&path);
        }
    }
    if let Ok(entries) = std::fs::read_dir(directory) {
        for entry in entries.flatten() {
            if entry.path().extension().is_some_and(|e| e == "fai") {
                let _ = std::fs::remove_file(entry.path());
            }
        }
    }
}

/// Downloads, verifies and decompresses one file; returns its manifest record.
fn fetch_file(
    http: &Http,
    remote: &Remote,
    directory: &Path,
    record: &serde_json::Value,
    force: bool,
    keep_compressed: bool,
) -> Result<serde_json::Value, String> {
    let target = directory.join(remote.local_name());
    let gz = directory.join(&remote.name);
    let expected = fmt_checksum(remote.checksum);
    let verified = record["file"] == remote.name.as_str()
        && record["checksum"] == expected.as_str()
        && std::fs::metadata(&target).is_ok_and(|m| m.is_file() && record["size"] == m.len());
    if !force && verified {
        eprintln!(
            "{}: already present and verified, skipping",
            file_name(&target)
        );
        return Ok(record.clone());
    }
    if force {
        let _ = std::fs::remove_file(&gz);
        let _ = std::fs::remove_file(with_suffix(&gz, ".part"));
    }
    for attempt in 1..=2 {
        if gz.is_file() {
            eprintln!("Found {}; verifying it instead of downloading", remote.name);
        } else {
            eprintln!(
                "Downloading {} (~{:.1} MiB)",
                remote.url,
                remote.checksum.1 as f64 / 1024.0
            );
            http.download(&remote.url, &gz, remote.checksum.1 * 1024)?;
        }
        let actual = bsd_sum(&gz).map_err(|e| format!("cannot read {}: {e}", gz.display()))?;
        if actual == remote.checksum {
            eprintln!(
                "{}: checksum OK ({expected}, {CHECKSUM_ALGORITHM})",
                remote.name
            );
            break;
        }
        let _ = std::fs::remove_file(&gz);
        let message = format!(
            "checksum mismatch for {}: CHECKSUMS lists {expected}, the download has {}",
            remote.name,
            fmt_checksum(actual)
        );
        if attempt == 2 {
            return Err(format!(
                "{message}. The corrupt file was deleted; re-run the command to download it \
                 again, or try another --mirror"
            ));
        }
        eprintln!("warning: {message}; downloading it again");
    }
    // The FASTA reader and the index builders need plain files (Ensembl's .gz is not BGZF).
    eprintln!("Decompressing {}", remote.name);
    let tmp = with_suffix(&target, ".part");
    let result = (|| -> std::io::Result<()> {
        let input = std::fs::File::open(&gz)?;
        let mut decoder = flate2::read::MultiGzDecoder::new(std::io::BufReader::new(input));
        let mut output = std::io::BufWriter::new(std::fs::File::create(&tmp)?);
        std::io::copy(&mut decoder, &mut output)?;
        output.flush()
    })();
    if let Err(e) = result {
        let _ = std::fs::remove_file(&tmp);
        return Err(format!("cannot decompress {}: {e}", gz.display()));
    }
    std::fs::rename(&tmp, &target)
        .map_err(|e| format!("cannot write {}: {e}", target.display()))?;
    if !keep_compressed {
        let _ = std::fs::remove_file(&gz);
    }
    let size = std::fs::metadata(&target).map_or(0, |m| m.len());
    Ok(serde_json::json!({
        "url": remote.url, "file": remote.name, "checksum": expected,
        "path": remote.local_name(), "size": size, "fetched_at": now_utc(),
    }))
}

/// The registry, read if it exists (an empty one otherwise).
pub(crate) fn read_registry(path: &Path) -> Result<(String, upl_ref::Registry), String> {
    let text = match std::fs::read_to_string(path) {
        Ok(text) => text,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => String::new(),
        Err(e) => return Err(format!("cannot read {}: {e}", path.display())),
    };
    let parsed = upl_ref::Registry::parse(&text, path).map_err(|e| e.to_string())?;
    Ok((text, parsed))
}

/// The keys of an existing entry that the new one keeps: those `genome` does not set.
fn kept_keys(existing: Option<&upl_ref::Entry>, set: &[&str]) -> Vec<(String, Value)> {
    let Some(existing) = existing else {
        return Vec::new();
    };
    let mut out = Vec::new();
    if let Some(dir) = existing
        .index_dir
        .as_ref()
        .filter(|_| !set.contains(&"index_dir"))
    {
        out.push(("index_dir".into(), Value::Str(dir.display().to_string())));
    }
    if !existing.indexes.is_empty() && !set.contains(&"indexes") {
        let items: Vec<String> = existing
            .indexes
            .iter()
            .map(|(k, p)| format!("{k}: {}", registry::yaml_scalar(&p.display().to_string())))
            .collect();
        out.push((
            "indexes".into(),
            Value::Raw(format!("{{{}}}", items.join(", "))),
        ));
    }
    for (key, value) in &existing.values {
        if key.contains('.') || set.contains(&key.as_str()) {
            continue;
        }
        let v = if value.starts_with('[') {
            Value::Raw(value.clone())
        } else {
            Value::Str(value.clone())
        };
        out.push((key.clone(), v));
    }
    out
}

/// `align_index` and `jellyfish` of the entry: as given, else as the existing entry has them,
/// else the defaults of 0.7.0.
fn index_keys(
    existing: Option<&upl_ref::Entry>,
    align_index: Option<&[String]>,
    jellyfish: Option<bool>,
    jellyfish_default: bool,
) -> Vec<(String, Value)> {
    let aligners = match (align_index, existing.and_then(|e| e.value("align_index"))) {
        (Some(list), _) => Value::List(list.to_vec()),
        (None, Some(kept)) => match kept.strip_prefix('[').and_then(|k| k.strip_suffix(']')) {
            Some(items) => Value::List(split_list(items)),
            None => Value::Raw(kept.to_string()),
        },
        (None, None) => Value::List(default_align_index()),
    };
    let jellyfish = match (jellyfish, existing.and_then(|e| e.value("jellyfish"))) {
        (Some(on), _) => Value::Bool(on),
        (None, Some(kept)) => Value::Raw(kept.to_string()),
        (None, None) => Value::Bool(jellyfish_default),
    };
    vec![
        ("align_index".into(), aligners),
        ("jellyfish".into(), jellyfish),
    ]
}

/// Writes the entry into the registry; returns the entry as the registry reads it back.
pub(crate) fn register(
    path: &Path,
    text: &str,
    name: &str,
    keys: &[(String, Value)],
) -> Result<upl_ref::Entry, String> {
    let entry = registry::entry_text(name, keys);
    let updated = registry::upsert(text, name, &entry);
    let parsed = upl_ref::Registry::parse(&updated, path)
        .map_err(|e| format!("the updated registry does not read back: {e}"))?;
    let read = parsed.resolve(name).map_err(|e| e.to_string())?.clone();
    if updated != text {
        registry::write_atomic(path, &updated).map_err(|e| e.to_string())?;
    }
    Ok(read)
}

fn fetch(r: &FetchRequest) -> Result<Fetched, String> {
    if let Some(name) = r.name.filter(|n| !valid_name(n)) {
        return Err(format!(
            "invalid genome name `{name}`: use letters, digits, `.`, `_` or `-`"
        ));
    }
    let http = Http::new();
    let plan = plan_fetch(&http, r)?;
    let name = r.name.map_or_else(|| default_name(&plan), String::from);
    let directory = clean(&r.out.join(&name));
    let located = registry::locate_for_writing(r.genomes).map_err(|e| e.to_string())?;
    let registry_path = located.path.clone();
    let mut manifest = read_manifest(&directory);
    let replace = needs_replace(&directory, &manifest, &plan, r.force)?;
    let (text, current) = read_registry(&registry_path)?;
    let existing = current.resolve(&name).ok();
    let fasta = directory.join(plan.fasta.local_name());
    if let Some(old) = existing
        .and_then(|e| e.fasta.as_ref())
        .filter(|p| **p != fasta)
    {
        eprintln!(
            "warning: entry `{name}` in {} points to {}; it is updated to the downloaded genome",
            registry_path.display(),
            old.display()
        );
    }
    let division = if plan.division == "vertebrates" {
        String::new()
    } else {
        format!("{} ", plan.division)
    };
    let masking = if plan.masking == "soft" {
        ", soft-masked"
    } else {
        ""
    };
    let mut source = vec![
        ("provider".to_string(), Value::Str("Ensembl".into())),
        ("division".into(), Value::Str(plan.division.clone())),
        ("release".into(), Value::Int(i64::from(plan.release))),
        ("assembly".into(), Value::Str(plan.assembly.clone())),
        ("sequence".into(), Value::Str(plan.sequence.clone())),
        ("fasta_url".into(), Value::Str(plan.fasta.url.clone())),
        ("gtf_url".into(), Value::Str(plan.gtf.url.clone())),
        (
            "manifest".into(),
            Value::Str(directory.join(MANIFEST_NAME).display().to_string()),
        ),
    ];
    if plan.masking != "none" {
        source.push(("masking".into(), Value::Str(plan.masking.into())));
    }
    let mut keys: Vec<(String, Value)> = vec![
        (
            "description".into(),
            Value::Str(format!(
                "{} {} (Ensembl {division}release {}, {}{masking})",
                plan.display_name, plan.assembly, plan.release, plan.sequence
            )),
        ),
        ("species".into(), Value::Str(plan.species.clone())),
        ("fasta".into(), Value::Str(fasta.display().to_string())),
        (
            "gtf".into(),
            Value::Str(directory.join(plan.gtf.local_name()).display().to_string()),
        ),
        ("out".into(), Value::Str(directory.display().to_string())),
    ];
    keys.extend(index_keys(
        existing,
        r.align_index.as_deref(),
        r.jellyfish,
        on_path("jellyfish"),
    ));
    keys.push(("source".into(), Value::Map(source)));
    let set: Vec<&str> = keys.iter().map(|(k, _)| k.as_str()).collect();
    let mut all = keys.clone();
    all.extend(kept_keys(existing, &set));
    if r.dry_run {
        let mut plan_text = String::from("# Dry run: nothing was downloaded.\n");
        plan_text.push_str(&registry::entry_text("plan", &plan.to_entry()));
        plan_text.push_str(&format!(
            "directory: {}\ngenomes_yaml: {}\nentry:\n",
            registry::yaml_scalar(&directory.display().to_string()),
            registry::yaml_scalar(&registry_path.display().to_string())
        ));
        for line in registry::entry_text(&name, &all).lines() {
            plan_text.push_str(&format!("  {line}\n"));
        }
        crate::emit(&plan_text);
        let entry = upl_ref::Entry::new(&name);
        return Ok(Fetched {
            entry,
            registry: registry_path,
        });
    }
    if replace {
        clear_directory(&directory, &manifest);
        manifest = serde_json::json!({});
    }
    std::fs::create_dir_all(&directory)
        .map_err(|e| format!("cannot create {}: {e}", directory.display()))?;
    let mut files = manifest["files"].as_object().cloned().unwrap_or_default();
    for remote in [&plan.fasta, &plan.gtf] {
        let previous = files.get(remote.kind).cloned().unwrap_or_default();
        let record = fetch_file(
            &http,
            remote,
            &directory,
            &previous,
            r.force,
            r.keep_compressed,
        )?;
        files.insert(remote.kind.into(), record);
        let manifest = serde_json::json!({
            "provider": "Ensembl", "division": plan.division, "release": plan.release,
            "species": plan.species, "display_name": plan.display_name, "assembly": plan.assembly,
            "sequence": plan.sequence, "masking": plan.masking,
            "checksum_algorithm": CHECKSUM_ALGORITHM, "files": files,
        });
        write_manifest(&directory, &manifest)?;
    }
    let entry = register(&registry_path, &text, &name, &all)?;
    eprintln!(
        "Genome `{name}` is registered in {} ({})",
        registry_path.display(),
        located.origin.describe()
    );
    let mut out = format!(
        "# Registered in {}; use `reference {name}` in your protocol.\n",
        registry_path.display()
    );
    out.push_str(&registry::entry_text(&name, &all));
    crate::emit(&out);
    Ok(Fetched {
        entry,
        registry: registry_path,
    })
}

// ---------------------------------------------------------------------------------------------
// add

struct AddRequest<'a> {
    name: &'a str,
    fasta: &'a Path,
    gtf: Option<&'a Path>,
    genomes: Option<&'a Path>,
    index_dir: Option<&'a Path>,
    existing: &'a [String],
    align_index: Option<Vec<String>>,
    jellyfish: Option<bool>,
    species: Option<&'a str>,
    description: Option<&'a str>,
    dry_run: bool,
}

fn add(r: &AddRequest) -> Result<(), String> {
    if !valid_name(r.name) {
        return Err(format!(
            "invalid genome name `{}`: use letters, digits, `.`, `_` or `-`",
            r.name
        ));
    }
    let existing_file = |path: &Path, what: &str| -> Result<PathBuf, String> {
        if path.is_file() {
            Ok(clean(path))
        } else {
            Err(format!("the {what} {} does not exist", path.display()))
        }
    };
    let fasta = existing_file(r.fasta, "FASTA")?;
    let gtf = r.gtf.map(|g| existing_file(g, "GTF")).transpose()?;
    let mut pointers = Vec::new();
    for item in r.existing {
        let Some((key, prefix)) = item
            .split_once('=')
            .map(|(k, p)| (k.trim(), p.trim()))
            .filter(|(k, p)| !k.is_empty() && !p.is_empty())
        else {
            return Err(format!(
                "--existing-index `{item}`: write ALIGNER_KIND=PREFIX, e.g. \
                 bowtie_transcript=/path/prefix"
            ));
        };
        pointers.push(format!(
            "{key}: {}",
            registry::yaml_scalar(&clean(Path::new(prefix)).display().to_string())
        ));
    }
    let located = registry::locate_for_writing(r.genomes).map_err(|e| e.to_string())?;
    let (text, current) = read_registry(&located.path)?;
    let existing = current.resolve(r.name).ok();
    let mut keys: Vec<(String, Value)> = Vec::new();
    if let Some(d) = r.description {
        keys.push(("description".into(), Value::Str(d.into())));
    }
    if let Some(s) = r.species {
        keys.push(("species".into(), Value::Str(s.into())));
    }
    keys.push(("fasta".into(), Value::Str(fasta.display().to_string())));
    if let Some(gtf) = &gtf {
        keys.push(("gtf".into(), Value::Str(gtf.display().to_string())));
    }
    if let Some(dir) = r.index_dir {
        keys.push((
            "index_dir".into(),
            Value::Str(clean(dir).display().to_string()),
        ));
    }
    if !pointers.is_empty() {
        keys.push((
            "indexes".into(),
            Value::Raw(format!("{{{}}}", pointers.join(", "))),
        ));
    }
    // 0.7.0 `genome add` leaves jellyfish off unless asked.
    keys.extend(index_keys(
        existing,
        r.align_index.as_deref(),
        r.jellyfish,
        false,
    ));
    let mut set: Vec<&str> = keys.iter().map(|(k, _)| k.as_str()).collect();
    // A new `add` replaces the files of the entry: no `gtf` kept from an older one.
    set.extend(["gtf", "source", "out"]);
    let mut all = keys.clone();
    all.extend(kept_keys(existing, &set));
    let entry_text = registry::entry_text(r.name, &all);
    if r.dry_run {
        crate::emit(&format!("# Dry run: nothing was written.\n{entry_text}"));
        return Ok(());
    }
    register(&located.path, &text, r.name, &all)?;
    eprintln!(
        "Genome `{}` is registered in {} ({})",
        r.name,
        located.path.display(),
        located.origin.describe()
    );
    crate::emit(&format!(
        "# Registered in {}; use `reference {}` in your protocol.\n{entry_text}",
        located.path.display(),
        r.name
    ));
    Ok(())
}

// ---------------------------------------------------------------------------------------------
// list, search

/// The indexes `list` reports, by `reference build --index` word.
const LIST_KINDS: [upl_align::index::Kind; 5] = [
    upl_align::index::Kind::NativeTranscript,
    upl_align::index::Kind::NativeGenome,
    upl_align::index::Kind::BowtieTranscript,
    upl_align::index::Kind::Bowtie2Transcript,
    upl_align::index::Kind::Bowtie2Genome,
];

fn list(genomes: Option<&Path>, json: bool) -> Result<ExitCode, ExitCode> {
    let found = crate::registry_for(genomes)?;
    let registry = upl_ref::Registry::load(&found.path).map_err(|e| {
        eprintln!("error: cannot read {}: {e}", found.path.display());
        ExitCode::from(1)
    })?;
    let mut rows = Vec::new();
    for entry in &registry.entries {
        let exists = |p: &Option<PathBuf>| p.as_ref().is_some_and(|p| p.is_file());
        let mut indexes = serde_json::Map::new();
        if let Ok(reference) = upl_align::index::Reference::from_entry(entry) {
            for kind in LIST_KINDS {
                let path = reference.path(kind);
                indexes.insert(
                    kind.word(),
                    serde_json::json!(upl_align::index::files(kind, &path).is_some()),
                );
            }
        }
        let source: serde_json::Map<String, serde_json::Value> = entry
            .values
            .iter()
            .filter_map(|(k, v)| {
                k.strip_prefix("source.")
                    .map(|k| (k.to_string(), serde_json::json!(v)))
            })
            .collect();
        rows.push(serde_json::json!({
            "name": entry.name,
            "species": entry.value("species"),
            "description": entry.value("description"),
            "fasta": entry.fasta.as_ref().map(|p| p.display().to_string()),
            "fasta_exists": exists(&entry.fasta),
            "gtf": entry.gtf.as_ref().map(|p| p.display().to_string()),
            "gtf_exists": exists(&entry.gtf),
            "index_dir": entry.index_dir.as_ref().map(|p| p.display().to_string()),
            "indexes": indexes,
            "jellyfish": entry.value("jellyfish") == Some("true"),
            "source": if source.is_empty() { serde_json::Value::Null } else { serde_json::Value::Object(source) },
        }));
    }
    if json {
        crate::emit(&format!("{:#}\n", serde_json::Value::Array(rows)));
        return Ok(ExitCode::SUCCESS);
    }
    let mut out = String::new();
    if rows.is_empty() {
        out.push_str(&format!("No genomes in {}.\n", found.path.display()));
    }
    let ok = |b: &serde_json::Value| {
        if b.as_bool() == Some(true) {
            "ok"
        } else {
            "MISSING"
        }
    };
    for row in &rows {
        out.push_str(&format!("{}\n", row["name"].as_str().unwrap_or("")));
        if let Some(d) = row["description"].as_str() {
            out.push_str(&format!("  description: {d}\n"));
        }
        match row["fasta"].as_str() {
            Some(f) => out.push_str(&format!("  fasta: {f} ({})\n", ok(&row["fasta_exists"]))),
            None => out.push_str("  fasta: none\n"),
        }
        match row["gtf"].as_str() {
            Some(g) => out.push_str(&format!("  gtf:   {g} ({})\n", ok(&row["gtf_exists"]))),
            None => out.push_str("  gtf:   none\n"),
        }
        if let Some(d) = row["index_dir"].as_str() {
            out.push_str(&format!("  index_dir: {d}\n"));
        }
        if let Some(indexes) = row["indexes"].as_object().filter(|i| !i.is_empty()) {
            let states: Vec<String> = indexes
                .iter()
                .map(|(k, v)| {
                    format!(
                        "{k} {}",
                        if v.as_bool() == Some(true) {
                            "ready"
                        } else {
                            "missing"
                        }
                    )
                })
                .collect();
            out.push_str(&format!("  indexes: {}\n", states.join(", ")));
        }
        out.push_str(&format!(
            "  jellyfish: {}\n",
            if row["jellyfish"] == true {
                "on"
            } else {
                "off"
            }
        ));
        if let Some(release) = row["source"]["release"].as_str() {
            out.push_str(&format!(
                "  source: {} {} release {release} ({})\n",
                row["source"]["provider"].as_str().unwrap_or("Ensembl"),
                row["source"]["division"].as_str().unwrap_or(""),
                row["source"]["fasta_url"].as_str().unwrap_or("")
            ));
        }
    }
    crate::emit(&out);
    Ok(ExitCode::SUCCESS)
}

fn search(
    query: &str,
    division: &str,
    release: &str,
    limit: usize,
    mirror: Option<&str>,
) -> Result<ExitCode, String> {
    let http = Http::new();
    division_id(division)?;
    let release = resolve_release(&http, release, division, mirror)?;
    let table = species_table(&http, division, release, mirror)?;
    if table.is_empty() {
        return Err(format!(
            "no species list is published for Ensembl {division} release {release}"
        ));
    }
    let rows = search_species(query, &table, limit);
    if rows.is_empty() {
        crate::emit(&format!(
            "No species matching '{query}' in Ensembl {division} release {release}.\n"
        ));
        return Ok(ExitCode::from(1));
    }
    let mut out = String::new();
    for row in rows {
        out.push_str(&format!(
            "{}\t{}\t{}\ttaxid {}\n",
            field(row, "species"),
            field(row, "name"),
            field(row, "assembly"),
            field(row, "taxonomy_id")
        ));
    }
    crate::emit(&out);
    Ok(ExitCode::SUCCESS)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn checksums_and_file_choice() {
        let dna = parse_checksums(
            "12345 100 Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz\n\
             00001 200 Homo_sapiens.GRCh38.dna.toplevel.fa.gz\n\
             00002 300 Homo_sapiens.GRCh38.dna_sm.toplevel.fa.gz\nREADME\n",
        );
        let gtf = parse_checksums(
            "1 1 Homo_sapiens.GRCh38.116.gtf.gz\n2 2 Homo_sapiens.GRCh38.116.chr.gtf.gz\n",
        );
        let (sequence, fasta, gtf_name, assembly) = select_files(&dna, &gtf, 116, false).unwrap();
        assert_eq!(sequence, "primary_assembly");
        assert_eq!(fasta, "Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz");
        assert_eq!(gtf_name, "Homo_sapiens.GRCh38.116.gtf.gz");
        assert_eq!(assembly, "GRCh38");
        let (sequence, fasta, ..) = select_files(&dna, &gtf, 116, true).unwrap();
        assert_eq!(
            (sequence.as_str(), fasta.as_str()),
            ("toplevel", "Homo_sapiens.GRCh38.dna_sm.toplevel.fa.gz")
        );
        // Worm, fly, yeast: the GTF carries another release number.
        let worm = parse_checksums("1 1 Caenorhabditis_elegans.WBcel235.63.gtf.gz\n");
        let dna = parse_checksums("1 1 Caenorhabditis_elegans.WBcel235.dna.toplevel.fa.gz\n");
        assert_eq!(
            select_files(&dna, &worm, 116, false).unwrap().2,
            "Caenorhabditis_elegans.WBcel235.63.gtf.gz"
        );
        assert_eq!(fmt_checksum((42, 7)), "00042 7");
    }

    #[test]
    fn species_resolution() {
        let row = |s: &str, n: &str, t: &str| {
            Row::from([
                ("species".to_string(), s.to_string()),
                ("name".to_string(), n.to_string()),
                ("taxonomy_id".to_string(), t.to_string()),
            ])
        };
        let table = vec![
            row("homo_sapiens", "Human", "9606"),
            row("mus_musculus", "Mouse", "10090"),
        ];
        assert_eq!(
            field(
                &resolve_species("Human", &table, "vertebrates", 1).unwrap(),
                "species"
            ),
            "homo_sapiens"
        );
        assert_eq!(
            field(
                &resolve_species("10090", &table, "vertebrates", 1).unwrap(),
                "species"
            ),
            "mus_musculus"
        );
        let err = resolve_species("homo_sapien", &table, "vertebrates", 1).unwrap_err();
        assert!(err.contains("Did you mean: homo_sapiens"), "{err}");
        assert_eq!(norm(" Homo  sapiens-x "), "homo_sapiens_x");
    }

    #[test]
    fn dates() {
        let now = now_utc();
        assert_eq!(now.len(), 25, "{now}");
        assert!(now.ends_with("+00:00"));
    }
}
