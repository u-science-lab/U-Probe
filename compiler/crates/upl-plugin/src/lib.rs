//! Plugins for external UPL measurements and selection steps.
//!
//! Two parts (see `compiler/spec/extern.md`, sections 4 and 6):
//!
//! - [`Registry`]: the per-user list of registered plugins (`plugins.toml`), with the resolved
//!   executable path and content hashes. A UPL file can only name a plugin that is in it.
//! - [`Client`]: one long-lived child process speaking the JSON-lines wire protocol, with every
//!   response validated before it is handed to the compiler.

pub mod cache;
mod client;
mod error;
mod registry;
mod signature;

pub use client::{Client, Hello, MeasureBatch, Mismatch, Options, StderrSink, PROTOCOL};
pub use error::PluginError;
pub use registry::{
    default_config_dir, sha256_file, Entry, FileHash, Registry, DEFAULT_TIMEOUT_SECS, REGISTRY_FILE,
};
pub use signature::{normalize_signature, parse_signature, Kind, Signature};
