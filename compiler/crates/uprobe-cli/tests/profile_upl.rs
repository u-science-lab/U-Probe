//! `run FILE.upl --profile uprobe` (`compiler/spec/yaml.md` 3a): the 0.7.0 names for the
//! columns that have one, every other column of the UPL table under its UPL name.

use std::path::{Path, PathBuf};
use std::process::Command;

fn scratch(name: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("uprobe-upl-profile-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn run_in(dir: &Path, args: &[&str]) -> (i32, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap();
    (
        out.status.code().unwrap_or(-1),
        String::from_utf8_lossy(&out.stderr).into_owned(),
    )
}

/// Header and columns of a TSV.
fn columns(path: &Path) -> Vec<(String, Vec<String>)> {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
    header
        .iter()
        .enumerate()
        .map(|(i, h)| {
            (
                h.to_string(),
                rows.iter().map(|r| r[i].to_string()).collect(),
            )
        })
        .collect()
}

const PROTOCOL: &str = "protocol mixed
reference none
targets {
  sequence t = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGCTAAGCTTCGGATCCAAGGTTCACGGATTCAGGCATCAAGCTT\"
}
site = windows(literal(), length: 30 nt)
oligo probe = rc(site)
measure g = gc(probe)
measure unread = gc(site)
require g >= 0.4
emit probe
";

#[test]
fn the_uprobe_profile_of_a_upl_file_renames_what_has_a_name_and_drops_nothing() {
    let dir = scratch("mixed");
    std::fs::write(dir.join("p.upl"), PROTOCOL).unwrap();
    let (code, stderr) = run_in(&dir, &["run", "p.upl", "-o", "upl"]);
    assert_eq!(code, 0, "{stderr}");
    let (code, stderr) = run_in(&dir, &["run", "p.upl", "-o", "py", "--profile", "uprobe"]);
    assert_eq!(code, 0, "{stderr}");
    let upl = columns(&dir.join("upl/mixed_probes.tsv"));
    let py = columns(&dir.join("py/mixed_probes.tsv"));
    let names: Vec<&str> = py.iter().map(|(n, _)| n.as_str()).collect();
    let get = |table: &[(String, Vec<String>)], name: &str| -> Vec<String> {
        table
            .iter()
            .find(|(n, _)| n == name)
            .unwrap_or_else(|| panic!("no column {name} in {names:?}"))
            .1
            .clone()
    };
    // The columns of `uprobe run` first, under its names.
    assert_eq!(
        &names[..9],
        [
            "probe_id",
            "target",
            "sub_region",
            "target_region",
            "start",
            "end",
            "transcript_names",
            "n_trans",
            "exon_name"
        ]
    );
    assert_eq!(get(&py, "target_region"), get(&upl, "site"));
    assert_eq!(get(&py, "probe_id")[0], "t_1");
    // The oligo and the measurements keep their UPL names and their cells.
    for name in ["probe", "g", "index"] {
        assert_eq!(get(&py, name), get(&upl, name), "{name}");
    }
    // A renamed column is not written twice, and no name is.
    assert!(!names.contains(&"site"), "{names:?}");
    let mut sorted = names.clone();
    sorted.sort_unstable();
    sorted.dedup();
    assert_eq!(sorted.len(), names.len(), "{names:?}");
    // Every column of the UPL table is in the table, under its name or its 0.7.0 name.
    for (name, cells) in &upl {
        assert!(
            py.iter().any(|(_, c)| c == cells),
            "column {name} of the UPL table is lost: {names:?}"
        );
    }
    // As for a YAML protocol, the profile keeps a measurement nothing reads.
    assert!(names.contains(&"unread"), "{names:?}");
    // The lock file and the summary name the profile's table.
    let lock = std::fs::read_to_string(dir.join("py/mixed.lock.json")).unwrap();
    assert!(lock.contains("\"profile\": \"uprobe\""), "{lock}");
}
