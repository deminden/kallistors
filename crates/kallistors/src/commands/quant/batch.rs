use anyhow::{Context, Result, bail, ensure};
use std::collections::HashSet;
use std::fs;
use std::path::{Path, PathBuf};

pub(super) struct BatchSample {
    pub(super) id: String,
    pub(super) reads1: PathBuf,
    pub(super) reads2: Option<PathBuf>,
}

pub(super) fn read_manifest(path: &Path, single: bool) -> Result<Vec<BatchSample>> {
    let text = fs::read_to_string(path)
        .with_context(|| format!("could not read quant batch manifest {}", path.display()))?;
    let directory = path.parent().unwrap_or_else(|| Path::new("."));
    let mut ids = HashSet::new();
    let mut samples = Vec::new();
    for (offset, line) in text.lines().enumerate() {
        if line.trim().is_empty() || line.trim_start().starts_with('#') {
            continue;
        }
        let line_number = offset + 1;
        let mut fields = line.split('\t');
        let id = fields.next().unwrap();
        let reads1 = fields.next();
        let reads2 = fields.next();
        let (reads1, reads2) = match (single, reads1, reads2, fields.next()) {
            (true, Some(first), None, None) => (first, None),
            (false, Some(first), Some(second), None) => (first, Some(second)),
            _ => {
                let expected = if single { 2 } else { 3 };
                bail!("batch manifest line {line_number} requires {expected} tab-separated fields");
            }
        };
        ensure!(
            valid_id(id),
            "batch manifest line {line_number} has invalid sample ID {id:?}"
        );
        ensure!(
            ids.insert(id.to_ascii_lowercase()),
            "batch manifest line {line_number} has duplicate sample ID {id:?}"
        );
        let read_path = |value: &str| -> Result<PathBuf> {
            ensure!(
                !value.trim().is_empty() && value != "-",
                "batch sample {id:?} on line {line_number} requires a FASTQ file path"
            );
            let file = directory.join(value);
            ensure!(
                file.is_file(),
                "FASTQ file for batch sample {id:?} on line {line_number} not found: {}",
                file.display()
            );
            Ok(file)
        };
        samples.push(BatchSample {
            id: id.into(),
            reads1: read_path(reads1)?,
            reads2: reads2.map(read_path).transpose()?,
        });
    }
    ensure!(
        !samples.is_empty(),
        "quant batch manifest contains no samples"
    );
    Ok(samples)
}

/// Check a sample's name before it becomes that of a directory.
pub(super) fn check_id(id: &str) -> Result<()> {
    ensure!(
        valid_id(id),
        "sample name {id:?} cannot be that of a directory"
    );
    Ok(())
}

fn valid_id(id: &str) -> bool {
    if !id.as_bytes().first().is_some_and(u8::is_ascii_alphanumeric)
        || !id
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || b"._-".contains(&byte))
        || id.ends_with('.')
    {
        return false;
    }
    // Sample IDs are output directory names, including on Windows.
    let base = id.split('.').next().unwrap().to_ascii_uppercase();
    if matches!(base.as_str(), "CON" | "PRN" | "AUX" | "NUL") {
        return false;
    }
    let port = base
        .strip_prefix("COM")
        .or_else(|| base.strip_prefix("LPT"));
    !matches!(port.map(str::as_bytes), Some([b'1'..=b'9']))
}
