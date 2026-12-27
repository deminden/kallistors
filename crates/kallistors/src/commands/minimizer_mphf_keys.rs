use std::fs::File;
use std::io::Write;
use std::path::PathBuf;

use anyhow::Result;

use kallistors::index::MinimizerIndex;

pub fn run(index: PathBuf, out: PathBuf) -> Result<()> {
    let mphf = MinimizerIndex::load(&index)?.mphf;
    let entries = mphf.final_hash_entries();
    let mut writer = std::io::BufWriter::new(File::create(out)?);
    writeln!(writer, "mphf_key_hex\tvalue")?;
    for (key, value) in entries {
        let hex = key.iter().map(|b| format!("{b:02x}")).collect::<String>();
        writeln!(writer, "{hex}\t{value}")?;
    }
    Ok(())
}
