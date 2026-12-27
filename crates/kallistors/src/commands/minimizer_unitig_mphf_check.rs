use std::collections::HashMap;
use std::fs::File;
use std::io::Write;
use std::path::PathBuf;

use anyhow::{Result, anyhow};

use kallistors::index::MinimizerIndex;
use kallistors::index::bifrost::encode_minimizer_rep;

pub fn run(index: PathBuf, unitigs: PathBuf, out: Option<PathBuf>) -> Result<()> {
    let unitig_ids = load_unitig_list(&unitigs)?;
    let index = MinimizerIndex::load(&index)?;
    let (g, mphf) = (index.g, &index.mphf);

    let mut counts: HashMap<[u8; 8], usize> = HashMap::new();
    let mut total_positions = 0usize;
    index.for_each_unitig_minimizer(|unitig, _, gmer| {
        if unitig_ids.contains(&unitig)
            && let Some(rep) = encode_minimizer_rep(gmer)
        {
            *counts.entry(rep).or_insert(0) += 1;
            total_positions += 1;
        }
    });

    let mut rows: Vec<([u8; 8], usize, bool)> = Vec::new();
    for (rep, count) in counts {
        let hit = mphf.lookup(&rep).is_some();
        rows.push((rep, count, hit));
    }
    rows.sort_by_key(|row| std::cmp::Reverse(row.1));

    let mut out_writer: Box<dyn Write> = match out {
        Some(path) => Box::new(std::io::BufWriter::new(File::create(path)?)),
        None => Box::new(std::io::BufWriter::new(std::io::stdout())),
    };
    writeln!(out_writer, "minimizer_hex\tcount\tmphf_hit\tminimizer")?;
    for (rep, count, hit) in rows {
        let minimizer_hex = rep.iter().map(|b| format!("{b:02x}")).collect::<String>();
        let minimizer = decode_minimizer_rep(rep, g);
        writeln!(
            out_writer,
            "{}\t{}\t{}\t{}",
            minimizer_hex,
            count,
            if hit { 1 } else { 0 },
            minimizer
        )?;
    }

    if total_positions == 0 {
        return Err(anyhow!("no bitmap positions found for specified unitigs"));
    }
    Ok(())
}

fn load_unitig_list(path: &PathBuf) -> Result<Vec<usize>> {
    let text = std::fs::read_to_string(path)?;
    let mut out = Vec::new();
    for line in text.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        out.push(trimmed.parse::<usize>()?);
    }
    out.sort_unstable();
    out.dedup();
    Ok(out)
}

fn decode_minimizer_rep(rep: [u8; 8], g: usize) -> String {
    let val = u64::from_le_bytes(rep);
    let mut out = vec![b'A'; g];
    for (i, slot) in out.iter_mut().enumerate().take(g) {
        let shift = 62 - ((i & 0x1F) << 1);
        let v = ((val >> shift) & 0x3) as u8;
        *slot = match v {
            0 => b'A',
            1 => b'C',
            2 => b'G',
            _ => b'T',
        };
    }
    String::from_utf8_lossy(&out).into_owned()
}
