use std::fs::File;
use std::io::Write;
use std::path::PathBuf;

use anyhow::{Result, anyhow};

use kallistors::index::MinimizerIndex;
use kallistors::index::bifrost::encode_minimizer_rep;

pub fn run(index: PathBuf, minimizer: String, out: Option<PathBuf>, limit: usize) -> Result<()> {
    let index = MinimizerIndex::load(&index)?;
    let (k, g) = (index.k, index.g);

    if minimizer.len() != g {
        return Err(anyhow!(
            "minimizer length {} does not match g {}",
            minimizer.len(),
            g
        ));
    }
    let target_bytes = encode_minimizer_rep(minimizer.as_bytes())
        .ok_or_else(|| anyhow!("invalid minimizer sequence"))?;

    let (lookup, mphf_debug) = index.mphf.debug_lookup(&target_bytes);
    let bytes_hex = target_bytes
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect::<Vec<_>>()
        .join("");

    let mut matches = 0usize;
    let mut written = 0usize;
    let mut unitig_scanned = 0usize;
    let mut km_scanned = 0usize;

    let mut out_writer: Option<Box<dyn Write>> = match out {
        Some(path) => Some(Box::new(std::io::BufWriter::new(File::create(path)?))),
        None => None,
    };
    if let Some(writer) = out_writer.as_mut() {
        writeln!(
            writer,
            "unitig_id\tunitig_pos\tis_km\tmphf_lookup\tmphf_key_hex"
        )?;
    }

    let hit = lookup.map_or_else(|| "-".to_string(), |v| v.to_string());
    let mut found = Vec::new();
    index.for_each_unitig_minimizer(|unitig, at, gmer| {
        unitig_scanned += 1;
        if encode_minimizer_rep(gmer) == Some(target_bytes) {
            found.push((unitig, at));
        }
    });
    matches += found.len();
    if let Some(writer) = out_writer.as_mut() {
        for (unitig, at) in found.into_iter().take(limit) {
            writeln!(writer, "{unitig}\t{at}\t0\t{hit}\t{bytes_hex}")?;
            written += 1;
        }
    }

    let km_glen = k.saturating_sub(g) + 1;
    if km_glen > 0 {
        for (i, bitmap) in index.km_minimizers.iter().enumerate() {
            let base = (i as u64) << 32;
            for &pos_bmp in bitmap {
                km_scanned += 1;
                let pos = base + pos_bmp as u64;
                let km_id = (pos / km_glen as u64) as usize;
                let km_pos = (pos % km_glen as u64) as usize;
                if km_id >= index.km_unitigs.len() || km_pos + g > k {
                    continue;
                }
                let slice = &index.km_unitigs[km_id][km_pos..km_pos + g];
                let Some(rep) = encode_minimizer_rep(slice) else {
                    continue;
                };
                if rep != target_bytes {
                    continue;
                }
                matches += 1;
                if let Some(writer) = out_writer.as_mut()
                    && written < limit
                {
                    writeln!(
                        writer,
                        "{}\t{}\t{}\t{}\t{}",
                        km_id,
                        km_pos,
                        1,
                        lookup
                            .map(|v| v.to_string())
                            .unwrap_or_else(|| "-".to_string()),
                        bytes_hex
                    )?;
                    written += 1;
                }
            }
        }
    }

    println!("minimizer\t{minimizer}");
    println!("mphf_key_hex\t{bytes_hex}");
    println!(
        "mphf_lookup\t{}",
        lookup
            .map(|v| v.to_string())
            .unwrap_or_else(|| "-".to_string())
    );
    println!("mphf_level\t{}", mphf_debug.level);
    println!("mphf_hash_raw\t{}", mphf_debug.hash_raw);
    println!("mphf_hash_domain\t{}", mphf_debug.hash_domain);
    println!(
        "mphf_bucket\t{}",
        mphf_debug
            .bucket
            .map(|v| v.to_string())
            .unwrap_or_else(|| "-".to_string())
    );
    println!(
        "mphf_rank\t{}",
        mphf_debug
            .rank
            .map(|v| v.to_string())
            .unwrap_or_else(|| "-".to_string())
    );
    println!(
        "mphf_final_hash_hit\t{}",
        if mphf_debug.final_hash_hit { 1 } else { 0 }
    );
    println!("matches_in_bitmaps\t{matches}");
    println!("bmp_unitig_positions_scanned\t{unitig_scanned}");
    println!("bmp_km_positions_scanned\t{km_scanned}");
    if out_writer.is_some() {
        println!("positions_dumped\t{written}");
    }

    Ok(())
}
