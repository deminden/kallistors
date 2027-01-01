//! HDF5 datasets, string encoding and compression layout.

use std::borrow::Cow;
use std::fs;
use std::num::NonZeroU32;
use std::path::Path;

use hdf5_pure::{
    CharacterSet, DatasetBuilder, Datatype, DeflateLevel, FileBuilder, StringPadding, StringType,
};

use super::super::QuantResult;
use crate::{Error, Result};

const KALLISTO_BIAS_LEN: usize = 4096;
/// Values compressed together, which bounds the working set.
pub(super) const CHUNK: usize = 16_384;

pub struct H5QuantOutput<'a> {
    pub target_names: &'a [&'a str],
    pub target_lengths: &'a [u32],
    pub result: &'a QuantResult,
    pub bootstrap_est_counts: &'a [&'a [f64]],
    pub reads_processed: u64,
    pub fragment_length_hist: Option<&'a [u32]>,
    pub bias_observed: Option<&'a [u32]>,
    pub index_version: u64,
    pub kallisto_version: &'a str,
    pub call: &'a str,
    pub start_time: &'a str,
}

/// How bootstrap samples are stored.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum BootstrapLayout {
    /// As in original kallisto: `/bootstrap/bs0` and so on, each with a value
    /// in double precision for every transcript.
    #[default]
    Vectors,
    /// `/bootstrap_matrix/est_counts` in single precision, with a relative
    /// error below 1e-5. It has a row for
    /// each transcript that is not zero in all samples, and a column for each
    /// sample. `/bootstrap_matrix/transcripts` has the transcripts' numbers,
    /// which count from zero in the order of `/aux/ids`.
    Matrix,
}

pub fn write_abundance_h5(path: &Path, output: H5QuantOutput<'_>) -> Result<()> {
    write_abundance_h5_with(path, BootstrapLayout::Vectors, output)
}

pub fn write_abundance_h5_with(
    path: &Path,
    layout: BootstrapLayout,
    output: H5QuantOutput<'_>,
) -> Result<()> {
    fs::write(path, build_h5(layout, output)?)?;
    Ok(())
}

pub(super) fn build_h5(layout: BootstrapLayout, output: H5QuantOutput<'_>) -> Result<Vec<u8>> {
    // Dataset names, shapes and signed integer widths are the kallisto file
    // contract. Reject out-of-range counters rather than silently narrowing them.
    let mut file = FileBuilder::new();
    let mut aux = file.create_group("aux");

    write_h5_f64(file.create_dataset("est_counts"), &output.result.est_counts);
    write_h5_i32(
        aux.create_dataset("num_bootstrap"),
        &[
            i32::try_from(output.bootstrap_est_counts.len()).map_err(|_| {
                Error::InvalidFormat("too many bootstrap samples for HDF5 output".into())
            })?,
        ],
    );
    write_h5_i32(
        aux.create_dataset("num_processed"),
        &[i32::try_from(output.reads_processed).map_err(|_| {
            Error::InvalidFormat("n_processed exceeds kallisto-compatible HDF5 range".into())
        })?],
    );
    write_h5_i32(
        aux.create_dataset("fld"),
        &output
            .fragment_length_hist
            .map(u32_slice_to_i32)
            .transpose()?
            .unwrap_or_default(),
    );
    let bias_observed = match output.bias_observed {
        Some(values) => Cow::Owned(u32_slice_to_i32(values)?),
        None => Cow::Owned(vec![1; KALLISTO_BIAS_LEN]),
    };
    write_h5_i32(aux.create_dataset("bias_observed"), &bias_observed);

    let bias_normalized = match output.result.post_bias.as_deref() {
        Some(values) => Cow::Borrowed(values),
        None => Cow::Owned(vec![1.0; KALLISTO_BIAS_LEN]),
    };
    write_h5_f64(aux.create_dataset("bias_normalized"), &bias_normalized);
    write_h5_string_vec(
        aux.create_dataset("kallisto_version"),
        &[output.kallisto_version],
    );
    write_h5_i32(
        aux.create_dataset("index_version"),
        &[i32::try_from(output.index_version).map_err(|_| {
            Error::InvalidFormat("index version exceeds kallisto-compatible HDF5 range".into())
        })?],
    );
    write_h5_string_vec(aux.create_dataset("call"), &[output.call]);
    write_h5_string_vec(aux.create_dataset("start_time"), &[output.start_time]);
    write_h5_string_vec(aux.create_dataset("ids"), output.target_names);
    write_h5_f64(
        aux.create_dataset("eff_lengths"),
        &output.result.eff_lengths,
    );
    write_h5_i32(
        aux.create_dataset("lengths"),
        &u32_slice_to_i32(output.target_lengths)?,
    );
    file.add_group(aux.finish());

    let samples = output.bootstrap_est_counts;
    if layout == BootstrapLayout::Matrix && !samples.is_empty() {
        let mut group = file.create_group("bootstrap_matrix");
        let kept: Vec<usize> = (0..output.target_lengths.len())
            .filter(|&t| samples.iter().any(|sample| sample[t] != 0.0))
            .collect();
        let numbers: Vec<i32> = kept.iter().map(|&t| t as i32).collect();
        write_h5_i32(group.create_dataset("transcripts"), &numbers);
        let rows = kept.iter();
        let values: Vec<f32> = rows
            .flat_map(|&t| samples.iter().map(move |sample| short(sample[t])))
            .collect();
        let shape = [kept.len() as u64, samples.len() as u64];
        let dataset = group.create_dataset("est_counts");
        dataset.with_data(&values).with_shape(&shape);
        if !kept.is_empty() {
            let rows = (4 * CHUNK).div_ceil(samples.len()).min(kept.len());
            dataset
                .with_chunks(&[rows as u64, shape[1]])
                .with_shuffle()
                .with_deflate(DeflateLevel::Four);
        }
        file.add_group(group.finish());
    } else if !samples.is_empty() {
        let mut bootstrap = file.create_group("bootstrap");
        for (idx, counts) in samples.iter().enumerate() {
            write_h5_f64(bootstrap.create_dataset(&format!("bs{idx}")), counts);
        }
        file.add_group(bootstrap.finish());
    }

    file.finish().map_err(h5_error)
}

/// A value with 16 binary digits after the first. The zeros after them make
/// files smaller.
fn short(value: f64) -> f32 {
    const LAST: u32 = 1 << (f32::MANTISSA_DIGITS - 1 - 16);
    f32::from_bits(((value as f32).to_bits() + LAST / 2) & !(LAST - 1))
}

fn write_h5_f64(dataset: &mut DatasetBuilder, values: &[f64]) {
    dataset.with_data(values).with_shape(&[values.len() as u64]);
    set_h5_chunking(dataset, values.len());
}

fn write_h5_i32(dataset: &mut DatasetBuilder, values: &[i32]) {
    dataset.with_data(values).with_shape(&[values.len() as u64]);
    set_h5_chunking(dataset, values.len());
}

fn write_h5_string_vec(dataset: &mut DatasetBuilder, values: &[&str]) {
    let longest = values.iter().map(|value| value.len()).max().unwrap_or(0);
    // With a zero byte after the longest.
    let size = NonZeroU32::MIN.saturating_add(longest as u32);
    let width = size.get() as usize;
    dataset
        .with_compound_data(
            fixed_ascii_type(size),
            fixed_string_bytes(values, width),
            values.len() as u64,
        )
        .with_shape(&[values.len() as u64]);
    set_h5_chunking(dataset, values.len());
}

fn set_h5_chunking(dataset: &mut DatasetBuilder, len: usize) {
    if len > 0 {
        dataset
            .with_chunks(&[len.min(CHUNK) as u64])
            .with_deflate(DeflateLevel::One);
    }
}

fn fixed_ascii_type(size: NonZeroU32) -> Datatype {
    StringType::new(size, StringPadding::NullTerminate, CharacterSet::Ascii).into()
}

fn fixed_string_bytes(values: &[&str], width: usize) -> Vec<u8> {
    let mut out = vec![0u8; values.len() * width];
    for (row, value) in values.iter().enumerate() {
        let start = row * width;
        let bytes = value.as_bytes();
        out[start..start + bytes.len()].copy_from_slice(bytes);
    }
    out
}

fn u32_slice_to_i32(values: &[u32]) -> Result<Vec<i32>> {
    values
        .iter()
        .map(|&value| {
            i32::try_from(value).map_err(|_| {
                Error::InvalidFormat("value exceeds kallisto-compatible HDF5 range".into())
            })
        })
        .collect()
}

pub(super) fn h5_error(err: hdf5_pure::Error) -> Error {
    Error::InvalidFormat(format!("HDF5 output failed: {err}"))
}
