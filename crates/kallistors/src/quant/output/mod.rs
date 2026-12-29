//! Kallisto-compatible abundance and run-metadata output.

mod hdf5;
mod late_counts;
mod metadata;
mod tsv;

pub use hdf5::{BootstrapLayout, H5QuantOutput, write_abundance_h5, write_abundance_h5_with};
pub use late_counts::PreparedH5;
pub use metadata::{FragmentLengths, RunInfo, RunSettings, SampledFragments};
pub use tsv::{
    write_abundance_tsv, write_abundance_tsv_from_parts, write_abundance_tsv_from_parts_threaded,
};
