//! Estimated counts of a sample and of its bootstrap samples.

use std::path::Path;

use kallistors::bias::BiasCounts;
use kallistors::quant::{
    BootstrapOptions, EcCountsInput, QuantOptions, QuantResult, bootstrap_counts_grouped,
    bootstrap_quantify_threaded, em_quantify_grouped,
    em_quantify_owned_with_fragment_histogram_threaded,
    em_quantify_with_fragment_histogram_threaded, write_abundance_tsv_from_parts_threaded,
};
use kallistors::timing::{Stage, scoped};

use super::{QuantReference, QuantRun};

impl QuantRun<'_> {
    /// Estimate the counts. The input is taken, and released early, unless
    /// bootstraps need it again.
    pub(super) fn estimate(
        &self,
        input: &mut Option<EcCountsInput>,
        reference: &QuantReference<'_>,
        bias: Option<&BiasCounts>,
        observed_lengths: Option<&[u32]>,
        options: QuantOptions,
    ) -> kallistors::Result<QuantResult> {
        let _timing = scoped(Stage::Em);
        let (lengths, threads) = (reference.lengths, self.args.threads);
        let owned = input.take_if(|_| self.args.bootstrap_samples == 0);
        match (owned, input.as_ref()) {
            (Some(input), _) if self.classic => em_quantify_owned_with_fragment_histogram_threaded(
                input,
                lengths,
                reference.sequences,
                bias,
                observed_lengths,
                options,
                threads,
            ),
            (Some(input), _) => {
                em_quantify_grouped(input, lengths, observed_lengths, options, threads)
            }
            (None, Some(input)) if self.classic => em_quantify_with_fragment_histogram_threaded(
                input,
                lengths,
                reference.sequences,
                bias,
                observed_lengths,
                options,
                threads,
            ),
            (None, Some(input)) => {
                em_quantify_grouped(input, lengths, observed_lengths, options, threads)
            }
            (None, None) => unreachable!("a sample is estimated once"),
        }
    }

    /// Estimated counts of every bootstrap sample.
    pub(super) fn bootstraps(
        &self,
        input: &EcCountsInput,
        eff_lengths: &[f64],
        options: QuantOptions,
    ) -> kallistors::Result<Vec<Vec<f64>>> {
        let _timing = scoped(Stage::Bootstrap);
        let args = self.args;
        let (samples, seed, threads) = (args.bootstrap_samples, args.seed, args.threads);
        // Sequence bias is in the effective lengths, so that only an explicit
        // --classic needs the classic engine here.
        if args.classic {
            let results =
                bootstrap_quantify_threaded(input, eff_lengths, samples, seed, options, threads)?;
            return Ok(results.into_iter().map(|r| r.est_counts).collect());
        }
        let bootstrap = BootstrapOptions {
            samples,
            seed,
            ..Default::default()
        };
        bootstrap_counts_grouped(input, eff_lengths, bootstrap, options, threads)
    }

    /// Write a table for every bootstrap sample.
    pub(super) fn write_bootstrap_tsvs(
        &self,
        samples: &[Vec<f64>],
        out_dir: &Path,
        target_names: &[&str],
        reference: &QuantReference<'_>,
        eff_lengths: &[f64],
    ) -> kallistors::Result<()> {
        for (number, counts) in samples.iter().enumerate() {
            write_abundance_tsv_from_parts_threaded(
                &out_dir.join(format!("bs_abundance_{number}.tsv")),
                target_names,
                reference.lengths,
                &QuantResult::from_counts(counts.clone(), eff_lengths),
                self.args.threads,
            )?;
        }
        Ok(())
    }
}
