// pattern: Imperative Shell
//! Persistent sequential and indexed text-VCF block-reader sessions.

use std::io::{self, BufRead, Read};
use std::path::PathBuf;

use super::record::TextRecord;
use genoio_core::{
    append_sparse_column, reject_sparse_missing, DenseDiagnostics, DenseGenotypeMatrix,
    DenseSampleSelection, GenoioError, RegionPredicate, SampleMetadataBuffers,
    SparseGenotypeMatrix, VariantFilter, VariantWindow,
};
use noodles_bgzf as bgzf;
use noodles_vcf as noodles;

use crate::blocks::{
    block_diagnostics_snapshot, checked_dense_block_len, checked_sparse_indptr_len, BlockOutput,
    BlockReadOptions, DosageSource, MatrixKind,
};
use crate::error::Result;
use crate::retention::RetainedVariantState;

use super::ds::DsDecodeBuffers;
use super::gt::{
    decode_phased_gt_dense_record, decode_phased_gt_sparse_record, GtDecodeBuffers, GtStatsMode,
    HaplotypeDenseDecodeBuffers, HaplotypeSparseDecodeBuffers,
};
use super::record::{prepare_text_candidate, TextCandidateAction};
#[cfg(not(test))]
use super::source::open_text_vcf_input;
#[cfg(test)]
use super::source::{
    index_chunks_for_region_with_hooks, open_bgzf_reader_with_hook,
    open_text_vcf_input_from_reader_with_hook, open_text_vcf_input_with_hooks,
};
use super::source::{IndexChunk, TextVcfInput, TextVcfSource};
use super::sparse::{append_haplotype_minor_sparse_column, flip_values_to_minor_allele};
use super::{
    haplotype_sample_records, process_text_ds_candidate, process_text_gt_candidate,
    write_dense_text_variant, DecodedTextCandidate, TextDenseOutput, VariantMetadataSink,
    VariantMetadataSinkKind, VcfMetadataReturn,
};
use crate::vcf::is_compressed_vcf;
use crate::vcf::policy::{has_vcf_index, reject_unindexed_compressed_region};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum TextVcfMode {
    DenseGenotype,
    DenseDosage,
    SparseGenotype,
    DenseHaplotype,
    SparseHaplotype,
}

/// Owned equivalent of the borrowing `noodles_csi::io::Query`.
///
/// Chunks have already been normalized by `BinningIndex::query`. This adapter
/// retains the BGZF reader and executes each inclusive-start/exclusive-end
/// interval without storing a self-borrowing query.
pub(crate) struct OwnedIndexedBgzfReader {
    reader: bgzf::io::Reader<std::fs::File>,
    chunks: Vec<IndexChunk>,
    next_chunk: usize,
    active_end: Option<bgzf::VirtualPosition>,
}

impl OwnedIndexedBgzfReader {
    fn new(reader: bgzf::io::Reader<std::fs::File>, chunks: Vec<IndexChunk>) -> Self {
        Self {
            reader,
            chunks,
            next_chunk: 0,
            active_end: None,
        }
    }
}

impl Read for OwnedIndexedBgzfReader {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        let source = self.fill_buf()?;
        let amount = source.len().min(output.len());
        output[..amount].copy_from_slice(&source[..amount]);
        self.consume(amount);
        Ok(amount)
    }
}

impl BufRead for OwnedIndexedBgzfReader {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        loop {
            let end = match self.active_end {
                Some(end) => end,
                None => {
                    let Some(chunk) = self.chunks.get(self.next_chunk).copied() else {
                        return Ok(&[]);
                    };
                    self.next_chunk += 1;
                    self.reader.seek(chunk.start())?;
                    self.active_end = Some(chunk.end());
                    chunk.end()
                }
            };

            let current = self.reader.virtual_position();
            if current >= end {
                self.active_end = None;
                continue;
            }
            let max_len = if current.compressed() == end.compressed() {
                usize::from(end.uncompressed() - current.uncompressed())
            } else {
                usize::MAX
            };
            let buffer = self.reader.fill_buf()?;
            return Ok(&buffer[..buffer.len().min(max_len)]);
        }
    }

    fn consume(&mut self, amount: usize) {
        self.reader.consume(amount);
    }
}

/// Persistent text-VCF state over one plain or gzip/multimember source.
pub(crate) enum TextVcfBlockSession {
    Plain(SequentialTextVcfSession<std::io::BufReader<std::fs::File>>),
    Compressed(
        SequentialTextVcfSession<std::io::BufReader<flate2::read::MultiGzDecoder<std::fs::File>>>,
    ),
    Indexed(SequentialTextVcfSession<OwnedIndexedBgzfReader>),
}

impl TextVcfBlockSession {
    pub(crate) fn open(path: PathBuf, options: BlockReadOptions) -> Result<Self> {
        #[cfg(test)]
        {
            Self::open_impl(path, options, None)
        }
        #[cfg(not(test))]
        {
            Self::open_impl(path, options)
        }
    }

    fn open_impl(
        path: PathBuf,
        options: BlockReadOptions,
        #[cfg(test)] probe: Option<TextVcfWorkProbe>,
    ) -> Result<Self> {
        let mode = validate_text_options(&options)?;
        let indexed_region = options
            .variant_filter
            .as_ref()
            .and_then(VariantFilter::concrete_region_pushdown)
            .filter(|_| is_compressed_vcf(&path) && has_vcf_index(&path));
        reject_unindexed_compressed_region(&path, options.variant_filter.as_ref())?;
        if let Some(region) = indexed_region {
            #[cfg(test)]
            return Self::open_indexed(path, options, mode, region, probe);
            #[cfg(not(test))]
            return Self::open_indexed(path, options, mode, region);
        }
        #[cfg(test)]
        let source = {
            let source_probe = probe.clone();
            let header_probe = probe.clone();
            open_text_vcf_input_with_hooks(
                &path,
                options.requested_samples.as_deref(),
                None,
                move || {
                    if let Some(probe) = &source_probe {
                        probe.record_source_open();
                    }
                },
                move || {
                    if let Some(probe) = &header_probe {
                        probe.record_header_parse();
                    }
                },
            )?
        };
        #[cfg(not(test))]
        let source = open_text_vcf_input(&path, options.requested_samples.as_deref(), None)?;

        match source {
            TextVcfSource::Plain(input) => {
                #[cfg(test)]
                let session =
                    SequentialTextVcfSession::new(path, input, options, mode, None, probe);
                #[cfg(not(test))]
                let session = SequentialTextVcfSession::new(path, input, options, mode, None);
                Ok(Self::Plain(session))
            }
            TextVcfSource::Compressed(input) => {
                #[cfg(test)]
                let session =
                    SequentialTextVcfSession::new(path, input, options, mode, None, probe);
                #[cfg(not(test))]
                let session = SequentialTextVcfSession::new(path, input, options, mode, None);
                Ok(Self::Compressed(session))
            }
            TextVcfSource::ThreadedCompressed(_) => Err(GenoioError::internal_contract(
                "persistent text VCF blocks do not configure threaded input",
            )),
        }
    }

    fn open_indexed(
        path: PathBuf,
        options: BlockReadOptions,
        mode: TextVcfMode,
        region: RegionPredicate,
        #[cfg(test)] probe: Option<TextVcfWorkProbe>,
    ) -> Result<Self> {
        #[cfg(test)]
        let chunks = {
            let tabix_probe = probe.clone();
            let csi_probe = probe.clone();
            index_chunks_for_region_with_hooks(
                &path,
                &region,
                move || {
                    if let Some(probe) = &tabix_probe {
                        probe.record_tabix_index_open();
                    }
                },
                move || {
                    if let Some(probe) = &csi_probe {
                        probe.record_csi_index_open();
                    }
                },
            )?
            .unwrap_or_default()
        };
        #[cfg(not(test))]
        let chunks = super::source::index_chunks_for_region(&path, &region)?.unwrap_or_default();
        #[cfg(test)]
        let bgzf_reader = {
            let source_probe = probe.clone();
            open_bgzf_reader_with_hook(&path, move || {
                if let Some(probe) = &source_probe {
                    probe.record_source_open();
                }
            })?
        };
        #[cfg(not(test))]
        let bgzf_reader = super::source::open_bgzf_reader(&path)?;
        #[cfg(test)]
        let input = {
            let header_probe = probe.clone();
            open_text_vcf_input_from_reader_with_hook(
                &path,
                options.requested_samples.as_deref(),
                noodles::io::Reader::new(bgzf_reader),
                move || {
                    if let Some(probe) = &header_probe {
                        probe.record_header_parse();
                    }
                },
            )?
        };
        #[cfg(not(test))]
        let input = super::source::open_text_vcf_input_from_reader_with_hook(
            &path,
            options.requested_samples.as_deref(),
            noodles::io::Reader::new(bgzf_reader),
            || {},
        )?;
        let TextVcfInput { reader, selection } = input;
        let input = TextVcfInput {
            reader: noodles::io::Reader::new(OwnedIndexedBgzfReader::new(
                reader.into_inner(),
                chunks,
            )),
            selection,
        };
        #[cfg(test)]
        let session =
            SequentialTextVcfSession::new(path, input, options, mode, Some(region), probe);
        #[cfg(not(test))]
        let session = SequentialTextVcfSession::new(path, input, options, mode, Some(region));
        Ok(Self::Indexed(session))
    }

    #[cfg(test)]
    fn open_with_probe(
        path: PathBuf,
        options: BlockReadOptions,
        probe: TextVcfWorkProbe,
    ) -> Result<Self> {
        Self::open_impl(path, options, Some(probe))
    }

    pub(crate) fn next_block(&mut self, block_size: usize) -> Result<Option<BlockOutput>> {
        match self {
            Self::Plain(session) => session.next_block(block_size),
            Self::Compressed(session) => session.next_block(block_size),
            Self::Indexed(session) => session.next_block(block_size),
        }
    }
}

pub(crate) struct SequentialTextVcfSession<R> {
    path: PathBuf,
    reader: noodles::io::Reader<R>,
    selection: DenseSampleSelection,
    diagnostics: DenseDiagnostics,
    variant_filter: Option<VariantFilter>,
    missing_policy: genoio_core::DenseMissingPolicy,
    return_samples: bool,
    return_variants: bool,
    mode: TextVcfMode,
    region: Option<RegionPredicate>,
    record: TextRecord,
    gt_decoded: GtDecodeBuffers,
    ds_decoded: DsDecodeBuffers,
    haplotype_dense_decoded: HaplotypeDenseDecodeBuffers,
    haplotype_sparse_decoded: HaplotypeSparseDecodeBuffers,
    eof: bool,
    #[cfg(test)]
    probe: Option<TextVcfWorkProbe>,
}

impl<R: BufRead> SequentialTextVcfSession<R> {
    fn new(
        path: PathBuf,
        input: TextVcfInput<R>,
        options: BlockReadOptions,
        mode: TextVcfMode,
        region: Option<RegionPredicate>,
        #[cfg(test)] probe: Option<TextVcfWorkProbe>,
    ) -> Self {
        let TextVcfInput { reader, selection } = input;
        let n_samples = selection.source_indices.len();
        let eof = options
            .variant_filter
            .as_ref()
            .is_some_and(VariantFilter::is_always_false);
        let diagnostics = selection.diagnostics.clone();
        Self {
            path,
            reader,
            selection,
            diagnostics,
            variant_filter: options.variant_filter,
            missing_policy: options.missing_policy,
            return_samples: options.return_samples,
            return_variants: options.return_variants,
            mode,
            region,
            record: TextRecord::default(),
            gt_decoded: GtDecodeBuffers::with_capacity(n_samples),
            ds_decoded: DsDecodeBuffers::with_capacity(n_samples),
            haplotype_dense_decoded: HaplotypeDenseDecodeBuffers::with_capacity(n_samples),
            haplotype_sparse_decoded: HaplotypeSparseDecodeBuffers::with_capacity(n_samples),
            eof,
            #[cfg(test)]
            probe,
        }
    }

    fn next_block(&mut self, block_size: usize) -> Result<Option<BlockOutput>> {
        if self.eof || block_size == 0 {
            return Ok(None);
        }
        let result = match self.mode {
            TextVcfMode::DenseGenotype => self
                .next_dense_genotype_block(block_size)
                .map(|matrix| matrix.map(BlockOutput::Dense)),
            TextVcfMode::DenseDosage => self
                .next_dense_dosage_block(block_size)
                .map(|matrix| matrix.map(BlockOutput::Dense)),
            TextVcfMode::SparseGenotype => self
                .next_sparse_genotype_block(block_size)
                .map(|matrix| matrix.map(BlockOutput::Sparse)),
            TextVcfMode::DenseHaplotype => self
                .next_dense_haplotype_block(block_size)
                .map(|matrix| matrix.map(BlockOutput::Dense)),
            TextVcfMode::SparseHaplotype => self
                .next_sparse_haplotype_block(block_size)
                .map(|matrix| matrix.map(BlockOutput::Sparse)),
        };
        if result.is_err() {
            self.eof = true;
        }
        result
    }

    fn next_dense_genotype_block(
        &mut self,
        block_size: usize,
    ) -> Result<Option<DenseGenotypeMatrix>> {
        let n_samples = self.selection.samples.len();
        self.record_dense_allocation(checked_dense_block_len(n_samples, block_size)?);
        let mut output = TextDenseOutput::new(n_samples, block_size);
        let metadata_return = self.metadata_return();
        let mut variants = VariantMetadataSink::new(
            VariantMetadataSinkKind::for_output(metadata_return),
            block_size,
        );
        let mut retention = RetainedVariantState::new(Some(VariantWindow {
            start: 0,
            len: block_size,
        }));
        let mut output_variant_count = 0_usize;

        while !retention.window_is_satisfied() {
            if !self.read_next_record()? {
                break;
            }
            let prepared = match prepare_text_candidate(
                &self.path,
                &self.record,
                self.region.as_ref(),
                self.variant_filter.as_ref(),
                &mut retention,
                &mut self.diagnostics,
            )? {
                TextCandidateAction::Skip => continue,
                TextCandidateAction::Stop => break,
                TextCandidateAction::Decode(prepared) => prepared,
            };
            let action = process_text_gt_candidate(
                &self.path,
                &self.record,
                &self.selection.source_indices,
                prepared,
                self.variant_filter.as_ref(),
                &mut retention,
                &mut self.diagnostics,
                metadata_return.matrix_only(),
                true,
                "GT",
                &mut self.gt_decoded,
            )?;
            self.record_gt_decode();
            let (variant, stats) = match action {
                DecodedTextCandidate::Include { variant, stats } => (variant, stats),
                DecodedTextCandidate::Skip => continue,
                DecodedTextCandidate::Stop => break,
            };
            if let Some(stats) = stats {
                variants.push_view_with_stats(&variant, stats)?;
            } else {
                variants.push_view(&variant)?;
            }

            write_dense_text_variant(
                &mut output,
                self.gt_decoded.values(),
                self.gt_decoded.missing_indices(),
                self.missing_policy,
            )?;
            output_variant_count += 1;
        }

        self.finish_dense_output(output, variants, output_variant_count)
    }

    fn next_dense_dosage_block(
        &mut self,
        block_size: usize,
    ) -> Result<Option<DenseGenotypeMatrix>> {
        let n_samples = self.selection.samples.len();
        self.record_dense_allocation(checked_dense_block_len(n_samples, block_size)?);
        let mut output = TextDenseOutput::new(n_samples, block_size);
        let metadata_return = self.metadata_return();
        let mut variants = VariantMetadataSink::new(
            VariantMetadataSinkKind::for_output(metadata_return),
            block_size,
        );
        let mut retention = RetainedVariantState::new(Some(VariantWindow {
            start: 0,
            len: block_size,
        }));
        let mut output_variant_count = 0_usize;

        while !retention.window_is_satisfied() {
            if !self.read_next_record()? {
                break;
            }
            let prepared = match prepare_text_candidate(
                &self.path,
                &self.record,
                self.region.as_ref(),
                self.variant_filter.as_ref(),
                &mut retention,
                &mut self.diagnostics,
            )? {
                TextCandidateAction::Skip => continue,
                TextCandidateAction::Stop => break,
                TextCandidateAction::Decode(prepared) => prepared,
            };
            let action = process_text_ds_candidate(
                &self.path,
                &self.record,
                &self.selection.source_indices,
                prepared,
                self.variant_filter.as_ref(),
                &mut retention,
                &mut self.diagnostics,
                metadata_return.matrix_only(),
                &mut self.ds_decoded,
            )?;
            self.record_ds_decode();
            let (variant, stats) = match action {
                DecodedTextCandidate::Include { variant, stats } => (variant, stats),
                DecodedTextCandidate::Skip => continue,
                DecodedTextCandidate::Stop => break,
            };
            if let Some(stats) = stats {
                variants.push_view_with_stats(&variant, stats)?;
            } else {
                variants.push_view(&variant)?;
            }

            write_dense_text_variant(
                &mut output,
                self.ds_decoded.values(),
                self.ds_decoded.missing_indices(),
                self.missing_policy,
            )?;
            output_variant_count += 1;
        }

        self.finish_dense_output(output, variants, output_variant_count)
    }

    fn next_sparse_genotype_block(
        &mut self,
        block_size: usize,
    ) -> Result<Option<SparseGenotypeMatrix>> {
        let indptr_len = checked_sparse_indptr_len(block_size)?;
        self.record_sparse_allocation(indptr_len);
        let mut indptr = Vec::with_capacity(indptr_len);
        indptr.push(0);
        let mut indices = Vec::new();
        let mut data = Vec::new();
        let metadata_return = self.metadata_return();
        let mut variants = VariantMetadataSink::new(
            VariantMetadataSinkKind::for_output(metadata_return),
            block_size,
        );
        let mut retention = RetainedVariantState::new(Some(VariantWindow {
            start: 0,
            len: block_size,
        }));

        while !retention.window_is_satisfied() {
            if !self.read_next_record()? {
                break;
            }
            let prepared = match prepare_text_candidate(
                &self.path,
                &self.record,
                self.region.as_ref(),
                self.variant_filter.as_ref(),
                &mut retention,
                &mut self.diagnostics,
            )? {
                TextCandidateAction::Skip => continue,
                TextCandidateAction::Stop => break,
                TextCandidateAction::Decode(prepared) => prepared,
            };
            let action = process_text_gt_candidate(
                &self.path,
                &self.record,
                &self.selection.source_indices,
                prepared,
                self.variant_filter.as_ref(),
                &mut retention,
                &mut self.diagnostics,
                false,
                true,
                "GT",
                &mut self.gt_decoded,
            )?;
            self.record_gt_decode();
            let (variant, stats_to_attach) = match action {
                DecodedTextCandidate::Include { variant, stats } => (variant, stats),
                DecodedTextCandidate::Skip => continue,
                DecodedTextCandidate::Stop => break,
            };

            reject_sparse_missing(!self.gt_decoded.missing_indices().is_empty())?;
            let flipped = flip_values_to_minor_allele(self.gt_decoded.values_mut());
            append_sparse_column(
                &mut indptr,
                &mut indices,
                &mut data,
                self.gt_decoded.values(),
            )?;
            variants.push_view_with_optional_stats_and_orientation(
                &variant,
                stats_to_attach,
                flipped,
            )?;
        }

        self.finish_sparse_output(indptr, indices, data, variants, false)
    }

    fn next_dense_haplotype_block(
        &mut self,
        block_size: usize,
    ) -> Result<Option<DenseGenotypeMatrix>> {
        let n_rows = self.selection.samples.len().checked_mul(2).ok_or_else(|| {
            GenoioError::internal_contract("text VCF haplotype row count is out of range")
        })?;
        self.record_dense_allocation(checked_dense_block_len(n_rows, block_size)?);
        let mut output = TextDenseOutput::new(n_rows, block_size);
        let metadata_return = self.metadata_return();
        let mut variants = VariantMetadataSink::new(
            VariantMetadataSinkKind::for_output(metadata_return),
            block_size,
        );
        let mut retention = RetainedVariantState::new(Some(VariantWindow {
            start: 0,
            len: block_size,
        }));
        let mut output_variant_count = 0_usize;

        while !retention.window_is_satisfied() {
            if !self.read_next_record()? {
                break;
            }
            let prepared = match prepare_text_candidate(
                &self.path,
                &self.record,
                self.region.as_ref(),
                self.variant_filter.as_ref(),
                &mut retention,
                &mut self.diagnostics,
            )? {
                TextCandidateAction::Skip => continue,
                TextCandidateAction::Stop => break,
                TextCandidateAction::Decode(prepared) => prepared,
            };
            let needs_genotype_decision = prepared.needs_genotype_decision;
            let action = process_text_gt_candidate(
                &self.path,
                &self.record,
                &self.selection.source_indices,
                prepared,
                self.variant_filter.as_ref(),
                &mut retention,
                &mut self.diagnostics,
                metadata_return.matrix_only(),
                false,
                "haplotype",
                &mut self.gt_decoded,
            )?;
            if needs_genotype_decision {
                self.record_gt_decode();
            }
            let (variant, stats) = match action {
                DecodedTextCandidate::Include { variant, stats } => (variant, stats),
                DecodedTextCandidate::Skip => continue,
                DecodedTextCandidate::Stop => break,
            };
            if let Some(stats) = stats {
                variants.push_view_with_stats(&variant, stats)?;
            } else {
                variants.push_view(&variant)?;
            }

            decode_phased_gt_dense_record(
                &self.path,
                &self.record,
                &self.selection.source_indices,
                GtStatsMode::Skip,
                &mut self.haplotype_dense_decoded,
            )?;
            self.record_phase_decode();
            write_dense_text_variant(
                &mut output,
                self.haplotype_dense_decoded.values(),
                self.haplotype_dense_decoded.missing_indices(),
                self.missing_policy,
            )?;
            output_variant_count += 1;
        }

        self.finish_haplotype_dense_output(output, variants, output_variant_count)
    }

    fn next_sparse_haplotype_block(
        &mut self,
        block_size: usize,
    ) -> Result<Option<SparseGenotypeMatrix>> {
        let indptr_len = checked_sparse_indptr_len(block_size)?;
        self.record_sparse_allocation(indptr_len);
        let mut indptr = Vec::with_capacity(indptr_len);
        indptr.push(0);
        let mut indices = Vec::new();
        let mut data = Vec::new();
        let metadata_return = self.metadata_return();
        let mut variants = VariantMetadataSink::new(
            VariantMetadataSinkKind::for_output(metadata_return),
            block_size,
        );
        let mut retention = RetainedVariantState::new(Some(VariantWindow {
            start: 0,
            len: block_size,
        }));

        while !retention.window_is_satisfied() {
            if !self.read_next_record()? {
                break;
            }
            let prepared = match prepare_text_candidate(
                &self.path,
                &self.record,
                self.region.as_ref(),
                self.variant_filter.as_ref(),
                &mut retention,
                &mut self.diagnostics,
            )? {
                TextCandidateAction::Skip => continue,
                TextCandidateAction::Stop => break,
                TextCandidateAction::Decode(prepared) => prepared,
            };
            let needs_genotype_decision = prepared.needs_genotype_decision;
            let action = process_text_gt_candidate(
                &self.path,
                &self.record,
                &self.selection.source_indices,
                prepared,
                self.variant_filter.as_ref(),
                &mut retention,
                &mut self.diagnostics,
                false,
                false,
                "haplotype",
                &mut self.gt_decoded,
            )?;
            if needs_genotype_decision {
                self.record_gt_decode();
            }
            let (variant, stats_to_attach) = match action {
                DecodedTextCandidate::Include { variant, stats } => (variant, stats),
                DecodedTextCandidate::Skip => continue,
                DecodedTextCandidate::Stop => break,
            };

            decode_phased_gt_sparse_record(
                &self.path,
                &self.record,
                &self.selection.source_indices,
                GtStatsMode::Skip,
                &mut self.haplotype_sparse_decoded,
            )?;
            self.record_phase_decode();
            reject_sparse_missing(self.haplotype_sparse_decoded.has_missing())?;
            let flipped = append_haplotype_minor_sparse_column(
                &mut indptr,
                &mut indices,
                &mut data,
                &self.haplotype_sparse_decoded,
            )?;
            variants.push_view_with_optional_stats_and_orientation(
                &variant,
                stats_to_attach,
                flipped,
            )?;
        }

        self.finish_sparse_output(indptr, indices, data, variants, true)
    }

    fn read_next_record(&mut self) -> Result<bool> {
        let read = self
            .record
            .read_from(self.reader.get_mut())
            .map_err(|error| {
                GenoioError::invalid_source(&self.path, format!("text VCF record error: {error}"))
            })?;
        if read == 0 {
            self.eof = true;
            return Ok(false);
        }
        self.record_candidate_visit();
        Ok(true)
    }

    fn finish_dense_output(
        &self,
        output: TextDenseOutput,
        variants: VariantMetadataSink,
        output_variant_count: usize,
    ) -> Result<Option<DenseGenotypeMatrix>> {
        if output_variant_count == 0 {
            return Ok(None);
        }
        let samples = SampleMetadataBuffers::optional_from_records(
            &self.selection.samples,
            self.return_samples,
            false,
        )?;
        output
            .finish(
                output_variant_count,
                samples,
                variants.into_output()?,
                block_diagnostics_snapshot(&self.diagnostics, output_variant_count),
            )
            .map(Some)
    }

    fn finish_haplotype_dense_output(
        &self,
        output: TextDenseOutput,
        variants: VariantMetadataSink,
        output_variant_count: usize,
    ) -> Result<Option<DenseGenotypeMatrix>> {
        if output_variant_count == 0 {
            return Ok(None);
        }
        let haplotype_samples =
            haplotype_sample_records(&self.selection.samples, &self.selection.source_indices);
        let samples = SampleMetadataBuffers::optional_from_records(
            &haplotype_samples,
            self.return_samples,
            true,
        )?;
        output
            .finish(
                output_variant_count,
                samples,
                variants.into_output()?,
                block_diagnostics_snapshot(&self.diagnostics, output_variant_count),
            )
            .map(Some)
    }

    fn finish_sparse_output(
        &self,
        indptr: Vec<i32>,
        indices: Vec<i32>,
        data: Vec<f32>,
        variants: VariantMetadataSink,
        haplotype: bool,
    ) -> Result<Option<SparseGenotypeMatrix>> {
        let output_variant_count = indptr.len().saturating_sub(1);
        if output_variant_count == 0 {
            return Ok(None);
        }
        let (n_rows, samples) = if haplotype {
            let haplotype_samples =
                haplotype_sample_records(&self.selection.samples, &self.selection.source_indices);
            (
                haplotype_samples.len(),
                SampleMetadataBuffers::optional_from_records(
                    &haplotype_samples,
                    self.return_samples,
                    true,
                )?,
            )
        } else {
            (
                self.selection.samples.len(),
                SampleMetadataBuffers::optional_from_records(
                    &self.selection.samples,
                    self.return_samples,
                    false,
                )?,
            )
        };
        SparseGenotypeMatrix::new(
            n_rows,
            output_variant_count,
            indptr,
            indices,
            data,
            samples,
            variants.into_output()?,
            block_diagnostics_snapshot(&self.diagnostics, output_variant_count),
        )
        .map(Some)
    }

    fn metadata_return(&self) -> VcfMetadataReturn {
        VcfMetadataReturn {
            samples: self.return_samples,
            variants: self.return_variants,
        }
    }

    #[cfg(test)]
    fn record_candidate_visit(&self) {
        if let Some(probe) = &self.probe {
            probe.record_candidate_visit();
        }
    }

    #[cfg(not(test))]
    fn record_candidate_visit(&self) {}

    #[cfg(test)]
    fn record_gt_decode(&self) {
        if let Some(probe) = &self.probe {
            probe.record_gt_decode();
        }
    }

    #[cfg(not(test))]
    fn record_gt_decode(&self) {}

    #[cfg(test)]
    fn record_ds_decode(&self) {
        if let Some(probe) = &self.probe {
            probe.record_ds_decode();
        }
    }

    #[cfg(not(test))]
    fn record_ds_decode(&self) {}

    #[cfg(test)]
    fn record_phase_decode(&self) {
        if let Some(probe) = &self.probe {
            probe.record_phase_decode();
        }
    }

    #[cfg(not(test))]
    fn record_phase_decode(&self) {}

    #[cfg(test)]
    fn record_dense_allocation(&self, len: usize) {
        if let Some(probe) = &self.probe {
            probe.record_dense_allocation(len);
        }
    }

    #[cfg(not(test))]
    fn record_dense_allocation(&self, _len: usize) {}

    #[cfg(test)]
    fn record_sparse_allocation(&self, len: usize) {
        if let Some(probe) = &self.probe {
            probe.record_sparse_allocation(len);
        }
    }

    #[cfg(not(test))]
    fn record_sparse_allocation(&self, _len: usize) {}
}

impl<R> Drop for SequentialTextVcfSession<R> {
    fn drop(&mut self) {
        #[cfg(test)]
        if let Some(probe) = &self.probe {
            probe.record_drop();
        }
    }
}

fn validate_text_options(options: &BlockReadOptions) -> Result<TextVcfMode> {
    if options.dosage_source == DosageSource::Dosage
        && (options.matrix_kind == MatrixKind::Haplotype || options.sparse)
    {
        return Err(GenoioError::unsupported(
            "text VCF dosage blocks support dense genotype matrices only",
        ));
    }
    Ok(
        match (options.matrix_kind, options.sparse, options.dosage_source) {
            (MatrixKind::Genotype, false, DosageSource::Hardcall) => TextVcfMode::DenseGenotype,
            (MatrixKind::Genotype, false, DosageSource::Dosage) => TextVcfMode::DenseDosage,
            (MatrixKind::Genotype, true, DosageSource::Hardcall) => TextVcfMode::SparseGenotype,
            (MatrixKind::Haplotype, false, DosageSource::Hardcall) => TextVcfMode::DenseHaplotype,
            (MatrixKind::Haplotype, true, DosageSource::Hardcall) => TextVcfMode::SparseHaplotype,
            (_, _, DosageSource::Dosage) => {
                return Err(GenoioError::unsupported(
                    "text VCF dosage blocks support dense genotype matrices only",
                ));
            }
        },
    )
}

#[cfg(test)]
#[derive(Debug, Clone, Default)]
struct TextVcfWorkProbe {
    counts: std::sync::Arc<std::sync::Mutex<TextVcfWorkCounts>>,
}

#[cfg(test)]
impl TextVcfWorkProbe {
    fn snapshot(&self) -> TextVcfWorkCounts {
        self.counts
            .lock()
            .expect("text VCF probe lock should not be poisoned")
            .clone()
    }

    fn update(&self, update: impl FnOnce(&mut TextVcfWorkCounts)) {
        update(
            &mut self
                .counts
                .lock()
                .expect("text VCF probe lock should not be poisoned"),
        );
    }

    fn record_source_open(&self) {
        self.update(|counts| counts.source_opens += 1);
    }

    fn record_header_parse(&self) {
        self.update(|counts| counts.header_parses += 1);
    }

    fn record_tabix_index_open(&self) {
        self.update(|counts| counts.tabix_index_opens += 1);
    }

    fn record_csi_index_open(&self) {
        self.update(|counts| counts.csi_index_opens += 1);
    }

    fn record_candidate_visit(&self) {
        self.update(|counts| counts.candidate_visits += 1);
    }

    fn record_gt_decode(&self) {
        self.update(|counts| counts.gt_decodes += 1);
    }

    fn record_ds_decode(&self) {
        self.update(|counts| counts.ds_decodes += 1);
    }

    fn record_phase_decode(&self) {
        self.update(|counts| counts.phase_decodes += 1);
    }

    fn record_dense_allocation(&self, len: usize) {
        self.update(|counts| counts.max_dense_output_len = counts.max_dense_output_len.max(len));
    }

    fn record_sparse_allocation(&self, len: usize) {
        self.update(|counts| counts.max_sparse_indptr_len = counts.max_sparse_indptr_len.max(len));
    }

    fn record_drop(&self) {
        self.update(|counts| counts.drops += 1);
    }
}

#[cfg(test)]
#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct TextVcfWorkCounts {
    source_opens: usize,
    header_parses: usize,
    tabix_index_opens: usize,
    csi_index_opens: usize,
    candidate_visits: usize,
    gt_decodes: usize,
    ds_decodes: usize,
    phase_decodes: usize,
    max_dense_output_len: usize,
    max_sparse_indptr_len: usize,
    drops: usize,
}

#[cfg(test)]
mod tests;
