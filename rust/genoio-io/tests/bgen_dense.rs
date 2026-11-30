// pattern: Imperative Shell

use std::fs;
use std::io::{self, Write};
use std::path::{Path, PathBuf};

use ::genoio_io::{
    BlockOutput, BlockReadOptions, BlockReader, BlockSource, DosageSource, MatrixKind,
};
use flate2::write::ZlibEncoder;
use flate2::Compression;
use genoio_core::{
    DenseGenotypeMatrix, DenseLayout, DenseMissingPolicy, VariantFilter, VariantWindow,
};
use rusqlite::{params, Connection};
use serde_json::json;

mod common;

use common::bgen_output as genoio_io;
use common::bgen_output::{
    dense_missing_sample_major_output as dense_missing_sample_major, variant_a0, variant_a1,
    variant_chrom, variant_id, variant_ids, variants,
};
use common::dense::{
    assert_values_close_with_nan as assert_values_with_nan, dense_values_sample_major,
};
use common::unique_dir;

const FLAG_LAYOUT2: u32 = 2 << 2;
const FLAG_SAMPLE_IDENTIFIERS: u32 = 1 << 31;
const FLAG_ZLIB_COMPRESSION: u32 = 1;
const FLAG_ZSTD_COMPRESSION: u32 = 2;
const FLAG_RESERVED_COMPRESSION: u32 = 3;

fn write_bgen_header(
    writer: &mut impl Write,
    n_samples: u32,
    n_variants: u32,
    flags: u32,
    has_sample_ids: bool,
) -> io::Result<()> {
    let flags = if has_sample_ids {
        flags | FLAG_SAMPLE_IDENTIFIERS
    } else {
        flags
    };

    writer.write_all(&20_u32.to_le_bytes())?;
    writer.write_all(&20_u32.to_le_bytes())?;
    writer.write_all(&n_variants.to_le_bytes())?;
    writer.write_all(&n_samples.to_le_bytes())?;
    writer.write_all(b"bgen")?;
    writer.write_all(&flags.to_le_bytes())
}

fn write_bgen_header_with_free_data(
    writer: &mut impl Write,
    n_samples: u32,
    n_variants: u32,
    flags: u32,
    has_sample_ids: bool,
    free_data: &[u8],
) -> io::Result<()> {
    let flags = if has_sample_ids {
        flags | FLAG_SAMPLE_IDENTIFIERS
    } else {
        flags
    };
    let header_length = 20_u32
        .checked_add(u32::try_from(free_data.len()).expect("free data length should fit u32"))
        .expect("header length should fit u32");

    writer.write_all(&header_length.to_le_bytes())?;
    writer.write_all(&header_length.to_le_bytes())?;
    writer.write_all(&n_variants.to_le_bytes())?;
    writer.write_all(&n_samples.to_le_bytes())?;
    writer.write_all(b"bgen")?;
    writer.write_all(free_data)?;
    writer.write_all(&flags.to_le_bytes())
}

fn write_sample_identifier_block(writer: &mut impl Write, sample_ids: &[&str]) -> io::Result<()> {
    let block_len = 8 + sample_ids
        .iter()
        .map(|sample_id| 2 + sample_id.len())
        .sum::<usize>();
    let block_len = u32::try_from(block_len).expect("sample block length should fit u32");

    writer.write_all(&block_len.to_le_bytes())?;
    writer.write_all(
        &u32::try_from(sample_ids.len())
            .expect("sample count should fit u32")
            .to_le_bytes(),
    )?;
    for sample_id in sample_ids {
        writer.write_all(
            &u16::try_from(sample_id.len())
                .expect("sample id length should fit u16")
                .to_le_bytes(),
        )?;
        writer.write_all(sample_id.as_bytes())?;
    }
    Ok(())
}

fn sample_identifier_block_bytes(sample_ids: &[&str]) -> Vec<u8> {
    let mut block = Vec::new();
    write_sample_identifier_block(&mut block, sample_ids).expect("sample block should write");
    block
}

fn write_layout2_variant_identifying_data(
    writer: &mut impl Write,
    id: &str,
    rsid: &str,
    chrom: &str,
    pos: u32,
    alleles: &[&str],
) -> io::Result<()> {
    write_layout2_variant_identifying_data_with_raw_id(
        writer,
        id.as_bytes(),
        rsid,
        chrom,
        pos,
        alleles,
    )
}

fn write_layout2_variant_identifying_data_with_raw_id(
    writer: &mut impl Write,
    id: &[u8],
    rsid: &str,
    chrom: &str,
    pos: u32,
    alleles: &[&str],
) -> io::Result<()> {
    writer.write_all(
        &u16::try_from(id.len())
            .expect("variant id length should fit u16")
            .to_le_bytes(),
    )?;
    writer.write_all(id)?;
    writer.write_all(
        &u16::try_from(rsid.len())
            .expect("variant rsid length should fit u16")
            .to_le_bytes(),
    )?;
    writer.write_all(rsid.as_bytes())?;
    writer.write_all(
        &u16::try_from(chrom.len())
            .expect("variant chromosome length should fit u16")
            .to_le_bytes(),
    )?;
    writer.write_all(chrom.as_bytes())?;
    writer.write_all(&pos.to_le_bytes())?;
    writer.write_all(
        &u16::try_from(alleles.len())
            .expect("allele count should fit u16")
            .to_le_bytes(),
    )?;
    for allele in alleles {
        writer.write_all(
            &u32::try_from(allele.len())
                .expect("allele length should fit u32")
                .to_le_bytes(),
        )?;
        writer.write_all(allele.as_bytes())?;
    }
    Ok(())
}

fn write_empty_layout2_probability_block(
    writer: &mut impl Write,
    n_samples: u32,
    allele_count: u16,
) -> io::Result<()> {
    let sample_ploidies =
        vec![2; usize::try_from(n_samples).expect("sample count should fit usize")];
    let mut block = layout2_probability_block_header_bytes(ProbabilityBlockHeader {
        n_samples,
        allele_count,
        min_ploidy: 2,
        max_ploidy: 2,
        sample_ploidies: &sample_ploidies,
        phased: 0,
        bit_depth: 8,
    });
    let packed_len = usize::try_from(n_samples)
        .expect("sample count should fit usize")
        .checked_mul(2)
        .expect("packed probability byte count should fit usize");
    block.resize(block.len() + packed_len, 0);
    let c = u32::try_from(block.len()).expect("probability block length should fit u32");
    writer.write_all(&c.to_le_bytes())?;
    writer.write_all(&block)
}

fn write_layout2_dosage_probability_block(
    writer: &mut impl Write,
    bit_depth: u8,
    calls: &[Option<(u32, u32)>],
) -> io::Result<()> {
    write_layout2_dosage_probability_block_with_phase(writer, bit_depth, calls, 0)
}

fn write_layout2_phased_dosage_probability_block(
    writer: &mut impl Write,
    bit_depth: u8,
    calls: &[Option<(u32, u32)>],
) -> io::Result<()> {
    write_layout2_dosage_probability_block_with_phase(writer, bit_depth, calls, 1)
}

fn write_layout2_dosage_probability_block_with_phase(
    writer: &mut impl Write,
    bit_depth: u8,
    calls: &[Option<(u32, u32)>],
    phased: u8,
) -> io::Result<()> {
    let sample_ploidies = calls
        .iter()
        .map(|call| if call.is_some() { 2 } else { 0b1000_0010 })
        .collect::<Vec<_>>();
    let mut block = layout2_probability_block_header_bytes(ProbabilityBlockHeader {
        n_samples: u32::try_from(calls.len()).expect("call count should fit u32"),
        allele_count: 2,
        min_ploidy: 2,
        max_ploidy: 2,
        sample_ploidies: &sample_ploidies,
        phased,
        bit_depth,
    });
    append_packed_probabilities(&mut block, bit_depth, calls);

    let c = u32::try_from(block.len()).expect("probability block length should fit u32");
    writer.write_all(&c.to_le_bytes())?;
    writer.write_all(&block)?;
    Ok(())
}

fn write_layout2_probability_block(
    writer: &mut impl Write,
    header: ProbabilityBlockHeader<'_>,
    packed_probabilities: &[u8],
) -> io::Result<()> {
    let mut block = layout2_probability_block_header_bytes(header);
    block.extend_from_slice(packed_probabilities);
    let c = u32::try_from(block.len()).expect("probability block length should fit u32");
    writer.write_all(&c.to_le_bytes())?;
    writer.write_all(&block)?;
    Ok(())
}

fn append_packed_probabilities(output: &mut Vec<u8>, bit_depth: u8, calls: &[Option<(u32, u32)>]) {
    let mut current_byte = 0_u8;
    let mut bits_in_current_byte = 0_u8;
    for &(p_aa, p_ab) in calls.iter().flatten() {
        append_packed_probability_value(
            output,
            &mut current_byte,
            &mut bits_in_current_byte,
            bit_depth,
            p_aa,
        );
        append_packed_probability_value(
            output,
            &mut current_byte,
            &mut bits_in_current_byte,
            bit_depth,
            p_ab,
        );
    }
    if bits_in_current_byte > 0 {
        output.push(current_byte);
    }
}

fn append_packed_probability_value(
    output: &mut Vec<u8>,
    current_byte: &mut u8,
    bits_in_current_byte: &mut u8,
    bit_depth: u8,
    value: u32,
) {
    assert!(bit_depth <= 32);
    assert!(bit_depth == 32 || value < (1_u32 << bit_depth));

    for bit_index in 0..bit_depth {
        let bit = ((value >> bit_index) & 1) as u8;
        *current_byte |= bit << *bits_in_current_byte;
        *bits_in_current_byte += 1;
        if *bits_in_current_byte == 8 {
            output.push(*current_byte);
            *current_byte = 0;
            *bits_in_current_byte = 0;
        }
    }
}

struct ProbabilityBlockHeader<'a> {
    n_samples: u32,
    allele_count: u16,
    min_ploidy: u8,
    max_ploidy: u8,
    sample_ploidies: &'a [u8],
    phased: u8,
    bit_depth: u8,
}

fn write_layout2_probability_block_header(
    writer: &mut impl Write,
    header: ProbabilityBlockHeader<'_>,
) -> io::Result<()> {
    let block = layout2_probability_block_header_bytes(header);
    let c = u32::try_from(block.len()).expect("probability block length should fit u32");
    writer.write_all(&c.to_le_bytes())?;
    writer.write_all(&block)?;
    Ok(())
}

fn layout2_probability_block_header_bytes(header: ProbabilityBlockHeader<'_>) -> Vec<u8> {
    let mut block = Vec::new();
    block.extend_from_slice(&header.n_samples.to_le_bytes());
    block.extend_from_slice(&header.allele_count.to_le_bytes());
    block.extend_from_slice(&header.min_ploidy.to_le_bytes());
    block.extend_from_slice(&header.max_ploidy.to_le_bytes());
    block.extend_from_slice(header.sample_ploidies);
    block.extend_from_slice(&header.phased.to_le_bytes());
    block.extend_from_slice(&header.bit_depth.to_le_bytes());
    block
}

#[derive(Clone, Copy)]
enum TestCompression {
    Zlib,
    Zstd,
}

fn write_compressed_layout2_probability_block(
    writer: &mut impl Write,
    compression: TestCompression,
    header: ProbabilityBlockHeader<'_>,
    packed_probabilities: &[u8],
) -> io::Result<()> {
    let mut decompressed_payload = layout2_probability_block_header_bytes(header);
    decompressed_payload.extend_from_slice(packed_probabilities);
    let compressed_payload = match compression {
        TestCompression::Zlib => {
            let mut encoder = ZlibEncoder::new(Vec::new(), Compression::default());
            encoder.write_all(&decompressed_payload)?;
            encoder.finish()?
        }
        TestCompression::Zstd => zstd::stream::encode_all(&decompressed_payload[..], 0)?,
    };
    let c = 4_u32
        .checked_add(
            u32::try_from(compressed_payload.len())
                .expect("compressed payload length should fit u32"),
        )
        .expect("compressed block length should fit u32");
    let d = u32::try_from(decompressed_payload.len()).expect("decompressed length should fit u32");
    writer.write_all(&c.to_le_bytes())?;
    writer.write_all(&d.to_le_bytes())?;
    writer.write_all(&compressed_payload)?;
    Ok(())
}

fn write_valid_compressed_probability_block(
    writer: &mut impl Write,
    compression: TestCompression,
) -> io::Result<()> {
    write_compressed_layout2_probability_block(
        writer,
        compression,
        ProbabilityBlockHeader {
            n_samples: 2,
            allele_count: 2,
            min_ploidy: 2,
            max_ploidy: 2,
            sample_ploidies: &[2, 2],
            phased: 0,
            bit_depth: 8,
        },
        &[0, 0, 0, 0],
    )
}

fn write_zlib_probability_block_with_invalid_decompressed_len(
    writer: &mut impl Write,
) -> io::Result<()> {
    let mut decompressed_payload = layout2_probability_block_header_bytes(ProbabilityBlockHeader {
        n_samples: 2,
        allele_count: 2,
        min_ploidy: 2,
        max_ploidy: 2,
        sample_ploidies: &[2, 2],
        phased: 0,
        bit_depth: 8,
    });
    decompressed_payload.extend_from_slice(&[0, 0, 0, 0]);
    let mut encoder = ZlibEncoder::new(Vec::new(), Compression::default());
    encoder.write_all(&decompressed_payload)?;
    let compressed_payload = encoder.finish()?;
    let c = 4_u32
        .checked_add(
            u32::try_from(compressed_payload.len())
                .expect("compressed payload length should fit u32"),
        )
        .expect("compressed block length should fit u32");
    writer.write_all(&c.to_le_bytes())?;
    writer.write_all(&(u32::MAX).to_le_bytes())?;
    writer.write_all(&compressed_payload)?;
    Ok(())
}

fn write_bgen_fixture(
    path: &Path,
    flags: u32,
    n_variants: u32,
    write_variants: impl FnOnce(&mut Vec<u8>),
) {
    let mut bgen = Vec::new();
    write_bgen_header(&mut bgen, 2, n_variants, flags, true).expect("header should write");
    write_sample_identifier_block(&mut bgen, &["sample_1", "sample_2"])
        .expect("sample block should write");
    let variant_offset = u32::try_from(bgen.len() - 4).expect("variant offset should fit u32");
    bgen[0..4].copy_from_slice(&variant_offset.to_le_bytes());
    write_variants(&mut bgen);
    fs::write(path, bgen).expect("bgen fixture should be written");
}

fn bgen_index_path(path: &Path) -> PathBuf {
    let mut index_path = path.as_os_str().to_os_string();
    index_path.push(".bgi");
    PathBuf::from(index_path)
}

fn write_bgen_index(path: &Path, rows: &[(&str, u32, &str, &str, &str, u64, u64)]) {
    let connection = Connection::open(bgen_index_path(path)).expect("bgen index should open");
    connection
        .execute_batch(
            "CREATE TABLE Variant (
                chromosome TEXT NOT NULL,
                position INT NOT NULL,
                rsid TEXT NOT NULL,
                number_of_alleles INT NOT NULL,
                allele1 TEXT NOT NULL,
                allele2 TEXT NULL,
                file_start_position INT NOT NULL,
                size_in_bytes INT NOT NULL,
                PRIMARY KEY (chromosome, position, rsid, allele1, allele2, file_start_position)
            );",
        )
        .expect("bgen index schema should be created");
    for &(chrom, pos, rsid, allele1, allele2, file_start_position, size_in_bytes) in rows {
        connection
            .execute(
                "INSERT INTO Variant (
                    chromosome, position, rsid, number_of_alleles, allele1, allele2,
                    file_start_position, size_in_bytes
                ) VALUES (?1, ?2, ?3, 2, ?4, ?5, ?6, ?7)",
                params![
                    chrom,
                    pos,
                    rsid,
                    allele1,
                    allele2,
                    i64::try_from(file_start_position)
                        .expect("fixture offset should fit SQLite INTEGER"),
                    i64::try_from(size_in_bytes).expect("fixture size should fit SQLite INTEGER")
                ],
            )
            .expect("bgen index row should insert");
    }
}

fn write_indexed_bgen_with_invalid_out_of_region_variant(path: &Path) {
    let mut bgen = Vec::new();
    write_bgen_header(&mut bgen, 2, 2, FLAG_LAYOUT2, true).expect("header should write");
    write_sample_identifier_block(&mut bgen, &["sample_1", "sample_2"])
        .expect("sample block should write");
    let variant_offset = u32::try_from(bgen.len() - 4).expect("variant offset should fit u32");
    bgen[0..4].copy_from_slice(&variant_offset.to_le_bytes());

    let first_start = u64::try_from(bgen.len()).expect("first offset should fit u64");
    write_layout2_variant_identifying_data(&mut bgen, "var1", "rs1", "1", 10, &["A", "G", "T"])
        .expect("first variant identifying data should write");
    write_layout2_dosage_probability_block(&mut bgen, 8, &[Some((255, 0)), Some((255, 0))])
        .expect("out-of-region probability block should write");
    let first_end = u64::try_from(bgen.len()).expect("first end should fit u64");

    let second_start = u64::try_from(bgen.len()).expect("second offset should fit u64");
    write_layout2_variant_identifying_data(&mut bgen, "var2", "rs2", "2", 20, &["C", "T"])
        .expect("second variant identifying data should write");
    write_layout2_dosage_probability_block(&mut bgen, 8, &[Some((0, 255)), Some((102, 102))])
        .expect("second dosage probability block should write");
    let second_end = u64::try_from(bgen.len()).expect("second end should fit u64");

    fs::write(path, bgen).expect("bgen fixture should be written");
    write_bgen_index(
        path,
        &[
            (
                "1",
                10,
                "rs1",
                "A",
                "G",
                first_start,
                first_end - first_start,
            ),
            (
                "2",
                20,
                "rs2",
                "C",
                "T",
                second_start,
                second_end - second_start,
            ),
        ],
    );
}

fn write_indexed_bgen_with_unsorted_region_positions(path: &Path) {
    let mut bgen = Vec::new();
    write_bgen_header(&mut bgen, 2, 2, FLAG_LAYOUT2, true).expect("header should write");
    write_sample_identifier_block(&mut bgen, &["sample_1", "sample_2"])
        .expect("sample block should write");
    let variant_offset = u32::try_from(bgen.len() - 4).expect("variant offset should fit u32");
    bgen[0..4].copy_from_slice(&variant_offset.to_le_bytes());

    let first_start = u64::try_from(bgen.len()).expect("first offset should fit u64");
    write_layout2_variant_identifying_data(&mut bgen, "var1", "rs_late", "22", 30, &["A", "G"])
        .expect("first variant identifying data should write");
    write_layout2_dosage_probability_block(&mut bgen, 8, &[Some((255, 0)), Some((128, 64))])
        .expect("first dosage probability block should write");
    let first_end = u64::try_from(bgen.len()).expect("first end should fit u64");

    let second_start = u64::try_from(bgen.len()).expect("second offset should fit u64");
    write_layout2_variant_identifying_data(&mut bgen, "var2", "rs_early", "22", 10, &["C", "T"])
        .expect("second variant identifying data should write");
    write_layout2_dosage_probability_block(&mut bgen, 8, &[Some((0, 255)), Some((102, 102))])
        .expect("second dosage probability block should write");
    let second_end = u64::try_from(bgen.len()).expect("second end should fit u64");

    fs::write(path, bgen).expect("bgen fixture should be written");
    write_bgen_index(
        path,
        &[
            (
                "22",
                30,
                "rs_late",
                "A",
                "G",
                first_start,
                first_end - first_start,
            ),
            (
                "22",
                10,
                "rs_early",
                "C",
                "T",
                second_start,
                second_end - second_start,
            ),
        ],
    );
}

fn write_indexed_phased_bgen_with_invalid_out_of_region_variant(path: &Path) {
    let mut bgen = Vec::new();
    write_bgen_header(&mut bgen, 2, 2, FLAG_LAYOUT2, true).expect("header should write");
    write_sample_identifier_block(&mut bgen, &["sample_1", "sample_2"])
        .expect("sample block should write");
    let variant_offset = u32::try_from(bgen.len() - 4).expect("variant offset should fit u32");
    bgen[0..4].copy_from_slice(&variant_offset.to_le_bytes());

    let first_start = u64::try_from(bgen.len()).expect("first offset should fit u64");
    write_layout2_variant_identifying_data(&mut bgen, "var1", "rs1", "1", 10, &["A", "G", "T"])
        .expect("first variant identifying data should write");
    write_layout2_phased_dosage_probability_block(&mut bgen, 8, &[Some((255, 0)), Some((255, 0))])
        .expect("out-of-region probability block should write");
    let first_end = u64::try_from(bgen.len()).expect("first end should fit u64");

    let second_start = u64::try_from(bgen.len()).expect("second offset should fit u64");
    write_layout2_variant_identifying_data(&mut bgen, "var2", "rs2", "2", 20, &["C", "T"])
        .expect("second variant identifying data should write");
    write_layout2_phased_dosage_probability_block(
        &mut bgen,
        8,
        &[Some((0, 255)), Some((102, 102))],
    )
    .expect("second dosage probability block should write");
    let second_end = u64::try_from(bgen.len()).expect("second end should fit u64");

    fs::write(path, bgen).expect("bgen fixture should be written");
    write_bgen_index(
        path,
        &[
            (
                "1",
                10,
                "rs1",
                "A",
                "G",
                first_start,
                first_end - first_start,
            ),
            (
                "2",
                20,
                "rs2",
                "C",
                "T",
                second_start,
                second_end - second_start,
            ),
        ],
    );
}

fn write_indexed_phased_bgen_with_unsorted_region_positions(path: &Path) {
    let mut bgen = Vec::new();
    write_bgen_header(&mut bgen, 2, 2, FLAG_LAYOUT2, true).expect("header should write");
    write_sample_identifier_block(&mut bgen, &["sample_1", "sample_2"])
        .expect("sample block should write");
    let variant_offset = u32::try_from(bgen.len() - 4).expect("variant offset should fit u32");
    bgen[0..4].copy_from_slice(&variant_offset.to_le_bytes());

    let first_start = u64::try_from(bgen.len()).expect("first offset should fit u64");
    write_layout2_variant_identifying_data(&mut bgen, "var1", "rs_late", "22", 30, &["A", "G"])
        .expect("first variant identifying data should write");
    write_layout2_phased_dosage_probability_block(&mut bgen, 8, &[Some((255, 0)), Some((128, 64))])
        .expect("first dosage probability block should write");
    let first_end = u64::try_from(bgen.len()).expect("first end should fit u64");

    let second_start = u64::try_from(bgen.len()).expect("second offset should fit u64");
    write_layout2_variant_identifying_data(&mut bgen, "var2", "rs_early", "22", 10, &["C", "T"])
        .expect("second variant identifying data should write");
    write_layout2_phased_dosage_probability_block(
        &mut bgen,
        8,
        &[Some((0, 255)), Some((102, 102))],
    )
    .expect("second dosage probability block should write");
    let second_end = u64::try_from(bgen.len()).expect("second end should fit u64");

    fs::write(path, bgen).expect("bgen fixture should be written");
    write_bgen_index(
        path,
        &[
            (
                "22",
                30,
                "rs_late",
                "A",
                "G",
                first_start,
                first_end - first_start,
            ),
            (
                "22",
                10,
                "rs_early",
                "C",
                "T",
                second_start,
                second_end - second_start,
            ),
        ],
    );
}

fn write_two_sample_two_variant_bgen(path: &Path) {
    write_two_sample_two_variant_bgen_with_sample_ids(path, true);
}

fn write_two_sample_two_variant_bgen_without_sample_ids(path: &Path) {
    write_two_sample_two_variant_bgen_with_sample_ids(path, false);
}

fn write_two_sample_two_variant_bgen_with_sample_ids(path: &Path, has_sample_ids: bool) {
    let mut bgen = Vec::new();
    write_bgen_header(&mut bgen, 2, 2, FLAG_LAYOUT2, has_sample_ids).expect("header should write");
    if has_sample_ids {
        write_sample_identifier_block(&mut bgen, &["sample_1", "sample_2"])
            .expect("sample block should write");
    }
    let variant_offset = u32::try_from(bgen.len() - 4).expect("variant offset should fit u32");
    bgen[0..4].copy_from_slice(&variant_offset.to_le_bytes());

    write_layout2_variant_identifying_data(&mut bgen, "var1", "rs1", "1", 10, &["A", "G"])
        .expect("first variant identifying data should write");
    write_empty_layout2_probability_block(&mut bgen, 2, 2)
        .expect("first probability block should write");
    write_layout2_variant_identifying_data(&mut bgen, "var2", "rs2", "2", 20, &["C", "T"])
        .expect("second variant identifying data should write");
    write_empty_layout2_probability_block(&mut bgen, 2, 2)
        .expect("second probability block should write");

    fs::write(path, bgen).expect("bgen fixture should be written");
}

fn write_two_sample_two_variant_dosage_bgen(
    path: &Path,
    bit_depth: u8,
    variant_calls: &[[Option<(u32, u32)>; 2]; 2],
) {
    write_bgen_fixture(path, FLAG_LAYOUT2, 2, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("first variant identifying data should write");
        write_layout2_dosage_probability_block(writer, bit_depth, &variant_calls[0])
            .expect("first dosage probability block should write");
        write_layout2_variant_identifying_data(writer, "var2", "rs2", "2", 20, &["C", "T"])
            .expect("second variant identifying data should write");
        write_layout2_dosage_probability_block(writer, bit_depth, &variant_calls[1])
            .expect("second dosage probability block should write");
    });
}

fn write_three_sample_two_variant_dosage_bgen(
    path: &Path,
    bit_depth: u8,
    variant_calls: &[[Option<(u32, u32)>; 3]; 2],
) {
    let mut bgen = Vec::new();
    write_bgen_header(&mut bgen, 3, 2, FLAG_LAYOUT2, true).expect("header should write");
    write_sample_identifier_block(&mut bgen, &["sample_1", "sample_2", "sample_3"])
        .expect("sample block should write");
    let variant_offset = u32::try_from(bgen.len() - 4).expect("variant offset should fit u32");
    bgen[0..4].copy_from_slice(&variant_offset.to_le_bytes());

    write_layout2_variant_identifying_data(&mut bgen, "var1", "rs1", "1", 10, &["A", "G"])
        .expect("first variant identifying data should write");
    write_layout2_dosage_probability_block(&mut bgen, bit_depth, &variant_calls[0])
        .expect("first dosage probability block should write");
    write_layout2_variant_identifying_data(&mut bgen, "var2", "rs2", "2", 20, &["C", "T"])
        .expect("second variant identifying data should write");
    write_layout2_dosage_probability_block(&mut bgen, bit_depth, &variant_calls[1])
        .expect("second dosage probability block should write");

    fs::write(path, bgen).expect("bgen fixture should be written");
}

fn write_three_sample_two_variant_phased_dosage_bgen(
    path: &Path,
    bit_depth: u8,
    variant_calls: &[[Option<(u32, u32)>; 3]; 2],
) {
    let mut bgen = Vec::new();
    write_bgen_header(&mut bgen, 3, 2, FLAG_LAYOUT2, true).expect("header should write");
    write_sample_identifier_block(&mut bgen, &["sample_1", "sample_2", "sample_3"])
        .expect("sample block should write");
    let variant_offset = u32::try_from(bgen.len() - 4).expect("variant offset should fit u32");
    bgen[0..4].copy_from_slice(&variant_offset.to_le_bytes());

    write_layout2_variant_identifying_data(&mut bgen, "var1", "rs1", "1", 10, &["A", "G"])
        .expect("first variant identifying data should write");
    write_layout2_phased_dosage_probability_block(&mut bgen, bit_depth, &variant_calls[0])
        .expect("first phased dosage probability block should write");
    write_layout2_variant_identifying_data(&mut bgen, "var2", "rs2", "2", 20, &["C", "T"])
        .expect("second variant identifying data should write");
    write_layout2_phased_dosage_probability_block(&mut bgen, bit_depth, &variant_calls[1])
        .expect("second phased dosage probability block should write");

    fs::write(path, bgen).expect("bgen fixture should be written");
}

fn write_two_sample_two_variant_bgen_with_phased_calls(
    path: &Path,
    bit_depth: u8,
    variant_calls: &[[Option<(u32, u32)>; 2]; 2],
) {
    write_bgen_fixture(path, FLAG_LAYOUT2, 2, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("first variant identifying data should write");
        write_layout2_phased_dosage_probability_block(writer, bit_depth, &variant_calls[0])
            .expect("first phased dosage probability block should write");
        write_layout2_variant_identifying_data(writer, "var2", "rs2", "2", 20, &["C", "T"])
            .expect("second variant identifying data should write");
        write_layout2_phased_dosage_probability_block(writer, bit_depth, &variant_calls[1])
            .expect("second phased dosage probability block should write");
    });
}

fn write_two_sample_three_variant_phased_dosage_bgen(
    path: &Path,
    bit_depth: u8,
    variant_calls: &[[Option<(u32, u32)>; 2]; 3],
) {
    write_bgen_fixture(path, FLAG_LAYOUT2, 3, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "9", 10, &["A", "G"])
            .expect("first variant identifying data should write");
        write_layout2_phased_dosage_probability_block(writer, bit_depth, &variant_calls[0])
            .expect("first phased dosage probability block should write");
        write_layout2_variant_identifying_data(writer, "var2", "rs2", "1", 20, &["C", "T"])
            .expect("second variant identifying data should write");
        write_layout2_phased_dosage_probability_block(writer, bit_depth, &variant_calls[1])
            .expect("second phased dosage probability block should write");
        write_layout2_variant_identifying_data(writer, "var3", "rs3", "1", 30, &["G", "A"])
            .expect("third variant identifying data should write");
        write_layout2_phased_dosage_probability_block(writer, bit_depth, &variant_calls[2])
            .expect("third phased dosage probability block should write");
    });
}

fn write_two_sample_three_variant_dosage_bgen(
    path: &Path,
    bit_depth: u8,
    variant_calls: &[[Option<(u32, u32)>; 2]; 3],
) {
    write_bgen_fixture(path, FLAG_LAYOUT2, 3, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "9", 10, &["A", "G"])
            .expect("first variant identifying data should write");
        write_layout2_dosage_probability_block(writer, bit_depth, &variant_calls[0])
            .expect("first dosage probability block should write");
        write_layout2_variant_identifying_data(writer, "var2", "rs2", "1", 20, &["C", "T"])
            .expect("second variant identifying data should write");
        write_layout2_dosage_probability_block(writer, bit_depth, &variant_calls[1])
            .expect("second dosage probability block should write");
        write_layout2_variant_identifying_data(writer, "var3", "rs3", "1", 30, &["G", "A"])
            .expect("third variant identifying data should write");
        write_layout2_dosage_probability_block(writer, bit_depth, &variant_calls[2])
            .expect("third dosage probability block should write");
    });
}

fn write_two_sample_three_variant_mixed_allele_dosage_bgen(
    path: &Path,
    bit_depth: u8,
    variant_calls: &[[Option<(u32, u32)>; 2]; 3],
) {
    write_bgen_fixture(path, FLAG_LAYOUT2, 3, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("first variant identifying data should write");
        write_layout2_dosage_probability_block(writer, bit_depth, &variant_calls[0])
            .expect("first dosage probability block should write");
        write_layout2_variant_identifying_data(writer, "var2", "rs2", "2", 20, &["C", "T"])
            .expect("second variant identifying data should write");
        write_layout2_dosage_probability_block(writer, bit_depth, &variant_calls[1])
            .expect("second dosage probability block should write");
        write_layout2_variant_identifying_data(writer, "var3", "indel1", "1", 30, &["AT", "A"])
            .expect("third variant identifying data should write");
        write_layout2_dosage_probability_block(writer, bit_depth, &variant_calls[2])
            .expect("third dosage probability block should write");
    });
}

fn expected_dosage(bit_depth: u8, p_aa: u32, p_ab: u32) -> f32 {
    let denominator = ((1_u64 << bit_depth) - 1) as f32;
    let p_aa = p_aa as f32 / denominator;
    let p_ab = p_ab as f32 / denominator;
    p_ab + 2.0 * (1.0 - p_aa - p_ab)
}

fn expected_phased_a1_dosage(bit_depth: u8, p_hap0_a0: u32, p_hap1_a0: u32) -> f32 {
    let denominator = ((1_u64 << bit_depth) - 1) as f64;
    (2.0 - (p_hap0_a0 as f64 / denominator) - (p_hap1_a0 as f64 / denominator)).clamp(0.0, 2.0)
        as f32
}

fn expected_phased_a1_haplotype_dosage(bit_depth: u8, p_hap_a0: u32) -> f32 {
    let denominator = ((1_u64 << bit_depth) - 1) as f64;
    (1.0 - (p_hap_a0 as f64 / denominator)).clamp(0.0, 1.0) as f32
}

fn write_sample_file(path: &Path, rows: &[&str]) {
    let mut contents = String::from("ID_1 ID_2 missing\n0 0 0\n");
    for row in rows {
        contents.push_str(row);
        contents.push('\n');
    }
    fs::write(path, contents).expect("sample fixture should be written");
}

fn assert_genoio_error_contains(error: genoio_core::GenoioError, expected: &str) {
    let message = error.to_string();
    assert!(
        message.contains(expected),
        "expected error containing {expected:?}, got {message:?}"
    );
}

fn chrom_filter(chrom: &str) -> VariantFilter {
    VariantFilter::from_json_value(json!({
        "op": "predicate",
        "name": "chrom",
        "params": {"value": chrom},
    }))
    .expect("chrom filter should parse")
}

fn id_in_filter(ids: &[&str]) -> VariantFilter {
    VariantFilter::from_json_value(json!({
        "op": "predicate",
        "name": "id_in",
        "params": {"values": ids},
    }))
    .expect("id_in filter should parse")
}

fn snp_filter() -> VariantFilter {
    VariantFilter::from_json_value(json!({
        "op": "predicate",
        "name": "snp",
        "params": {},
    }))
    .expect("snp filter should parse")
}

fn genotype_stat_filter(name: &str, params: serde_json::Value) -> VariantFilter {
    VariantFilter::from_json_value(json!({
        "op": "predicate",
        "name": name,
        "params": params,
    }))
    .expect("genotype-stat filter should parse")
}

fn contradictory_chrom_filter() -> VariantFilter {
    VariantFilter::from_json_value(json!({
        "op": "and",
        "left": {
            "op": "predicate",
            "name": "chrom",
            "params": {"value": "1"},
        },
        "right": {
            "op": "predicate",
            "name": "chrom",
            "params": {"value": "2"},
        },
    }))
    .expect("contradictory chrom filter should parse")
}

fn bgen_block_options(
    requested_samples: Option<Vec<String>>,
    variant_filter: Option<VariantFilter>,
    matrix_kind: MatrixKind,
    return_metadata: bool,
) -> BlockReadOptions {
    BlockReadOptions {
        matrix_kind,
        sparse: false,
        requested_samples,
        variant_filter,
        dosage_source: DosageSource::Dosage,
        missing_policy: DenseMissingPolicy::Nan,
        return_samples: return_metadata,
        return_variants: return_metadata,
    }
}

fn write_mixed_reader_plink_fixture(dir: &Path) -> (PathBuf, PathBuf, PathBuf) {
    let bed = dir.join("mixed.bed");
    let bim = dir.join("mixed.bim");
    let fam = dir.join("mixed.fam");
    fs::write(&bed, [0x6c, 0x1b, 0x01, 0x0b, 0x2c, 0x08])
        .expect("mixed-reader bed fixture should be written");
    fs::write(&bim, "1 prs1 0 10 G A\n1 prs2 0 20 T C\n2 prs3 0 30 A G\n")
        .expect("mixed-reader bim fixture should be written");
    fs::write(&fam, "F1 S1 0 0 1 -9\nF1 S2 0 0 2 -9\n")
        .expect("mixed-reader fam fixture should be written");
    (bed, bim, fam)
}

fn plink1_mixed_reader_options() -> BlockReadOptions {
    BlockReadOptions {
        matrix_kind: MatrixKind::Genotype,
        sparse: true,
        requested_samples: None,
        variant_filter: None,
        dosage_source: DosageSource::Hardcall,
        missing_policy: DenseMissingPolicy::Raise,
        return_samples: true,
        return_variants: true,
    }
}

fn collect_bgen_dense_blocks(
    bgen: &Path,
    sample: Option<&Path>,
    options: BlockReadOptions,
    block_size: usize,
) -> Vec<DenseGenotypeMatrix> {
    let mut reader = BlockReader::open(
        BlockSource::Bgen {
            bgen: bgen.to_path_buf(),
            sample: sample.map(Path::to_path_buf),
        },
        options,
        block_size,
    )
    .expect("persistent bgen reader should open");
    let mut blocks = Vec::new();
    while let Some(output) = reader
        .next_block()
        .expect("persistent bgen block should decode")
    {
        let BlockOutput::Dense(matrix) = output else {
            panic!("bgen dense reader should return dense blocks");
        };
        blocks.push(matrix);
    }
    assert!(reader
        .next_block()
        .expect("persistent bgen EOF should be sticky")
        .is_none());
    blocks
}

fn concatenate_dense_blocks_sample_major(blocks: &[DenseGenotypeMatrix]) -> Vec<f32> {
    let Some(first) = blocks.first() else {
        return Vec::new();
    };
    let block_values = blocks
        .iter()
        .map(dense_values_sample_major)
        .collect::<Vec<_>>();
    let mut values = Vec::with_capacity(
        first.n_samples * blocks.iter().map(|block| block.n_variants).sum::<usize>(),
    );
    for sample_index in 0..first.n_samples {
        for (block, block_values) in blocks.iter().zip(&block_values) {
            let start = sample_index * block.n_variants;
            values.extend_from_slice(&block_values[start..start + block.n_variants]);
        }
    }
    values
}

fn concatenate_dense_blocks_missing_sample_major(blocks: &[DenseGenotypeMatrix]) -> Vec<bool> {
    let Some(first) = blocks.first() else {
        return Vec::new();
    };
    let block_missing = blocks
        .iter()
        .map(dense_missing_sample_major)
        .collect::<Vec<_>>();
    let mut missing = Vec::with_capacity(
        first.n_samples * blocks.iter().map(|block| block.n_variants).sum::<usize>(),
    );
    for sample_index in 0..first.n_samples {
        for (block, block_missing) in blocks.iter().zip(&block_missing) {
            let start = sample_index * block.n_variants;
            missing.extend_from_slice(&block_missing[start..start + block.n_variants]);
        }
    }
    missing
}

fn concatenate_block_variant_ids(blocks: &[DenseGenotypeMatrix]) -> Vec<String> {
    blocks
        .iter()
        .flat_map(|block| {
            variant_ids(variants(&block.variants))
                .into_iter()
                .map(str::to_owned)
        })
        .collect()
}

#[test]
fn pbr_rust_bgen_001_sequential_blocks_match_whole_read_at_exact_and_partial_boundaries() {
    let dir = unique_dir("pbr-bgen-sequential-boundaries");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [Some((204, 26)), Some((51, 128))],
        [Some((0, 255)), None],
        [Some((128, 64)), Some((64, 64))],
    ];
    write_two_sample_three_variant_dosage_bgen(&bgen, 8, &calls);

    let expected = genoio_io::read_bgen_dosage_dense_windowed(&bgen, None, None, None, None, false)
        .expect("whole bgen dosage read should decode");
    let partial_blocks = collect_bgen_dense_blocks(
        &bgen,
        None,
        bgen_block_options(None, None, MatrixKind::Genotype, true),
        2,
    );
    let exact_blocks = collect_bgen_dense_blocks(
        &bgen,
        None,
        bgen_block_options(None, None, MatrixKind::Genotype, true),
        3,
    );

    assert_eq!(
        partial_blocks
            .iter()
            .map(|block| block.n_variants)
            .collect::<Vec<_>>(),
        vec![2, 1]
    );
    assert_eq!(
        exact_blocks
            .iter()
            .map(|block| block.n_variants)
            .collect::<Vec<_>>(),
        vec![3]
    );
    assert_values_with_nan(
        &concatenate_dense_blocks_sample_major(&partial_blocks),
        &dense_values_sample_major(&expected),
        0.0,
    );
    assert_eq!(
        concatenate_dense_blocks_missing_sample_major(&partial_blocks),
        dense_missing_sample_major(&expected)
    );
    assert_eq!(
        concatenate_block_variant_ids(&partial_blocks),
        variant_ids(variants(&expected.variants))
    );
    for block in &partial_blocks {
        assert_eq!(block.samples, expected.samples);
    }
}

#[test]
fn pbr_rust_bgen_001_sequential_blocks_preserve_sample_and_variant_filters() {
    let dir = unique_dir("pbr-bgen-sequential-filters");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [Some((204, 26)), Some((51, 128))],
        [Some((0, 255)), None],
        [Some((128, 64)), Some((64, 64))],
    ];
    write_two_sample_three_variant_dosage_bgen(&bgen, 8, &calls);
    let requested_samples = vec!["sample_2".to_owned()];
    let filter = chrom_filter("1");

    let expected = ::genoio_io::read_bgen_dosage_dense_windowed(
        &bgen,
        None,
        Some(&requested_samples),
        Some(&filter),
        None,
        DenseMissingPolicy::Nan,
        true,
        true,
    )
    .expect("filtered whole bgen dosage read should decode");
    let blocks = collect_bgen_dense_blocks(
        &bgen,
        None,
        bgen_block_options(
            Some(requested_samples),
            Some(filter),
            MatrixKind::Genotype,
            true,
        ),
        1,
    );

    assert_eq!(
        blocks
            .iter()
            .map(|block| block.n_variants)
            .collect::<Vec<_>>(),
        vec![1, 1]
    );
    assert_values_with_nan(
        &concatenate_dense_blocks_sample_major(&blocks),
        &dense_values_sample_major(&expected),
        0.0,
    );
    assert_eq!(
        concatenate_block_variant_ids(&blocks),
        variant_ids(variants(&expected.variants))
    );
    assert!(blocks.iter().all(|block| block.samples == expected.samples));
}

#[test]
fn pbr_rust_bgen_001_sequential_matrix_only_and_all_filtered_reads_are_persistent() {
    let dir = unique_dir("pbr-bgen-sequential-empty-matrix-only");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [Some((204, 26)), Some((51, 128))],
        [Some((0, 255)), None],
        [Some((128, 64)), Some((64, 64))],
    ];
    write_two_sample_three_variant_dosage_bgen(&bgen, 8, &calls);

    let expected = genoio_io::read_bgen_dosage_dense_windowed(&bgen, None, None, None, None, true)
        .expect("matrix-only whole bgen dosage read should decode");
    let blocks = collect_bgen_dense_blocks(
        &bgen,
        None,
        bgen_block_options(None, None, MatrixKind::Genotype, false),
        2,
    );
    assert_values_with_nan(
        &concatenate_dense_blocks_sample_major(&blocks),
        &dense_values_sample_major(&expected),
        0.0,
    );
    assert!(blocks
        .iter()
        .all(|block| block.samples.is_none() && block.variants.is_none()));

    let empty_blocks = collect_bgen_dense_blocks(
        &bgen,
        None,
        bgen_block_options(
            None,
            Some(contradictory_chrom_filter()),
            MatrixKind::Genotype,
            true,
        ),
        2,
    );
    assert!(empty_blocks.is_empty());
}

#[test]
fn pbr_rust_bgen_001_rejects_unsupported_bgen_block_representations() {
    let options = bgen_block_options(None, None, MatrixKind::Genotype, true);
    let source = BlockSource::Bgen {
        bgen: PathBuf::from("unused.bgen"),
        sample: None,
    };

    let sparse_error = BlockReader::open(
        source.clone(),
        BlockReadOptions {
            sparse: true,
            ..options.clone()
        },
        2,
    )
    .expect_err("sparse bgen blocks should be rejected before source opening");
    let hardcall_error = BlockReader::open(
        source,
        BlockReadOptions {
            dosage_source: DosageSource::Hardcall,
            ..options
        },
        2,
    )
    .expect_err("hardcall bgen blocks should be rejected before source opening");

    assert!(matches!(
        sparse_error,
        genoio_core::GenoioError::UnsupportedRepresentation { .. }
    ));
    assert!(matches!(
        hardcall_error,
        genoio_core::GenoioError::UnsupportedRepresentation { .. }
    ));
}

#[test]
fn pbr_rust_bgen_002_sequential_haplotype_blocks_match_whole_read() {
    let dir = unique_dir("pbr-bgen-sequential-haplotype");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [Some((255, 0)), Some((128, 64))],
        [Some((0, 255)), None],
        [Some((64, 192)), Some((32, 224))],
    ];
    write_two_sample_three_variant_phased_dosage_bgen(&bgen, 8, &calls);

    let expected =
        genoio_io::read_bgen_haplotypes_dosage_dense_windowed(&bgen, None, None, None, None, false)
            .expect("whole bgen haplotype dosage read should decode");
    let blocks = collect_bgen_dense_blocks(
        &bgen,
        None,
        bgen_block_options(None, None, MatrixKind::Haplotype, true),
        2,
    );

    assert_eq!(
        blocks
            .iter()
            .map(|block| block.n_variants)
            .collect::<Vec<_>>(),
        vec![2, 1]
    );
    assert_values_with_nan(
        &concatenate_dense_blocks_sample_major(&blocks),
        &dense_values_sample_major(&expected),
        0.0,
    );
    assert_eq!(
        concatenate_dense_blocks_missing_sample_major(&blocks),
        dense_missing_sample_major(&expected)
    );
    assert_eq!(
        concatenate_block_variant_ids(&blocks),
        variant_ids(variants(&expected.variants))
    );
    assert!(blocks.iter().all(|block| block.samples == expected.samples));

    let requested_samples = vec!["sample_2".to_owned()];
    let filter = genotype_stat_filter("missing_rate", json!({"max": 0.0}));
    let filtered_expected = ::genoio_io::read_bgen_haplotypes_dosage_dense_windowed(
        &bgen,
        None,
        Some(&requested_samples),
        Some(&filter),
        None,
        DenseMissingPolicy::Nan,
        true,
        true,
    )
    .expect("filtered whole bgen haplotype dosage read should decode");
    let filtered_blocks = collect_bgen_dense_blocks(
        &bgen,
        None,
        bgen_block_options(
            Some(requested_samples),
            Some(filter),
            MatrixKind::Haplotype,
            true,
        ),
        1,
    );
    assert_values_with_nan(
        &concatenate_dense_blocks_sample_major(&filtered_blocks),
        &dense_values_sample_major(&filtered_expected),
        0.0,
    );
    assert_eq!(
        concatenate_block_variant_ids(&filtered_blocks),
        variant_ids(variants(&filtered_expected.variants))
    );
    assert!(filtered_blocks
        .iter()
        .all(|block| block.samples == filtered_expected.samples));

    let matrix_only_expected =
        genoio_io::read_bgen_haplotypes_dosage_dense_windowed(&bgen, None, None, None, None, true)
            .expect("matrix-only whole bgen haplotype dosage read should decode");
    let matrix_only_blocks = collect_bgen_dense_blocks(
        &bgen,
        None,
        bgen_block_options(None, None, MatrixKind::Haplotype, false),
        2,
    );
    assert_values_with_nan(
        &concatenate_dense_blocks_sample_major(&matrix_only_blocks),
        &dense_values_sample_major(&matrix_only_expected),
        0.0,
    );
    assert!(matrix_only_blocks
        .iter()
        .all(|block| block.samples.is_none() && block.variants.is_none()));
}

#[test]
fn pbr_rust_bgen_002_indexed_genotype_blocks_skip_out_of_region_payloads() {
    let dir = unique_dir("pbr-bgen-indexed-genotype-pushdown");
    let bgen = dir.join("tiny.bgen");
    write_indexed_bgen_with_invalid_out_of_region_variant(&bgen);
    let filter = VariantFilter::from_json_value(json!({
        "op": "predicate",
        "name": "region",
        "params": {"value": "2:1-30"}
    }))
    .expect("region filter should parse");

    let expected =
        genoio_io::read_bgen_dosage_dense_windowed(&bgen, None, None, Some(&filter), None, false)
            .expect("whole indexed bgen dosage read should decode");
    let blocks = collect_bgen_dense_blocks(
        &bgen,
        None,
        bgen_block_options(None, Some(filter), MatrixKind::Genotype, true),
        1,
    );

    assert_eq!(blocks.len(), 1);
    assert_values_with_nan(
        &concatenate_dense_blocks_sample_major(&blocks),
        &dense_values_sample_major(&expected),
        0.0,
    );
    assert_eq!(
        concatenate_block_variant_ids(&blocks),
        variant_ids(variants(&expected.variants))
    );
}

#[test]
fn pbr_rust_bgen_002_indexed_haplotype_blocks_skip_out_of_region_payloads() {
    let dir = unique_dir("pbr-bgen-indexed-haplotype-pushdown");
    let bgen = dir.join("tiny.bgen");
    write_indexed_phased_bgen_with_invalid_out_of_region_variant(&bgen);
    let filter = VariantFilter::from_json_value(json!({
        "op": "predicate",
        "name": "region",
        "params": {"value": "2:1-30"}
    }))
    .expect("region filter should parse");

    let expected = genoio_io::read_bgen_haplotypes_dosage_dense_windowed(
        &bgen,
        None,
        None,
        Some(&filter),
        None,
        false,
    )
    .expect("whole indexed bgen haplotype read should decode");
    let blocks = collect_bgen_dense_blocks(
        &bgen,
        None,
        bgen_block_options(None, Some(filter), MatrixKind::Haplotype, true),
        1,
    );

    assert_eq!(blocks.len(), 1);
    assert_values_with_nan(
        &concatenate_dense_blocks_sample_major(&blocks),
        &dense_values_sample_major(&expected),
        0.0,
    );
    assert_eq!(
        concatenate_block_variant_ids(&blocks),
        variant_ids(variants(&expected.variants))
    );
}

#[test]
fn pbr_rust_bgen_002_indexed_blocks_preserve_source_order_not_coordinate_order() {
    let dir = unique_dir("pbr-bgen-indexed-source-order");
    let genotype_bgen = dir.join("genotype.bgen");
    let haplotype_bgen = dir.join("haplotype.bgen");
    write_indexed_bgen_with_unsorted_region_positions(&genotype_bgen);
    write_indexed_phased_bgen_with_unsorted_region_positions(&haplotype_bgen);
    let filter = VariantFilter::from_json_value(json!({
        "op": "predicate",
        "name": "region",
        "params": {"value": "22:1-40"}
    }))
    .expect("region filter should parse");

    for (bgen, matrix_kind) in [
        (&genotype_bgen, MatrixKind::Genotype),
        (&haplotype_bgen, MatrixKind::Haplotype),
    ] {
        let blocks = collect_bgen_dense_blocks(
            bgen,
            None,
            bgen_block_options(None, Some(filter.clone()), matrix_kind, true),
            1,
        );
        assert_eq!(
            concatenate_block_variant_ids(&blocks),
            vec!["rs_late", "rs_early"]
        );
    }
}

#[test]
fn bgen_dosage_dense_metadata_filters_match_variant_metadata() {
    let dir = unique_dir("bgen-dosage-metadata-filters");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [Some((255, 0)), Some((255, 0))],
        [Some((0, 255)), None],
        [Some((128, 64)), Some((64, 64))],
    ];
    write_two_sample_three_variant_mixed_allele_dosage_bgen(&bgen, 8, &calls);

    let cases = [
        (id_in_filter(&["rs2", "indel1"]), vec!["rs2", "indel1"]),
        (chrom_filter("1"), vec!["rs1", "indel1"]),
        (snp_filter(), vec!["rs1", "rs2"]),
    ];

    for (filter, expected_ids) in cases {
        let dense = genoio_io::read_bgen_dosage_dense_windowed(
            &bgen,
            None,
            None,
            Some(&filter),
            None,
            false,
        )
        .expect("bgen dosage metadata filter should decode");

        assert_eq!(dense.n_variants, expected_ids.len());
        assert_eq!(variant_ids(variants(&dense.variants)), expected_ids);
        assert_eq!(dense.diagnostics.candidate_variants, 3);
        assert_eq!(
            dense.diagnostics.dropped_metadata_variants,
            3 - expected_ids.len()
        );
    }
}

#[test]
fn bgen_dosage_dense_decodes_uncompressed_bit_depth_8() {
    let dir = unique_dir("bgen-dosage-bit-depth-8");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [Some((204, 26)), Some((51, 128))],
        [Some((0, 255)), Some((102, 102))],
    ];
    write_two_sample_two_variant_dosage_bgen(&bgen, 8, &calls);

    let dense = genoio_io::read_bgen_dosage_dense_windowed(&bgen, None, None, None, None, false)
        .expect("bgen dosage should decode");

    assert_eq!(dense.n_samples, 2);
    assert_eq!(dense.n_variants, 2);
    assert_eq!(dense.values.len(), 4);
    let expected = vec![
        expected_dosage(8, 204, 26),
        expected_dosage(8, 0, 255),
        expected_dosage(8, 51, 128),
        expected_dosage(8, 102, 102),
    ];
    for (observed, expected) in dense.values.iter().zip(expected) {
        assert!((observed - expected).abs() <= 2.0 / 255.0);
    }
    assert_eq!(
        dense_missing_sample_major(&dense),
        vec![false, false, false, false]
    );
}

#[test]
fn bgen_dosage_dense_decodes_uncompressed_bit_depth_16() {
    let dir = unique_dir("bgen-dosage-bit-depth-16");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [Some((52_428, 6_554)), Some((13_107, 32_768))],
        [Some((0, 65_535)), Some((26_214, 26_214))],
    ];
    write_two_sample_two_variant_dosage_bgen(&bgen, 16, &calls);

    let dense = genoio_io::read_bgen_dosage_dense_windowed(&bgen, None, None, None, None, false)
        .expect("bgen dosage should decode");

    assert_eq!(dense.n_samples, 2);
    assert_eq!(dense.n_variants, 2);
    let expected = vec![
        expected_dosage(16, 52_428, 6_554),
        expected_dosage(16, 0, 65_535),
        expected_dosage(16, 13_107, 32_768),
        expected_dosage(16, 26_214, 26_214),
    ];
    for (observed, expected) in dense.values.iter().zip(expected) {
        assert!((observed - expected).abs() <= 2.0 / 65_535.0);
    }
    assert_eq!(
        dense_missing_sample_major(&dense),
        vec![false, false, false, false]
    );
}

#[test]
fn bgen_dosage_dense_decodes_phased_as_collapsed_a1_dosage() {
    let dir = unique_dir("bgen-phased-dosage");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [Some((255, 0)), Some((128, 64)), Some((0, 0))],
        [Some((0, 255)), None, Some((255, 255))],
    ];
    write_three_sample_two_variant_phased_dosage_bgen(&bgen, 8, &calls);

    let dense = genoio_io::read_bgen_dosage_dense_windowed(&bgen, None, None, None, None, false)
        .expect("phased bgen dosage should decode");

    assert_eq!(dense.n_samples, 3);
    assert_eq!(dense.n_variants, 2);
    let expected = vec![
        expected_phased_a1_dosage(8, 255, 0),
        expected_phased_a1_dosage(8, 0, 255),
        expected_phased_a1_dosage(8, 128, 64),
        f32::NAN,
        expected_phased_a1_dosage(8, 0, 0),
        expected_phased_a1_dosage(8, 255, 255),
    ];
    assert_values_with_nan(&dense.values, &expected, 2.0 / 255.0);
    assert_eq!(
        dense_missing_sample_major(&dense),
        vec![false, false, false, true, false, false]
    );
}

#[test]
fn bgen_dosage_dense_preserves_32_bit_low_end_phased_a1_dosage() {
    let dir = unique_dir("bgen-phased-dosage-bit32-low-end");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [
            Some((u32::MAX - 1, u32::MAX)),
            Some((u32::MAX, u32::MAX)),
            Some((u32::MAX, u32::MAX)),
        ],
        [
            Some((u32::MAX, u32::MAX)),
            Some((u32::MAX, u32::MAX)),
            Some((u32::MAX, u32::MAX)),
        ],
    ];
    write_three_sample_two_variant_phased_dosage_bgen(&bgen, 32, &calls);

    let dense = genoio_io::read_bgen_dosage_dense_windowed(&bgen, None, None, None, None, false)
        .expect("32-bit phased bgen dosage should decode");

    let expected = expected_phased_a1_dosage(32, u32::MAX - 1, u32::MAX);
    assert!(expected > 0.0);
    assert!(
        dense.values[0] > 0.0,
        "expected low-end phased A1 dosage to remain nonzero, got {}",
        dense.values[0]
    );
    assert!((dense.values[0] - expected).abs() <= f32::EPSILON);
}

#[test]
fn bgen_haplotype_dosage_dense_decodes_phased_expected_a1_rows() {
    let dir = unique_dir("bgen-haplo-dosage");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [Some((255, 0)), Some((128, 64)), Some((0, 0))],
        [Some((0, 255)), None, Some((255, 255))],
    ];
    write_three_sample_two_variant_phased_dosage_bgen(&bgen, 8, &calls);

    let dense =
        genoio_io::read_bgen_haplotypes_dosage_dense_windowed(&bgen, None, None, None, None, false)
            .expect("phased bgen haplotype dosage should decode");

    assert_eq!(dense.n_samples, 6);
    assert_eq!(dense.n_variants, 2);
    assert_eq!(dense.layout, DenseLayout::VariantMajor);
    let expected = vec![
        expected_phased_a1_haplotype_dosage(8, 255),
        expected_phased_a1_haplotype_dosage(8, 0),
        expected_phased_a1_haplotype_dosage(8, 128),
        expected_phased_a1_haplotype_dosage(8, 64),
        expected_phased_a1_haplotype_dosage(8, 0),
        expected_phased_a1_haplotype_dosage(8, 0),
        expected_phased_a1_haplotype_dosage(8, 0),
        expected_phased_a1_haplotype_dosage(8, 255),
        f32::NAN,
        f32::NAN,
        expected_phased_a1_haplotype_dosage(8, 255),
        expected_phased_a1_haplotype_dosage(8, 255),
    ];
    assert_values_with_nan(&dense.values, &expected, 1.0 / 255.0);
    assert_eq!(
        dense_missing_sample_major(&dense),
        vec![false, false, false, false, false, true, false, true, false, false, false, false]
    );
    assert_eq!(
        dense
            .samples
            .as_ref()
            .expect("sample metadata")
            .iter()
            .map(|sample| sample.iid.as_str())
            .collect::<Vec<_>>(),
        vec!["sample_1", "sample_1", "sample_2", "sample_2", "sample_3", "sample_3"]
    );
    assert_eq!(
        dense
            .samples
            .as_ref()
            .expect("sample metadata")
            .iter()
            .map(|sample| sample.source_sample_index)
            .collect::<Vec<_>>(),
        vec![Some(0), Some(0), Some(1), Some(1), Some(2), Some(2)]
    );
    assert_eq!(
        dense
            .samples
            .as_ref()
            .expect("sample metadata")
            .iter()
            .map(|sample| sample.haplotype_index)
            .collect::<Vec<_>>(),
        vec![Some(0), Some(1), Some(0), Some(1), Some(0), Some(1)]
    );
}

#[test]
fn bgen_haplotype_dosage_preserves_32_bit_low_end_a1_probability() {
    let dir = unique_dir("bgen-haplo-dosage-bit32-low-end");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [
            Some((u32::MAX - 1, u32::MAX)),
            Some((u32::MAX, u32::MAX)),
            Some((u32::MAX, u32::MAX)),
        ],
        [
            Some((u32::MAX, u32::MAX)),
            Some((u32::MAX, u32::MAX)),
            Some((u32::MAX, u32::MAX)),
        ],
    ];
    write_three_sample_two_variant_phased_dosage_bgen(&bgen, 32, &calls);

    let dense =
        genoio_io::read_bgen_haplotypes_dosage_dense_windowed(&bgen, None, None, None, None, false)
            .expect("32-bit phased bgen haplotype dosage should decode");

    let expected = expected_phased_a1_haplotype_dosage(32, u32::MAX - 1);
    assert!(expected > 0.0);
    assert!(
        dense.values[0] > 0.0,
        "expected low-end A1 haplotype dosage to remain nonzero, got {}",
        dense.values[0]
    );
    assert!((dense.values[0] - expected).abs() <= f32::EPSILON);
}

#[test]
fn bgen_haplotype_dosage_sample_filter_uses_source_order_and_haplotype_order() {
    let dir = unique_dir("bgen-haplo-dosage-sample-filter");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [Some((255, 0)), Some((128, 64)), Some((0, 0))],
        [Some((0, 255)), None, Some((255, 255))],
    ];
    write_three_sample_two_variant_phased_dosage_bgen(&bgen, 8, &calls);
    let requested_samples = vec!["sample_3".to_string(), "sample_1".to_string()];

    let dense = genoio_io::read_bgen_haplotypes_dosage_dense_windowed(
        &bgen,
        None,
        Some(&requested_samples),
        None,
        None,
        false,
    )
    .expect("phased bgen haplotype dosage sample filter should decode");

    assert_eq!(dense.n_samples, 4);
    assert_eq!(
        dense
            .samples
            .as_ref()
            .expect("sample metadata")
            .iter()
            .map(|sample| sample.iid.as_str())
            .collect::<Vec<_>>(),
        vec!["sample_1", "sample_1", "sample_3", "sample_3"]
    );
    assert_eq!(
        dense
            .samples
            .as_ref()
            .expect("sample metadata")
            .iter()
            .map(|sample| sample.source_sample_index)
            .collect::<Vec<_>>(),
        vec![Some(0), Some(0), Some(2), Some(2)]
    );
    assert_eq!(
        dense
            .samples
            .as_ref()
            .expect("sample metadata")
            .iter()
            .map(|sample| sample.haplotype_index)
            .collect::<Vec<_>>(),
        vec![Some(0), Some(1), Some(0), Some(1)]
    );
    assert_eq!(dense.layout, DenseLayout::VariantMajor);
    let expected = vec![
        expected_phased_a1_haplotype_dosage(8, 255),
        expected_phased_a1_haplotype_dosage(8, 0),
        expected_phased_a1_haplotype_dosage(8, 0),
        expected_phased_a1_haplotype_dosage(8, 0),
        expected_phased_a1_haplotype_dosage(8, 0),
        expected_phased_a1_haplotype_dosage(8, 255),
        expected_phased_a1_haplotype_dosage(8, 255),
        expected_phased_a1_haplotype_dosage(8, 255),
    ];
    for (observed, expected) in dense.values.iter().zip(expected) {
        assert!((observed - expected).abs() <= 1.0 / 255.0);
    }
}

#[test]
fn bgen_haplotype_dosage_preserves_missing_sample_calls() {
    let dir = unique_dir("bgen-haplo-dosage-missing");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [Some((255, 0)), None, Some((0, 0))],
        [Some((0, 255)), Some((128, 64)), Some((255, 255))],
    ];
    write_three_sample_two_variant_phased_dosage_bgen(&bgen, 8, &calls);

    let dense =
        genoio_io::read_bgen_haplotypes_dosage_dense_windowed(&bgen, None, None, None, None, false)
            .expect("phased bgen haplotype missing calls should decode");

    assert_eq!(dense.n_samples, 6);
    assert_eq!(dense.n_variants, 2);
    assert_eq!(dense.layout, DenseLayout::VariantMajor);
    assert_eq!(
        dense_missing_sample_major(&dense),
        vec![false, false, false, false, true, false, true, false, false, false, false, false]
    );
}

#[test]
fn bgen_haplotype_metadata_filters_skip_unphased_records_before_decode() {
    let dir = unique_dir("bgen-haplo-skip-unphased-metadata");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2, 2, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("first variant identifying data should write");
        write_layout2_dosage_probability_block(writer, 8, &[Some((255, 0)), Some((255, 0))])
            .expect("unphased probability block should write");
        write_layout2_variant_identifying_data(writer, "var2", "rs2", "2", 20, &["C", "T"])
            .expect("second variant identifying data should write");
        write_layout2_phased_dosage_probability_block(
            writer,
            8,
            &[Some((0, 255)), Some((102, 102))],
        )
        .expect("phased probability block should write");
    });
    let filter = chrom_filter("2");

    let dense = genoio_io::read_bgen_haplotypes_dosage_dense_windowed(
        &bgen,
        None,
        None,
        Some(&filter),
        None,
        false,
    )
    .expect("metadata-rejected unphased probabilities should be skipped");

    assert_eq!(dense.n_variants, 1);
    assert_eq!(variant_id(variants(&dense.variants), 0), "rs2");
    assert_eq!(dense.diagnostics.dropped_metadata_variants, 1);
}

#[test]
fn bgen_haplotype_dosage_genotype_stat_filters_use_collapsed_diploid_dosage() {
    let dir = unique_dir("bgen-haplo-stat-filter");
    let bgen = dir.join("tiny.bgen");
    let calls = [[Some((255, 255)), Some((255, 255))], [Some((0, 255)), None]];
    write_two_sample_two_variant_bgen_with_phased_calls(&bgen, 8, &calls);
    let filter = genotype_stat_filter("maf", json!({"min": 0.2}));

    let dense = genoio_io::read_bgen_haplotypes_dosage_dense_windowed(
        &bgen,
        None,
        None,
        Some(&filter),
        None,
        false,
    )
    .expect("haplotype genotype-stat filter should decode");

    assert_eq!(dense.n_samples, 4);
    assert_eq!(dense.n_variants, 1);
    assert_eq!(variant_id(variants(&dense.variants), 0), "rs2");
    assert_values_with_nan(&dense.values, &[1.0, 0.0, f32::NAN, f32::NAN], 0.0);
    assert_eq!(
        dense_missing_sample_major(&dense),
        vec![false, false, true, true]
    );
    assert_eq!(dense.diagnostics.dropped_genotype_variants, 1);
}

#[test]
fn bgen_haplotype_dosage_window_is_over_filtered_retained_variants() {
    let dir = unique_dir("bgen-haplo-filtered-window");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [Some((204, 26)), Some((51, 128))],
        [Some((0, 255)), Some((102, 102))],
        [Some((255, 0)), Some((0, 0))],
    ];
    write_two_sample_three_variant_phased_dosage_bgen(&bgen, 8, &calls);
    let filter = chrom_filter("1");

    let dense = genoio_io::read_bgen_haplotypes_dosage_dense_windowed(
        &bgen,
        None,
        None,
        Some(&filter),
        Some(VariantWindow { start: 1, len: 1 }),
        false,
    )
    .expect("filtered haplotype retained window should decode");

    assert_eq!(dense.n_samples, 4);
    assert_eq!(dense.n_variants, 1);
    assert_eq!(variant_id(variants(&dense.variants), 0), "rs3");
    assert_eq!(
        dense.values,
        vec![
            expected_phased_a1_haplotype_dosage(8, 255),
            expected_phased_a1_haplotype_dosage(8, 0),
            expected_phased_a1_haplotype_dosage(8, 0),
            expected_phased_a1_haplotype_dosage(8, 0),
        ]
    );
}

#[test]
fn bgen_haplotype_dosage_region_filter_uses_bgi_index_to_skip_out_of_region_payloads() {
    let dir = unique_dir("bgen-haplo-bgi-region");
    let bgen = dir.join("tiny.bgen");
    write_indexed_phased_bgen_with_invalid_out_of_region_variant(&bgen);
    let filter = VariantFilter::from_json_value(json!({
        "op": "predicate",
        "name": "region",
        "params": {"value": "2:1-30"}
    }))
    .expect("region filter should parse");

    let dense = genoio_io::read_bgen_haplotypes_dosage_dense_windowed(
        &bgen,
        None,
        None,
        Some(&filter),
        None,
        false,
    )
    .expect("indexed haplotype region filter should not decode out-of-region payloads");

    assert_eq!(dense.n_samples, 4);
    assert_eq!(dense.n_variants, 1);
    assert_eq!(variant_id(variants(&dense.variants), 0), "rs2");
    assert_eq!(dense.diagnostics.candidate_variants, 1);
}

#[test]
fn bgen_haplotype_dosage_indexed_region_preserves_source_variant_order() {
    let dir = unique_dir("bgen-haplo-bgi-source-order");
    let bgen = dir.join("tiny.bgen");
    write_indexed_phased_bgen_with_unsorted_region_positions(&bgen);
    let filter = VariantFilter::from_json_value(json!({
        "op": "predicate",
        "name": "region",
        "params": {"value": "22:1-40"}
    }))
    .expect("region filter should parse");

    let dense = genoio_io::read_bgen_haplotypes_dosage_dense_windowed(
        &bgen,
        None,
        None,
        Some(&filter),
        None,
        false,
    )
    .expect("indexed haplotype region filter should decode");

    assert_eq!(
        variant_ids(variants(&dense.variants)),
        vec!["rs_late", "rs_early"]
    );
    assert_eq!(dense.n_samples, 4);
    assert_eq!(dense.n_variants, 2);
}

#[test]
fn bgen_dosage_dense_empty_for_always_false_filter() {
    let dir = unique_dir("bgen-dosage-always-false");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [Some((204, 26)), Some((51, 128))],
        [Some((0, 255)), Some((102, 102))],
    ];
    write_two_sample_two_variant_dosage_bgen(&bgen, 8, &calls);
    let filter = contradictory_chrom_filter();

    assert!(filter.is_always_false());
    let dense =
        genoio_io::read_bgen_dosage_dense_windowed(&bgen, None, None, Some(&filter), None, false)
            .expect("always-false bgen dosage filter should return empty dense matrix");

    assert_eq!(dense.n_samples, 2);
    assert_eq!(dense.n_variants, 0);
    assert!(dense.values.is_empty());
    assert!(dense_missing_sample_major(&dense).is_empty());
    assert_eq!(
        dense
            .samples
            .as_ref()
            .expect("sample metadata")
            .iter()
            .map(|sample| sample.iid.as_str())
            .collect::<Vec<_>>(),
        vec!["sample_1", "sample_2"]
    );
    assert_eq!(variants(&dense.variants).len(), 0);
    assert_eq!(dense.diagnostics.candidate_variants, 0);
    assert_eq!(dense.diagnostics.retained_variants, 0);
    assert_eq!(dense.diagnostics.dropped_metadata_variants, 0);
    assert_eq!(dense.diagnostics.dropped_genotype_variants, 0);
}

#[test]
fn bgen_dosage_dense_empty_for_metadata_filter_with_no_matches() {
    let dir = unique_dir("bgen-dosage-empty-metadata-filter");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [Some((204, 26)), Some((51, 128))],
        [Some((0, 255)), Some((102, 102))],
    ];
    write_two_sample_two_variant_dosage_bgen(&bgen, 8, &calls);
    let filter = chrom_filter("9");

    let dense =
        genoio_io::read_bgen_dosage_dense_windowed(&bgen, None, None, Some(&filter), None, false)
            .expect("nonmatching metadata bgen dosage filter should return empty dense matrix");

    assert_eq!(dense.n_samples, 2);
    assert_eq!(dense.n_variants, 0);
    assert!(dense.values.is_empty());
    assert!(dense_missing_sample_major(&dense).is_empty());
    assert_eq!(variants(&dense.variants).len(), 0);
    assert_eq!(dense.diagnostics.candidate_variants, 2);
    assert_eq!(dense.diagnostics.retained_variants, 0);
    assert_eq!(dense.diagnostics.dropped_metadata_variants, 2);
    assert_eq!(dense.diagnostics.dropped_genotype_variants, 0);
}

#[test]
fn bgen_dosage_dense_genotype_stat_filters_match_dosage_values() {
    let dir = unique_dir("bgen-dosage-genotype-stat-filters");
    let bgen = dir.join("tiny.bgen");
    let calls = [[Some((255, 0)), Some((255, 0))], [Some((0, 255)), None]];
    write_two_sample_two_variant_dosage_bgen(&bgen, 8, &calls);

    let cases = [
        (
            genotype_stat_filter("maf", json!({"min": 0.2})),
            "rs2",
            vec![1.0, f32::NAN],
            vec![false, true],
        ),
        (
            genotype_stat_filter("mac", json!({"min": 1, "max": 1})),
            "rs2",
            vec![1.0, f32::NAN],
            vec![false, true],
        ),
        (
            genotype_stat_filter("missing_rate", json!({"max": 0.0})),
            "rs1",
            vec![0.0, 0.0],
            vec![false, false],
        ),
        (
            genotype_stat_filter("polymorphic", json!({})),
            "rs2",
            vec![1.0, f32::NAN],
            vec![false, true],
        ),
    ];

    for (filter, expected_id, expected_values, expected_missing) in cases {
        let dense = genoio_io::read_bgen_dosage_dense_windowed(
            &bgen,
            None,
            None,
            Some(&filter),
            None,
            false,
        )
        .expect("bgen dosage genotype-stat filter should decode");

        assert_eq!(dense.n_samples, 2);
        assert_eq!(dense.n_variants, 1);
        assert_eq!(variant_id(variants(&dense.variants), 0), expected_id);
        assert_values_with_nan(&dense.values, &expected_values, 2.0 / 255.0);
        assert_eq!(dense_missing_sample_major(&dense), expected_missing);
        assert_eq!(dense.diagnostics.candidate_variants, 2);
        assert_eq!(dense.diagnostics.retained_variants, 1);
        assert_eq!(dense.diagnostics.dropped_genotype_variants, 1);
    }
}

#[test]
fn bgen_dosage_dense_preserves_missing_sample_calls() {
    let dir = unique_dir("bgen-dosage-missing");
    let bgen = dir.join("tiny.bgen");
    let calls = [[Some((204, 26)), None], [Some((0, 255)), Some((102, 102))]];
    write_two_sample_two_variant_dosage_bgen(&bgen, 8, &calls);

    let dense = genoio_io::read_bgen_dosage_dense_windowed(&bgen, None, None, None, None, false)
        .expect("bgen dosage should decode");

    assert_eq!(dense.n_samples, 2);
    assert_eq!(dense.n_variants, 2);
    assert_values_with_nan(
        &dense.values,
        &[
            expected_dosage(8, 204, 26),
            expected_dosage(8, 0, 255),
            f32::NAN,
            expected_dosage(8, 102, 102),
        ],
        0.0,
    );
    assert_eq!(
        dense_missing_sample_major(&dense),
        vec![false, false, true, false]
    );
}

#[test]
fn bgen_dosage_dense_matrix_only_omits_metadata() {
    let dir = unique_dir("bgen-dosage-matrix-only");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [Some((204, 26)), Some((51, 128))],
        [Some((0, 255)), Some((102, 102))],
    ];
    write_two_sample_two_variant_dosage_bgen(&bgen, 8, &calls);

    let dense = genoio_io::read_bgen_dosage_dense_windowed(&bgen, None, None, None, None, true)
        .expect("matrix-only bgen dosage should decode");

    assert_eq!(dense.n_samples, 2);
    assert_eq!(dense.n_variants, 2);
    assert!(dense.samples.is_none());
    assert!(dense.variants.is_none());
    assert_eq!(
        dense.values,
        vec![
            expected_dosage(8, 204, 26),
            expected_dosage(8, 0, 255),
            expected_dosage(8, 51, 128),
            expected_dosage(8, 102, 102),
        ]
    );
    assert_eq!(
        dense_missing_sample_major(&dense),
        vec![false, false, false, false]
    );
}

#[test]
fn bgen_dosage_dense_matrix_only_skips_unneeded_metadata_strings() {
    let dir = unique_dir("bgen-dosage-matrix-only-skip-metadata-strings");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2, 1, |writer| {
        write_layout2_variant_identifying_data_with_raw_id(
            writer,
            &[0xff],
            "rs1",
            "1",
            10,
            &["A", "G"],
        )
        .expect("variant identifying data should write");
        write_layout2_dosage_probability_block(writer, 8, &[Some((204, 26)), Some((51, 128))])
            .expect("dosage probability block should write");
    });

    let dense = genoio_io::read_bgen_dosage_dense_windowed(&bgen, None, None, None, None, true)
        .expect("matrix-only bgen dosage should not decode metadata strings");

    assert_eq!(dense.n_samples, 2);
    assert_eq!(dense.n_variants, 1);
    assert!(dense.variants.is_none());
    assert_eq!(
        dense.values,
        vec![expected_dosage(8, 204, 26), expected_dosage(8, 51, 128)]
    );
}

#[test]
fn bgen_dosage_dense_matrix_only_preserves_variant_count_with_no_selected_samples() {
    let dir = unique_dir("bgen-dosage-matrix-only-empty-samples");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [Some((204, 26)), Some((51, 128))],
        [Some((0, 255)), Some((102, 102))],
    ];
    write_two_sample_two_variant_dosage_bgen(&bgen, 8, &calls);
    let requested_samples: Vec<String> = Vec::new();

    let dense = genoio_io::read_bgen_dosage_dense_windowed(
        &bgen,
        None,
        Some(&requested_samples),
        None,
        None,
        true,
    )
    .expect("matrix-only bgen dosage with no selected samples should decode");

    assert_eq!(dense.n_samples, 0);
    assert_eq!(dense.n_variants, 2);
    assert!(dense.samples.is_none());
    assert!(dense.variants.is_none());
    assert!(dense.values.is_empty());
    assert!(dense_missing_sample_major(&dense).is_empty());
}

#[test]
fn bgen_dosage_dense_sample_filter_uses_source_order() {
    let dir = unique_dir("bgen-dosage-sample-filter");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [Some((204, 26)), Some((51, 128)), Some((0, 0))],
        [Some((0, 255)), Some((102, 102)), Some((255, 0))],
    ];
    write_three_sample_two_variant_dosage_bgen(&bgen, 8, &calls);
    let requested_samples = vec!["sample_3".to_string(), "sample_1".to_string()];

    let dense = genoio_io::read_bgen_dosage_dense_windowed(
        &bgen,
        None,
        Some(&requested_samples),
        None,
        None,
        false,
    )
    .expect("bgen dosage sample filter should decode");

    assert_eq!(dense.n_samples, 2);
    assert_eq!(dense.n_variants, 2);
    assert_eq!(
        dense
            .samples
            .as_ref()
            .expect("sample metadata")
            .iter()
            .map(|sample| sample.iid.as_str())
            .collect::<Vec<_>>(),
        vec!["sample_1", "sample_3"]
    );
    assert_eq!(
        dense.values,
        vec![
            expected_dosage(8, 204, 26),
            expected_dosage(8, 0, 255),
            expected_dosage(8, 0, 0),
            expected_dosage(8, 255, 0),
        ]
    );
    assert_eq!(
        dense_missing_sample_major(&dense),
        vec![false, false, false, false]
    );
}

#[test]
fn bgen_dosage_dense_phased_sample_filter_uses_source_order() {
    let dir = unique_dir("bgen-phased-dosage-sample-filter");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [Some((255, 0)), Some((128, 64)), Some((0, 0))],
        [Some((0, 255)), None, Some((255, 255))],
    ];
    write_three_sample_two_variant_phased_dosage_bgen(&bgen, 8, &calls);
    let requested_samples = vec!["sample_3".to_string(), "sample_1".to_string()];

    let dense = genoio_io::read_bgen_dosage_dense_windowed(
        &bgen,
        None,
        Some(&requested_samples),
        None,
        None,
        false,
    )
    .expect("phased bgen dosage sample filter should decode");

    assert_eq!(dense.n_samples, 2);
    assert_eq!(dense.n_variants, 2);
    assert_eq!(
        dense
            .samples
            .as_ref()
            .expect("sample metadata")
            .iter()
            .map(|sample| sample.iid.as_str())
            .collect::<Vec<_>>(),
        vec!["sample_1", "sample_3"]
    );
    let expected = vec![
        expected_phased_a1_dosage(8, 255, 0),
        expected_phased_a1_dosage(8, 0, 255),
        expected_phased_a1_dosage(8, 0, 0),
        expected_phased_a1_dosage(8, 255, 255),
    ];
    for (observed, expected) in dense.values.iter().zip(expected) {
        assert!((observed - expected).abs() <= 2.0 / 255.0);
    }
    assert_eq!(
        dense_missing_sample_major(&dense),
        vec![false, false, false, false]
    );
}

#[test]
fn bgen_dosage_dense_window_reads_unfiltered_retained_variants() {
    let dir = unique_dir("bgen-dosage-unfiltered-window");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [Some((204, 26)), Some((51, 128))],
        [Some((0, 255)), Some((102, 102))],
    ];
    write_two_sample_two_variant_dosage_bgen(&bgen, 8, &calls);

    let dense = genoio_io::read_bgen_dosage_dense_windowed(
        &bgen,
        None,
        None,
        None,
        Some(VariantWindow { start: 1, len: 1 }),
        false,
    )
    .expect("bgen dosage retained window should decode");

    assert_eq!(dense.n_samples, 2);
    assert_eq!(dense.n_variants, 1);
    assert_eq!(variant_id(variants(&dense.variants), 0), "rs2");
    assert_eq!(
        dense.values,
        vec![expected_dosage(8, 0, 255), expected_dosage(8, 102, 102)]
    );
    assert_eq!(dense_missing_sample_major(&dense), vec![false, false]);
}

#[test]
fn bgen_dosage_dense_window_is_over_filtered_retained_variants() {
    let dir = unique_dir("bgen-dosage-filtered-window");
    let bgen = dir.join("tiny.bgen");
    let calls = [
        [Some((204, 26)), Some((51, 128))],
        [Some((0, 255)), Some((102, 102))],
        [Some((255, 0)), Some((0, 0))],
    ];
    write_two_sample_three_variant_dosage_bgen(&bgen, 8, &calls);
    let filter = chrom_filter("1");

    let dense = genoio_io::read_bgen_dosage_dense_windowed(
        &bgen,
        None,
        None,
        Some(&filter),
        Some(VariantWindow { start: 1, len: 1 }),
        false,
    )
    .expect("filtered bgen dosage retained window should decode");

    assert_eq!(dense.n_samples, 2);
    assert_eq!(dense.n_variants, 1);
    assert_eq!(variant_id(variants(&dense.variants), 0), "rs3");
    assert_eq!(
        dense.values,
        vec![expected_dosage(8, 255, 0), expected_dosage(8, 0, 0)]
    );
    assert_eq!(dense.diagnostics.candidate_variants, 3);
    assert_eq!(dense.diagnostics.dropped_metadata_variants, 1);
}

#[test]
fn bgen_dosage_dense_region_filter_uses_bgi_index_to_skip_out_of_region_payloads() {
    let dir = unique_dir("bgen-dosage-bgi-region");
    let bgen = dir.join("tiny.bgen");
    write_indexed_bgen_with_invalid_out_of_region_variant(&bgen);
    let filter = VariantFilter::from_json_value(json!({
        "op": "predicate",
        "name": "region",
        "params": {"value": "2:1-30"}
    }))
    .expect("region filter should parse");

    let dense =
        genoio_io::read_bgen_dosage_dense_windowed(&bgen, None, None, Some(&filter), None, false)
            .expect("indexed bgen region filter should not decode out-of-region payloads");

    assert_eq!(dense.n_samples, 2);
    assert_eq!(dense.n_variants, 1);
    assert_eq!(variant_id(variants(&dense.variants), 0), "rs2");
    assert_eq!(
        dense.values,
        vec![expected_dosage(8, 0, 255), expected_dosage(8, 102, 102)]
    );
    assert_eq!(dense.diagnostics.candidate_variants, 1);
    assert_eq!(dense.diagnostics.dropped_metadata_variants, 0);
}

#[test]
fn bgen_dosage_dense_indexed_region_preserves_source_variant_order() {
    let dir = unique_dir("bgen-dosage-bgi-source-order");
    let bgen = dir.join("tiny.bgen");
    write_indexed_bgen_with_unsorted_region_positions(&bgen);
    let filter = VariantFilter::from_json_value(json!({
        "op": "predicate",
        "name": "region",
        "params": {"value": "22:1-40"}
    }))
    .expect("region filter should parse");

    let dense =
        genoio_io::read_bgen_dosage_dense_windowed(&bgen, None, None, Some(&filter), None, false)
            .expect("indexed bgen region filter should decode");

    assert_eq!(
        variant_ids(variants(&dense.variants)),
        vec!["rs_late", "rs_early"]
    );
    assert_eq!(
        dense.values,
        vec![
            expected_dosage(8, 255, 0),
            expected_dosage(8, 0, 255),
            expected_dosage(8, 128, 64),
            expected_dosage(8, 102, 102),
        ]
    );
}

#[test]
fn bgen_dosage_dense_stops_after_satisfied_metadata_window() {
    let dir = unique_dir("bgen-dosage-stop-after-window");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2, 2, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("first variant identifying data should write");
        write_layout2_dosage_probability_block(writer, 8, &[Some((204, 26)), Some((51, 128))])
            .expect("first dosage probability block should write");
    });

    let dense = genoio_io::read_bgen_dosage_dense_windowed(
        &bgen,
        None,
        None,
        None,
        Some(VariantWindow { start: 0, len: 1 }),
        false,
    )
    .expect("bgen dosage reader should stop after a satisfied retained window");

    assert_eq!(dense.n_variants, 1);
    assert_eq!(variant_id(variants(&dense.variants), 0), "rs1");
    assert_eq!(dense.diagnostics.candidate_variants, 1);
}

#[test]
fn bgen_dosage_dense_skips_metadata_rejected_unsupported_probability_block() {
    let dir = unique_dir("bgen-dosage-skip-metadata-reject");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2, 2, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("first variant identifying data should write");
        write_layout2_probability_block(
            writer,
            ProbabilityBlockHeader {
                n_samples: 2,
                allele_count: 2,
                min_ploidy: 2,
                max_ploidy: 2,
                sample_ploidies: &[2, 2],
                phased: 1,
                bit_depth: 8,
            },
            &[],
        )
        .expect("unsupported probability block should write");
        write_layout2_variant_identifying_data(writer, "var2", "rs2", "2", 20, &["C", "T"])
            .expect("second variant identifying data should write");
        write_layout2_dosage_probability_block(writer, 8, &[Some((0, 255)), Some((102, 102))])
            .expect("second dosage probability block should write");
    });
    let filter = chrom_filter("2");

    let dense =
        genoio_io::read_bgen_dosage_dense_windowed(&bgen, None, None, Some(&filter), None, false)
            .expect("metadata-rejected unsupported probabilities should be skipped");

    assert_eq!(dense.n_variants, 1);
    assert_eq!(variant_id(variants(&dense.variants), 0), "rs2");
    assert_eq!(dense.values.len(), 2);
}

#[test]
fn bgen_dosage_dense_skips_metadata_rejected_compressed_probability_block_without_decompression() {
    let dir = unique_dir("bgen-dosage-skip-compressed-metadata-reject");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2 | FLAG_ZLIB_COMPRESSION, 2, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("first variant identifying data should write");
        write_zlib_probability_block_with_invalid_decompressed_len(writer)
            .expect("first compressed probability block should write");
        write_layout2_variant_identifying_data(writer, "var2", "rs2", "2", 20, &["C", "T"])
            .expect("second variant identifying data should write");
        write_valid_compressed_probability_block(writer, TestCompression::Zlib)
            .expect("second compressed probability block should write");
    });
    let filter = chrom_filter("2");

    let dense =
        genoio_io::read_bgen_dosage_dense_windowed(&bgen, None, None, Some(&filter), None, false)
            .expect("metadata-rejected compressed probabilities should be skipped raw");

    assert_eq!(dense.n_variants, 1);
    assert_eq!(variant_id(variants(&dense.variants), 0), "rs2");
    assert_eq!(dense.values.len(), 2);
}

#[test]
fn bgen_dosage_dense_skips_out_of_window_unsupported_probability_block() {
    let dir = unique_dir("bgen-dosage-skip-window");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2, 2, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("first variant identifying data should write");
        write_layout2_probability_block(
            writer,
            ProbabilityBlockHeader {
                n_samples: 2,
                allele_count: 2,
                min_ploidy: 2,
                max_ploidy: 2,
                sample_ploidies: &[2, 2],
                phased: 1,
                bit_depth: 8,
            },
            &[],
        )
        .expect("unsupported probability block should write");
        write_layout2_variant_identifying_data(writer, "var2", "rs2", "2", 20, &["C", "T"])
            .expect("second variant identifying data should write");
        write_layout2_dosage_probability_block(writer, 8, &[Some((0, 255)), Some((102, 102))])
            .expect("second dosage probability block should write");
    });

    let dense = genoio_io::read_bgen_dosage_dense_windowed(
        &bgen,
        None,
        None,
        None,
        Some(VariantWindow { start: 1, len: 1 }),
        false,
    )
    .expect("out-of-window unsupported probabilities should be skipped");

    assert_eq!(dense.n_variants, 1);
    assert_eq!(variant_id(variants(&dense.variants), 0), "rs2");
}

#[test]
fn bgen_dosage_dense_skips_out_of_window_compressed_probability_block_without_decompression() {
    let dir = unique_dir("bgen-dosage-skip-compressed-window");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2 | FLAG_ZLIB_COMPRESSION, 2, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("first variant identifying data should write");
        write_zlib_probability_block_with_invalid_decompressed_len(writer)
            .expect("first compressed probability block should write");
        write_layout2_variant_identifying_data(writer, "var2", "rs2", "2", 20, &["C", "T"])
            .expect("second variant identifying data should write");
        write_valid_compressed_probability_block(writer, TestCompression::Zlib)
            .expect("second compressed probability block should write");
    });

    let dense = genoio_io::read_bgen_dosage_dense_windowed(
        &bgen,
        None,
        None,
        None,
        Some(VariantWindow { start: 1, len: 1 }),
        false,
    )
    .expect("out-of-window compressed probabilities should be skipped raw");

    assert_eq!(dense.n_variants, 1);
    assert_eq!(variant_id(variants(&dense.variants), 0), "rs2");
}

#[test]
fn bgen_metadata_reads_header_with_free_data_before_flags() {
    let dir = unique_dir("bgen-header-free-data");
    let bgen = dir.join("tiny.bgen");
    let mut contents = Vec::new();

    write_bgen_header_with_free_data(
        &mut contents,
        2,
        1,
        FLAG_LAYOUT2,
        true,
        &[0xAA, 0xBB, 0xCC, 0xDD],
    )
    .expect("header should write");
    write_sample_identifier_block(&mut contents, &["sample_1", "sample_2"])
        .expect("sample block should write");
    let variant_offset = u32::try_from(contents.len() - 4).expect("variant offset should fit u32");
    contents[0..4].copy_from_slice(&variant_offset.to_le_bytes());
    write_layout2_variant_identifying_data(&mut contents, "var1", "rs1", "1", 10, &["A", "G"])
        .expect("variant identifying data should write");
    write_empty_layout2_probability_block(&mut contents, 2, 2)
        .expect("probability block should write");
    fs::write(&bgen, contents).expect("bgen fixture should be written");

    let metadata = genoio_io::read_bgen_metadata(&bgen, None)
        .expect("bgen metadata with header free data should parse");

    assert_eq!(
        metadata
            .samples
            .iter()
            .map(|sample| sample.iid.as_str())
            .collect::<Vec<_>>(),
        vec!["sample_1", "sample_2"]
    );
    assert_eq!(variant_id(&metadata.variants, 0), "rs1");
}

#[test]
fn bgen_metadata_reads_embedded_sample_ids_and_variant_rows() {
    let dir = unique_dir("bgen-metadata");
    let bgen = dir.join("tiny.bgen");
    write_two_sample_two_variant_bgen(&bgen);

    let metadata = genoio_io::read_bgen_metadata(&bgen, None).expect("bgen metadata should parse");

    assert_eq!(
        metadata
            .samples
            .iter()
            .map(|sample| sample.iid.as_str())
            .collect::<Vec<_>>(),
        vec!["sample_1", "sample_2"]
    );
    assert_eq!(
        (0..metadata.variants.len())
            .map(|index| {
                (
                    variant_chrom(&metadata.variants, index),
                    metadata.variants.positions[index],
                    variant_id(&metadata.variants, index),
                    variant_a0(&metadata.variants, index),
                    variant_a1(&metadata.variants, index),
                )
            })
            .collect::<Vec<_>>(),
        vec![("1", 10, "rs1", "A", "G"), ("2", 20, "rs2", "C", "T")]
    );
    assert!(metadata.capabilities.supports_geno);
    assert!(!metadata.capabilities.supports_haplo);
    assert!(!metadata.capabilities.phased);
}

#[test]
fn bgen_metadata_reads_companion_sample_ids_when_not_embedded() {
    let dir = unique_dir("bgen-companion-sample");
    let bgen = dir.join("tiny.bgen");
    let sample = dir.join("tiny.sample");
    write_two_sample_two_variant_bgen_without_sample_ids(&bgen);
    write_sample_file(&sample, &["sample_a sample_a 0", "sample_b sample_b 0"]);

    let metadata =
        genoio_io::read_bgen_metadata(&bgen, Some(&sample)).expect("metadata should parse");

    assert_eq!(
        metadata
            .samples
            .iter()
            .map(|sample| sample.iid.as_str())
            .collect::<Vec<_>>(),
        vec!["sample_a", "sample_b"]
    );
    assert_eq!(metadata.variants.len(), 2);
}

#[test]
fn bgen_metadata_rejects_companion_sample_count_mismatch() {
    let dir = unique_dir("bgen-companion-count-mismatch");
    let bgen = dir.join("tiny.bgen");
    let sample = dir.join("tiny.sample");
    write_two_sample_two_variant_bgen_without_sample_ids(&bgen);
    write_sample_file(&sample, &["sample_a sample_a 0"]);

    let error = genoio_io::read_bgen_metadata(&bgen, Some(&sample))
        .expect_err("sample count mismatch should fail");

    assert_genoio_error_contains(error, "sample count");
}

#[test]
fn bgen_metadata_rejects_duplicate_companion_sample_ids() {
    let dir = unique_dir("bgen-companion-duplicates");
    let bgen = dir.join("tiny.bgen");
    let sample = dir.join("tiny.sample");
    write_two_sample_two_variant_bgen_without_sample_ids(&bgen);
    write_sample_file(&sample, &["sample_a sample_a 0", "sample_a sample_a 0"]);

    let error = genoio_io::read_bgen_metadata(&bgen, Some(&sample))
        .expect_err("duplicate sample ids should fail");

    assert_genoio_error_contains(error, "duplicate sample identifier");
}

#[test]
fn bgen_metadata_rejects_missing_companion_path_when_sample_ids_not_embedded() {
    let dir = unique_dir("bgen-missing-companion");
    let bgen = dir.join("tiny.bgen");
    write_two_sample_two_variant_bgen_without_sample_ids(&bgen);

    let error =
        genoio_io::read_bgen_metadata(&bgen, None).expect_err("missing sample IDs should fail");

    assert_genoio_error_contains(error, "companion sample path");
}

#[test]
fn bgen_metadata_rejects_wrong_magic_bytes() {
    let dir = unique_dir("bgen-wrong-magic");
    let bgen = dir.join("tiny.bgen");
    let mut contents = Vec::new();
    contents.extend_from_slice(&20_u32.to_le_bytes());
    contents.extend_from_slice(&20_u32.to_le_bytes());
    contents.extend_from_slice(&0_u32.to_le_bytes());
    contents.extend_from_slice(&0_u32.to_le_bytes());
    contents.extend_from_slice(b"nope");
    contents.extend_from_slice(&FLAG_LAYOUT2.to_le_bytes());
    fs::write(&bgen, contents).expect("bgen fixture should be written");

    let error = genoio_io::read_bgen_metadata(&bgen, None).expect_err("wrong magic should fail");

    assert_genoio_error_contains(error, "magic");
}

#[test]
fn bgen_metadata_rejects_header_length_greater_than_offset() {
    let dir = unique_dir("bgen-header-length-greater-than-offset");
    let bgen = dir.join("tiny.bgen");
    let mut contents = Vec::new();
    contents.extend_from_slice(&20_u32.to_le_bytes());
    contents.extend_from_slice(&24_u32.to_le_bytes());
    contents.extend_from_slice(&0_u32.to_le_bytes());
    contents.extend_from_slice(&0_u32.to_le_bytes());
    contents.extend_from_slice(b"bgen");
    contents.extend_from_slice(b"free");
    contents.extend_from_slice(&FLAG_LAYOUT2.to_le_bytes());
    fs::write(&bgen, contents).expect("bgen fixture should be written");

    let error = genoio_io::read_bgen_metadata(&bgen, None)
        .expect_err("header length greater than offset should fail");

    assert_genoio_error_contains(error, "header length exceeds variant data offset");
}

#[test]
fn bgen_metadata_rejects_truncated_sample_identifier_block() {
    let dir = unique_dir("bgen-truncated-sample-identifier-block");
    let bgen = dir.join("tiny.bgen");
    let mut contents = Vec::new();
    write_bgen_header(&mut contents, 2, 0, FLAG_LAYOUT2, true).expect("header should write");
    contents.extend_from_slice(&12_u32.to_le_bytes());
    contents.extend_from_slice(&2_u32.to_le_bytes());
    contents.extend_from_slice(&4_u16.to_le_bytes());
    fs::write(&bgen, contents).expect("bgen fixture should be written");

    let error = genoio_io::read_bgen_metadata(&bgen, None)
        .expect_err("truncated sample identifier block should fail");

    assert_genoio_error_contains(error, "failed to fill whole buffer");
}

#[test]
fn bgen_metadata_rejects_sample_identifier_block_declared_shorter_than_content() {
    let dir = unique_dir("bgen-short-sample-identifier-block-length");
    let bgen = dir.join("tiny.bgen");
    let mut contents = Vec::new();
    write_bgen_header(&mut contents, 2, 0, FLAG_LAYOUT2, true).expect("header should write");
    let mut sample_block = sample_identifier_block_bytes(&["sample_1", "sample_2"]);
    let declared_len =
        u32::try_from(sample_block.len() - 1).expect("short sample block length should fit u32");
    sample_block[0..4].copy_from_slice(&declared_len.to_le_bytes());
    contents.extend_from_slice(&sample_block);
    fs::write(&bgen, contents).expect("bgen fixture should be written");

    let error = genoio_io::read_bgen_metadata(&bgen, None)
        .expect_err("short declared sample block length should fail");

    assert_genoio_error_contains(error, "failed to fill whole buffer");
}

#[test]
fn bgen_metadata_rejects_sample_identifier_block_declared_longer_than_content() {
    let dir = unique_dir("bgen-long-sample-identifier-block-length");
    let bgen = dir.join("tiny.bgen");
    let mut contents = Vec::new();
    write_bgen_header(&mut contents, 2, 1, FLAG_LAYOUT2, true).expect("header should write");
    let mut sample_block = sample_identifier_block_bytes(&["sample_1", "sample_2"]);
    let declared_len =
        u32::try_from(sample_block.len() + 1).expect("long sample block length should fit u32");
    sample_block[0..4].copy_from_slice(&declared_len.to_le_bytes());
    contents.extend_from_slice(&sample_block);
    let variant_offset = u32::try_from(contents.len() - 4).expect("variant offset should fit u32");
    contents[0..4].copy_from_slice(&variant_offset.to_le_bytes());
    write_layout2_variant_identifying_data(&mut contents, "var1", "rs1", "1", 10, &["A", "G"])
        .expect("variant identifying data should write");
    write_empty_layout2_probability_block(&mut contents, 2, 2)
        .expect("probability block should write");
    fs::write(&bgen, contents).expect("bgen fixture should be written");

    let error = genoio_io::read_bgen_metadata(&bgen, None)
        .expect_err("long declared sample block length should fail");

    assert_genoio_error_contains(error, "sample identifiers block length");
}

#[test]
fn bgen_metadata_rejects_truncated_variant_identifying_data() {
    let dir = unique_dir("bgen-truncated-variant-identifying-data");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2, 1, |writer| {
        writer
            .write_all(&4_u16.to_le_bytes())
            .expect("variant id length should write");
        writer
            .write_all(b"rs")
            .expect("partial variant id should write");
    });

    let error = genoio_io::read_bgen_metadata(&bgen, None)
        .expect_err("truncated variant identifying data should fail");

    assert_genoio_error_contains(error, "failed to fill whole buffer");
}

#[test]
fn bgen_metadata_uses_variant_id_when_rsid_is_empty() {
    let dir = unique_dir("bgen-empty-rsid");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2, 1, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "", "1", 10, &["A", "G"])
            .expect("variant identifying data should write");
        write_empty_layout2_probability_block(writer, 2, 2)
            .expect("probability block should write");
    });

    let metadata = genoio_io::read_bgen_metadata(&bgen, None).expect("metadata should parse");

    assert_eq!(variant_id(&metadata.variants, 0), "var1");
}

#[test]
fn bgen_metadata_skips_compressed_probability_blocks_before_next_variant() {
    let dir = unique_dir("bgen-compressed-skip");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2 | FLAG_ZLIB_COMPRESSION, 2, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("first variant identifying data should write");
        write_valid_compressed_probability_block(writer, TestCompression::Zlib)
            .expect("first compressed probability block should write");
        write_layout2_variant_identifying_data(writer, "var2", "rs2", "2", 20, &["C", "T"])
            .expect("second variant identifying data should write");
        write_valid_compressed_probability_block(writer, TestCompression::Zlib)
            .expect("second compressed probability block should write");
    });

    let metadata =
        genoio_io::read_bgen_metadata(&bgen, None).expect("compressed metadata should parse");

    assert_eq!(variant_ids(&metadata.variants), vec!["rs1", "rs2"]);
}

#[test]
fn bgen_metadata_rejects_multiallelic_variants() {
    let dir = unique_dir("bgen-multiallelic");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2, 1, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "C", "G"])
            .expect("variant identifying data should write");
        write_empty_layout2_probability_block(writer, 2, 3)
            .expect("probability block should write");
    });

    let error =
        genoio_io::read_bgen_metadata(&bgen, None).expect_err("multiallelic BGEN should fail");

    assert_genoio_error_contains(error, "multiallelic");
}

#[test]
fn bgen_metadata_skips_invalid_phase_value_probability_blocks() {
    let dir = unique_dir("bgen-invalid-phase-probability-block");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2, 1, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("variant identifying data should write");
        write_layout2_probability_block_header(
            writer,
            ProbabilityBlockHeader {
                n_samples: 2,
                allele_count: 2,
                min_ploidy: 2,
                max_ploidy: 2,
                sample_ploidies: &[2, 2],
                phased: 2,
                bit_depth: 8,
            },
        )
        .expect("invalid-phase probability block should write");
    });

    let metadata = genoio_io::read_bgen_metadata(&bgen, None)
        .expect("metadata-only reads should skip probability payload bytes");

    assert_eq!(variant_ids(&metadata.variants), vec!["rs1"]);
}

#[test]
fn bgen_dosage_dense_rejects_retained_invalid_phase_value_probability_blocks() {
    let dir = unique_dir("bgen-dense-invalid-phase-probability-block");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2, 1, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("variant identifying data should write");
        write_layout2_probability_block_header(
            writer,
            ProbabilityBlockHeader {
                n_samples: 2,
                allele_count: 2,
                min_ploidy: 2,
                max_ploidy: 2,
                sample_ploidies: &[2, 2],
                phased: 2,
                bit_depth: 8,
            },
        )
        .expect("invalid-phase probability block should write");
    });

    let error = genoio_io::read_bgen_dosage_dense_windowed(&bgen, None, None, None, None, false)
        .expect_err("retained invalid-phase BGEN should fail");

    assert_genoio_error_contains(error, "phased probability value");
}

#[test]
fn bgen_metadata_skips_variable_ploidy_layout2_probability_blocks() {
    let dir = unique_dir("bgen-variable-ploidy-probability-block");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2, 1, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("variant identifying data should write");
        write_layout2_probability_block_header(
            writer,
            ProbabilityBlockHeader {
                n_samples: 2,
                allele_count: 2,
                min_ploidy: 1,
                max_ploidy: 2,
                sample_ploidies: &[1, 2],
                phased: 0,
                bit_depth: 8,
            },
        )
        .expect("variable-ploidy probability block should write");
    });

    let metadata = genoio_io::read_bgen_metadata(&bgen, None)
        .expect("metadata-only reads should skip probability payload bytes");

    assert_eq!(variant_ids(&metadata.variants), vec!["rs1"]);
}

#[test]
fn bgen_metadata_skips_non_diploid_sample_ploidy_bytes() {
    let dir = unique_dir("bgen-non-diploid-sample-ploidy");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2, 1, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("variant identifying data should write");
        write_layout2_probability_block_header(
            writer,
            ProbabilityBlockHeader {
                n_samples: 2,
                allele_count: 2,
                min_ploidy: 2,
                max_ploidy: 2,
                sample_ploidies: &[2, 1],
                phased: 0,
                bit_depth: 8,
            },
        )
        .expect("non-diploid probability block should write");
    });

    let metadata = genoio_io::read_bgen_metadata(&bgen, None)
        .expect("metadata-only reads should skip probability payload bytes");

    assert_eq!(variant_ids(&metadata.variants), vec!["rs1"]);
}

#[test]
fn bgen_metadata_allows_missing_diploid_sample_ploidy_bytes() {
    let dir = unique_dir("bgen-missing-diploid-sample-ploidy");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2, 1, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("variant identifying data should write");
        write_layout2_dosage_probability_block(writer, 8, &[Some((0, 0)), None])
            .expect("missing probability block should write");
    });

    let metadata = genoio_io::read_bgen_metadata(&bgen, None).expect("missing calls should parse");

    assert_eq!(metadata.variants.len(), 1);
}

#[test]
fn bgen_metadata_skips_zero_bit_depth_probability_blocks() {
    let dir = unique_dir("bgen-zero-bit-depth-probability-block");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2, 1, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("variant identifying data should write");
        write_layout2_probability_block_header(
            writer,
            ProbabilityBlockHeader {
                n_samples: 2,
                allele_count: 2,
                min_ploidy: 2,
                max_ploidy: 2,
                sample_ploidies: &[2, 2],
                phased: 0,
                bit_depth: 0,
            },
        )
        .expect("zero-bit-depth probability block should write");
    });

    let metadata = genoio_io::read_bgen_metadata(&bgen, None)
        .expect("metadata-only reads should skip probability payload bytes");

    assert_eq!(variant_ids(&metadata.variants), vec!["rs1"]);
}

#[test]
fn bgen_metadata_skips_too_large_bit_depth_probability_blocks() {
    let dir = unique_dir("bgen-too-large-bit-depth-probability-block");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2, 1, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("variant identifying data should write");
        write_layout2_probability_block_header(
            writer,
            ProbabilityBlockHeader {
                n_samples: 2,
                allele_count: 2,
                min_ploidy: 2,
                max_ploidy: 2,
                sample_ploidies: &[2, 2],
                phased: 0,
                bit_depth: 33,
            },
        )
        .expect("too-large-bit-depth probability block should write");
    });

    let metadata = genoio_io::read_bgen_metadata(&bgen, None)
        .expect("metadata-only reads should skip probability payload bytes");

    assert_eq!(variant_ids(&metadata.variants), vec!["rs1"]);
}

#[test]
fn bgen_metadata_skips_truncated_packed_probability_bytes() {
    let dir = unique_dir("bgen-truncated-packed-probabilities");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2, 1, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("variant identifying data should write");
        write_layout2_probability_block_header(
            writer,
            ProbabilityBlockHeader {
                n_samples: 2,
                allele_count: 2,
                min_ploidy: 2,
                max_ploidy: 2,
                sample_ploidies: &[2, 2],
                phased: 0,
                bit_depth: 8,
            },
        )
        .expect("truncated probability block should write");
    });

    let metadata = genoio_io::read_bgen_metadata(&bgen, None)
        .expect("metadata-only reads should skip probability payload bytes");

    assert_eq!(variant_ids(&metadata.variants), vec!["rs1"]);
}

#[test]
fn bgen_metadata_skips_zlib_decompressed_length_mismatch() {
    let dir = unique_dir("bgen-zlib-decompressed-length-mismatch");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2 | FLAG_ZLIB_COMPRESSION, 1, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("variant identifying data should write");
        write_zlib_probability_block_with_invalid_decompressed_len(writer)
            .expect("compressed probability block should write");
    });

    let metadata = genoio_io::read_bgen_metadata(&bgen, None)
        .expect("metadata-only reads should skip compressed probability payload bytes raw");

    assert_eq!(variant_ids(&metadata.variants), vec!["rs1"]);
}

#[test]
fn bgen_metadata_skips_probability_block_sample_count_mismatch() {
    let dir = unique_dir("bgen-probability-sample-count-mismatch");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2, 1, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("variant identifying data should write");
        write_layout2_probability_block(
            writer,
            ProbabilityBlockHeader {
                n_samples: 1,
                allele_count: 2,
                min_ploidy: 2,
                max_ploidy: 2,
                sample_ploidies: &[2],
                phased: 0,
                bit_depth: 8,
            },
            &[0, 0],
        )
        .expect("sample-count-mismatched probability block should write");
    });

    let metadata = genoio_io::read_bgen_metadata(&bgen, None)
        .expect("metadata-only reads should skip probability payload bytes");

    assert_eq!(variant_ids(&metadata.variants), vec!["rs1"]);
}

#[test]
fn bgen_metadata_skips_zlib_compressed_invalid_phase_value_probability_blocks() {
    let dir = unique_dir("bgen-zlib-invalid-phase-probability-block");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2 | FLAG_ZLIB_COMPRESSION, 1, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("variant identifying data should write");
        write_compressed_layout2_probability_block(
            writer,
            TestCompression::Zlib,
            ProbabilityBlockHeader {
                n_samples: 2,
                allele_count: 2,
                min_ploidy: 2,
                max_ploidy: 2,
                sample_ploidies: &[2, 2],
                phased: 2,
                bit_depth: 8,
            },
            &[],
        )
        .expect("compressed invalid-phase probability block should write");
    });

    let metadata = genoio_io::read_bgen_metadata(&bgen, None)
        .expect("metadata-only reads should skip compressed probability payload bytes raw");

    assert_eq!(variant_ids(&metadata.variants), vec!["rs1"]);
}

#[test]
fn bgen_metadata_skips_zlib_compressed_variable_ploidy_probability_blocks() {
    let dir = unique_dir("bgen-zlib-variable-ploidy-probability-block");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2 | FLAG_ZLIB_COMPRESSION, 1, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("variant identifying data should write");
        write_compressed_layout2_probability_block(
            writer,
            TestCompression::Zlib,
            ProbabilityBlockHeader {
                n_samples: 2,
                allele_count: 2,
                min_ploidy: 1,
                max_ploidy: 2,
                sample_ploidies: &[1, 2],
                phased: 0,
                bit_depth: 8,
            },
            &[],
        )
        .expect("compressed variable-ploidy probability block should write");
    });

    let metadata = genoio_io::read_bgen_metadata(&bgen, None)
        .expect("metadata-only reads should skip compressed probability payload bytes raw");

    assert_eq!(variant_ids(&metadata.variants), vec!["rs1"]);
}

#[test]
fn bgen_metadata_skips_zlib_compressed_non_diploid_sample_ploidy_bytes() {
    let dir = unique_dir("bgen-zlib-non-diploid-sample-ploidy");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2 | FLAG_ZLIB_COMPRESSION, 1, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("variant identifying data should write");
        write_compressed_layout2_probability_block(
            writer,
            TestCompression::Zlib,
            ProbabilityBlockHeader {
                n_samples: 2,
                allele_count: 2,
                min_ploidy: 2,
                max_ploidy: 2,
                sample_ploidies: &[2, 1],
                phased: 0,
                bit_depth: 8,
            },
            &[],
        )
        .expect("compressed non-diploid probability block should write");
    });

    let metadata = genoio_io::read_bgen_metadata(&bgen, None)
        .expect("metadata-only reads should skip compressed probability payload bytes raw");

    assert_eq!(variant_ids(&metadata.variants), vec!["rs1"]);
}

#[test]
fn bgen_metadata_skips_zstd_compressed_invalid_phase_value_probability_blocks() {
    let dir = unique_dir("bgen-zstd-invalid-phase-probability-block");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2 | FLAG_ZSTD_COMPRESSION, 1, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("variant identifying data should write");
        write_compressed_layout2_probability_block(
            writer,
            TestCompression::Zstd,
            ProbabilityBlockHeader {
                n_samples: 2,
                allele_count: 2,
                min_ploidy: 2,
                max_ploidy: 2,
                sample_ploidies: &[2, 2],
                phased: 2,
                bit_depth: 8,
            },
            &[],
        )
        .expect("compressed invalid-phase probability block should write");
    });

    let metadata = genoio_io::read_bgen_metadata(&bgen, None)
        .expect("metadata-only reads should skip compressed probability payload bytes raw");

    assert_eq!(variant_ids(&metadata.variants), vec!["rs1"]);
}

#[test]
fn bgen_metadata_skips_zstd_compressed_variable_ploidy_probability_blocks() {
    let dir = unique_dir("bgen-zstd-variable-ploidy-probability-block");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2 | FLAG_ZSTD_COMPRESSION, 1, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("variant identifying data should write");
        write_compressed_layout2_probability_block(
            writer,
            TestCompression::Zstd,
            ProbabilityBlockHeader {
                n_samples: 2,
                allele_count: 2,
                min_ploidy: 1,
                max_ploidy: 2,
                sample_ploidies: &[1, 2],
                phased: 0,
                bit_depth: 8,
            },
            &[],
        )
        .expect("compressed variable-ploidy probability block should write");
    });

    let metadata = genoio_io::read_bgen_metadata(&bgen, None)
        .expect("metadata-only reads should skip compressed probability payload bytes raw");

    assert_eq!(variant_ids(&metadata.variants), vec!["rs1"]);
}

#[test]
fn bgen_metadata_rejects_truncated_compressed_probability_payload_bytes() {
    let dir = unique_dir("bgen-short-compressed-block");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2 | FLAG_ZLIB_COMPRESSION, 1, |writer| {
        write_layout2_variant_identifying_data(writer, "var1", "rs1", "1", 10, &["A", "G"])
            .expect("variant identifying data should write");
        writer
            .write_all(&3_u32.to_le_bytes())
            .expect("short C should write");
    });

    let error = genoio_io::read_bgen_metadata(&bgen, None)
        .expect_err("declared compressed payload bytes should be present");

    assert_genoio_error_contains(error, "failed to read source");
}

#[test]
fn bgen_metadata_rejects_unsupported_compression_flag() {
    let dir = unique_dir("bgen-reserved-compression");
    let bgen = dir.join("tiny.bgen");
    write_bgen_fixture(&bgen, FLAG_LAYOUT2 | FLAG_RESERVED_COMPRESSION, 0, |_| {});

    let error =
        genoio_io::read_bgen_metadata(&bgen, None).expect_err("reserved compression should fail");

    assert_genoio_error_contains(error, "compression");
}

#[test]
fn pbr_rust_plink1_002_bgen_and_plink1_block_readers_advance_and_drop_independently() {
    let dir = unique_dir("pbr-mixed-bgen-plink1-readers");
    let bgen = dir.join("mixed.bgen");
    let calls = [
        [Some((204, 26)), Some((51, 128))],
        [Some((0, 255)), None],
        [Some((128, 64)), Some((64, 64))],
    ];
    write_two_sample_three_variant_dosage_bgen(&bgen, 8, &calls);
    let (bed, bim, fam) = write_mixed_reader_plink_fixture(&dir);
    let mut bgen_reader = BlockReader::open(
        BlockSource::Bgen { bgen, sample: None },
        bgen_block_options(None, None, MatrixKind::Genotype, true),
        1,
    )
    .expect("persistent bgen reader should open");
    let mut plink1_reader = BlockReader::open(
        BlockSource::Plink1 { bed, bim, fam },
        plink1_mixed_reader_options(),
        1,
    )
    .expect("persistent plink1 reader should open");

    let next_bgen_id = |reader: &mut BlockReader| {
        let output = reader
            .next_block()
            .expect("independent reader should advance")
            .expect("independent reader should yield a block");
        let BlockOutput::Dense(matrix) = output else {
            panic!("mixed bgen reader should yield dense blocks");
        };
        variant_ids(variants(&matrix.variants))[0].to_owned()
    };
    let next_plink1_id = |reader: &mut BlockReader| {
        let output = reader
            .next_block()
            .expect("independent reader should advance")
            .expect("independent reader should yield a block");
        let BlockOutput::Sparse(matrix) = output else {
            panic!("mixed plink1 reader should yield sparse blocks");
        };
        variant_ids(variants(&matrix.variants))[0].to_owned()
    };

    assert_eq!(next_bgen_id(&mut bgen_reader), "rs1");
    assert_eq!(next_plink1_id(&mut plink1_reader), "prs1");
    assert_eq!(next_bgen_id(&mut bgen_reader), "rs2");
    drop(bgen_reader);
    assert_eq!(next_plink1_id(&mut plink1_reader), "prs2");
    assert_eq!(next_plink1_id(&mut plink1_reader), "prs3");
    assert!(plink1_reader
        .next_block()
        .expect("plink1 reader should reach EOF independently")
        .is_none());
}
