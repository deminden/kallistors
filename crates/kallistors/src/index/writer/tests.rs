use std::collections::HashSet;
use std::io::Cursor;

use super::*;
use crate::index::bifrost::BooPhf;

#[test]
fn compressed_sequence_append_preserves_native_bits_and_tail() {
    for len in 0..128 {
        let sequence = b"ACGTNacgu-"
            .iter()
            .copied()
            .cycle()
            .take(len)
            .collect::<Vec<_>>();
        let mut expected = vec![0u8; len.div_ceil(4)];
        for (i, &base) in sequence.iter().enumerate() {
            let code = match base {
                b'A' => 0u8,
                b'C' => 1,
                b'G' => 2,
                _ => 3,
            };
            expected[i / 4] |= code << (2 * (i % 4));
        }
        let mut actual = vec![0x12, 0x34];
        let range = append_compressed_sequence(&mut actual, &sequence);
        assert_eq!(&actual[..2], &[0x12, 0x34]);
        assert_eq!(&actual[range], expected);
    }
}

/// The bytes that the reference implementation writes.
fn croaring(values: &[u32], range: Option<u32>, optimize: bool, portable: bool) -> Vec<u8> {
    use croaring_sys::*;
    // SAFETY: the bitmap is live until it is freed, `values` holds `len` values
    // and `out` has the size that the library asked for.
    unsafe {
        let bitmap = roaring_bitmap_create();
        assert!(!bitmap.is_null());
        roaring_bitmap_add_many(bitmap, values.len(), values.as_ptr());
        if let Some(end) = range {
            roaring_bitmap_add_range(bitmap, 0, u64::from(end));
        }
        if optimize {
            roaring_bitmap_run_optimize(bitmap);
        }
        let mut out;
        if portable {
            out = vec![0; roaring_bitmap_portable_size_in_bytes(bitmap)];
            roaring_bitmap_portable_serialize(bitmap, out.as_mut_ptr().cast());
        } else {
            out = vec![0; roaring_bitmap_size_in_bytes(bitmap)];
            roaring_bitmap_serialize(bitmap, out.as_mut_ptr().cast());
        }
        roaring_bitmap_free(bitmap);
        out
    }
}

#[test]
fn ranges_match_croaring() {
    for end in [
        0,
        1,
        2,
        3,
        4096,
        4097,
        65535,
        65536,
        65537,
        1 << 20,
        3_000_001,
    ] {
        let values: Vec<u32> = (0..end).collect();
        let encoded = bitmap::encode(&values, Runs::NotLarger, true);
        assert_eq!(encoded, croaring(&[], Some(end), true, true), "{end}");
        assert_eq!(
            bitmap::deserialize_compatible_to_vec(&encoded).unwrap(),
            values
        );
    }
}

#[test]
fn bitmap_records_match_croaring() {
    let mut cases = vec![
        vec![],
        vec![0],
        vec![u32::MAX],
        vec![0, u32::MAX],
        vec![1, 1],
        vec![2, 1],
        vec![1, 2, 3],
        (0..6).collect(),
        (0..7).collect(),
        vec![0, 65536, 131072, 196608, 262144, 327680],
    ];
    for len in [3, 4, 5, 6, 7, 8, 16, 31, 255, 1024, 4096, 4097] {
        cases.push((0..len).map(|i| 65536 + 2 * i as u32).collect());
        cases.push((0..len).map(|i| i as u32).collect());
        cases.push((0..len).map(|i| (i as u32) << 16).collect());
    }
    cases.push(vec![65534, 65535, 65536]);
    cases.push(vec![65533, 65535, 65537, u32::MAX]);
    cases.push(vec![u32::MAX - 4, u32::MAX - 2, u32::MAX]);
    for size in [3, 4, 5, 6, 7, 8, 31, 4096, 4097, 65536] {
        cases.push((0..size).collect());
        cases.push((0..size).map(|i| i + i / 3).collect());
        cases.push((0..size.min(32000)).map(|i| 65536 + i + i / 7).collect());
    }
    // Runs, gaps and duplicates of random lengths over several containers.
    let mut state = 1u64;
    let mut random = |limit: u32| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) as u32 % limit
    };
    for case in 0..400 {
        let (gap, run) = (1 + random(1 << (case % 14)), 1 + random(1 << (case % 9)));
        let mut values = Vec::new();
        let mut at = random(200_000);
        for _ in 0..1 + random(3000) {
            at += random(gap);
            let length = 1 + random(run);
            values.extend(at..at + length);
            at += length;
        }
        if case % 5 == 0 {
            values.reverse();
        }
        cases.push(values);
    }
    for values in cases {
        for (optimize, runs) in [(false, Runs::Never), (true, Runs::Smaller)] {
            let mut unique = values.clone();
            unique.sort_unstable();
            unique.dedup();
            for portable in [false, true] {
                let encoded = bitmap::encode(&values, runs, portable);
                let decoded = if portable {
                    bitmap::deserialize_compatible_to_vec(&encoded)
                } else {
                    bitmap::deserialize_native_to_vec(&encoded)
                };
                assert!(decoded.unwrap() == unique, "{optimize} {portable}");
                // No prefix may be read past its end.
                for len in (0..encoded.len()).step_by(encoded.len() / 50 + 1) {
                    let _ = bitmap::deserialize_compatible_to_vec(&encoded[..len]);
                    assert!(
                        portable || bitmap::deserialize_native_to_vec(&encoded[..len]).is_none()
                    );
                }
                assert_eq!(
                    encoded,
                    croaring(&values, None, optimize, portable),
                    "values={values:?}, optimize={optimize}, portable={portable}"
                );
            }
            let mut actual = Vec::new();
            if optimize {
                write_prefixed_bitmap::<true>(&mut actual, &values).unwrap();
            } else {
                write_prefixed_bitmap::<false>(&mut actual, &values).unwrap();
            }
            let native = bitmap::encode(&values, runs, false);
            let mut expected = (native.len() as u64).to_le_bytes().to_vec();
            expected.extend(native);
            assert_eq!(actual, expected, "values={values:?}, optimize={optimize}");
        }
    }
}

#[test]
fn boo_mphf_roundtrips_all_keys_without_all_final_hash() {
    let keys = (0..2000u64)
        .map(|i| u64::from_be_bytes(i.wrapping_mul(0x9e37_79b9_7f4a_7c15).to_le_bytes()))
        .collect::<Vec<_>>();

    let mut buf = Vec::new();
    write_boo_mphf(&mut buf, &keys, 1).expect("write mphf");
    let mut parallel = Vec::new();
    write_boo_mphf(&mut parallel, &keys, 8).expect("parallel mphf");
    assert_eq!(parallel, buf);
    for threads in [1, 8] {
        let mut implicit = Vec::new();
        write_boo_mphf_ids_first::<u32, u32>(&mut implicit, &keys, threads, true).unwrap();
        assert_eq!(implicit, buf);
        let mut wide = Vec::new();
        write_boo_mphf_ids::<usize, u64>(&mut wide, &keys, threads).expect("wide survivor IDs");
        assert_eq!(wide, buf);
        let mut wide_buckets = Vec::new();
        write_boo_mphf_ids::<u32, u64>(&mut wide_buckets, &keys, threads).unwrap();
        assert_eq!(wide_buckets, buf);
    }
    assert_eq!(
        <u32 as MphfBucket>::from_bucket(u32::MAX as u64).bucket(),
        u32::MAX as u64
    );
    assert_eq!(
        <u64 as MphfBucket>::from_bucket(u64::MAX).bucket(),
        u64::MAX
    );
    assert_eq!(
        <u32 as MphfIndex>::from_index(u32::MAX as usize).index(),
        u32::MAX as usize
    );
    assert_eq!(
        <usize as MphfIndex>::from_index(usize::MAX).index(),
        usize::MAX
    );

    let mphf = BooPhf::load(&mut Cursor::new(buf)).expect("load mphf");
    assert_eq!(mphf.size(), keys.len() as u64);
    assert!(mphf.final_hash_entries().len() < keys.len());

    let mut ranks = HashSet::new();
    for key in &keys {
        let rank = mphf.lookup(&key.to_be_bytes()).expect("lookup key");
        assert!(rank < keys.len() as u64);
        assert!(ranks.insert(rank), "duplicate rank {rank}");
    }
    assert_eq!(ranks.len(), keys.len());
}
