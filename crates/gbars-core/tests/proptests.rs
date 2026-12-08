use gbars_core::codec::dna::{
    decode_residues, deserialize_encoded_dna, encode_residues, serialize_encoded_dna,
};
use gbars_core::container::reader::Archive;
use gbars_core::container::writer::{CompressOptions, compress_files};
use gbars_core::format::location::{Fuzzy, Location};
use proptest::prelude::*;

fn arb_simple_location() -> impl Strategy<Value = Location> {
    prop_oneof![
        (
            1u64..100_000,
            prop_oneof![
                Just(None),
                Just(Some(Fuzzy::Before)),
                Just(Some(Fuzzy::After))
            ]
        )
            .prop_map(|(pos, fuzzy)| Location::Single { pos, fuzzy }),
        (1u64..50_000, 1u64..50_000, any::<bool>(), any::<bool>()).prop_map(|(a, len, sf, ef)| {
            Location::Range {
                start: a,
                end: a + len,
                start_fuzzy: sf,
                end_fuzzy: ef,
            }
        }),
        (1u64..50_000).prop_map(|a| Location::Between {
            left: a,
            right: a + 1,
        }),
        (1u64..50_000, 1u64..100).prop_map(|(a, len)| Location::OneOf {
            start: a,
            end: a + len,
        }),
    ]
}

fn arb_location() -> impl Strategy<Value = Location> {
    arb_simple_location().prop_recursive(3, 12, 4, |inner| {
        prop_oneof![
            inner
                .clone()
                .prop_map(|l| Location::Complement(Box::new(l))),
            prop::collection::vec(inner.clone(), 1..=4).prop_map(Location::Join),
            prop::collection::vec(inner.clone(), 1..=4).prop_map(Location::Order),
            ("[A-Z]{2}[0-9]{6}\\.[1-9]", inner).prop_map(|(acc, l)| Location::Remote {
                accession: acc,
                location: Box::new(l),
            }),
        ]
    })
}

proptest! {
    #[test]
    fn prop_location_roundtrip(loc in arb_location()) {
        let s = loc.to_string();
        let parsed = Location::parse(&s).unwrap();
        prop_assert_eq!(parsed, loc);
    }

    #[test]
    fn prop_dna_codec_roundtrip(
        residues in prop::collection::vec(
            prop_oneof![
                Just(b'a'), Just(b'c'), Just(b'g'), Just(b't'),
                Just(b'A'), Just(b'C'), Just(b'G'), Just(b'T'),
                Just(b'n'), Just(b'N'), Just(b'r'), Just(b'y'),
                Just(b'k'), Just(b'm'), Just(b's'), Just(b'w'),
            ],
            0..4000
        )
    ) {
        let enc = encode_residues(&residues);
        let mut packed = Vec::new();
        let mut side = Vec::new();
        serialize_encoded_dna(&enc, &mut packed, &mut side);
        let mut pp = 0;
        let mut sp = 0;
        let dec1 = decode_residues(&enc).unwrap();
        let dec2 = deserialize_encoded_dna(&packed, &mut pp, &side, &mut sp).unwrap();
        prop_assert_eq!(&dec1, &residues);
        prop_assert_eq!(&dec2, &residues);
    }

    #[test]
    fn prop_arbitrary_bytes_lossless(data in prop::collection::vec(any::<u8>(), 0..4096)) {
        let (gbp, _) = compress_files(
            &[("fuzz.gb".to_string(), data.clone())],
            &CompressOptions { level: 3, index_qualifiers: vec![] },
        ).unwrap();
        let arch = Archive::from_bytes(gbp).unwrap();
        let out = arch.decompress_file(0).unwrap();
        prop_assert_eq!(out, data);
    }

    #[test]
    fn prop_synthetic_genbank_with_tricky_qualifiers_lossless(
        note in "[A-Za-z0-9 \"/;:.,_-]{0,160}",
        seq in prop::collection::vec(prop_oneof![Just(b'a'), Just(b'c'), Just(b'g'), Just(b't'), Just(b'n')], 10..300),
    ) {
        let escaped = note.replace('"', "\"\"");
        let seq_str: String = seq.iter().map(|&b| b as char).collect();
        let mut gb = format!(
            "LOCUS       SYNTH01              {:>8} bp    DNA     linear   SYN 01-JAN-2026\n\
             DEFINITION  Synthetic property test.\n\
             ACCESSION   SYNTH01\n\
             VERSION     SYNTH01.1\n\
             FEATURES             Location/Qualifiers\n\
             \x20    source          1..{}\n\
             \x20                    /organism=\"Synthetic\"\n\
             \x20                    /mol_type=\"genomic DNA\"\n\
             \x20                    /note=\"{}\"\n\
             ORIGIN      \n",
            seq.len(),
            seq.len(),
            escaped,
        );
        for (i, chunk) in seq_str.as_bytes().chunks(60).enumerate() {
            gb.push_str(&format!("{:>9}", i * 60 + 1));
            for grp in chunk.chunks(10) {
                gb.push(' ');
                gb.push_str(std::str::from_utf8(grp).unwrap());
            }
            gb.push('\n');
        }
        gb.push_str("//\n");

        let raw = gb.into_bytes();
        let (gbp, _) = compress_files(
            &[("synth.gb".to_string(), raw.clone())],
            &CompressOptions::default(),
        ).unwrap();
        let arch = Archive::from_bytes(gbp).unwrap();
        let out = arch.decompress_file(0).unwrap();
        prop_assert_eq!(out, raw);
    }
}
