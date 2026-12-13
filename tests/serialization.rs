#[cfg(feature = "serde")]
#[test]
fn serde_preserves_fixed_series_coefficient_sequence() {
    use sinum::ChebySeries;

    let fixture = "[1.0,-0.5,0.25]";
    let series: ChebySeries<f64, 3> = serde_json::from_str(fixture).unwrap();
    assert_eq!(series.coeffs(), &[1.0, -0.5, 0.25]);
    assert_eq!(serde_json::to_string(&series).unwrap(), fixture);
    assert!(serde_json::from_str::<ChebySeries<f64, 2>>(fixture).is_err());
}

#[cfg(feature = "binary")]
#[test]
fn binary_preserves_version_one_coefficient_bytes() {
    use sinum::io::binary::{decode_f64_series, encode_f64_series};

    #[rustfmt::skip]
    let fixture = [
        0x01, 0x00, 0x00, 0x00,                         // Version
        0x02, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // Coefficient count
        0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0xf0, 0x3f, // 1.0
        0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0xe0, 0xbf, // -0.5
        0xb6, 0xed, 0xb1, 0x41, 0xd9, 0xad, 0xee, 0x49, // FNV-1a checksum
    ];
    let series = decode_f64_series(&fixture).unwrap();
    assert_eq!(series.coeffs(), &[1.0, -0.5]);
    assert_eq!(encode_f64_series(&series), fixture);
}
