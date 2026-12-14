#[test]
fn qtty_unit_safety_compile_failures() {
    let t = trybuild::TestCases::new();
    t.compile_fail("tests/trybuild/mixed_unit_domain.rs");
    #[cfg(feature = "calculus")]
    t.compile_fail("tests/trybuild/invalid_*_assignment.rs");
    #[cfg(feature = "ode")]
    t.compile_fail("tests/trybuild-ode/*.rs");
}
