fn main() {
    let series = sinum::approximation::chebyshev::fit::fit_from_fn::<f64, 16>(f64::sin);
    println!("{}", series.evaluate(0.5));
}
