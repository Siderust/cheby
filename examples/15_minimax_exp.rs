fn main() {
    let result = sinum::approximation::chebyshev::minimax::remez(
        sinum::Domain::new(-1.0, 1.0),
        7,
        f64::exp,
        sinum::approximation::chebyshev::minimax::RemezOptions::default(),
    )
    .unwrap();
    println!("{} {}", result.iterations, result.max_error);
}
