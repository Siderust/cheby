//! Run the analytical firmware workload through Sinum's host entry points.
#[path = "support/portable_workload.rs"]
mod portable_workload;

fn main() {
    println!("{:?}", portable_workload::run(std::hint::black_box(1.0)));
}
