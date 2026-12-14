// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

use core::convert::Infallible;
use std::hint::black_box;

use criterion::{measurement::WallTime, BenchmarkGroup, BenchmarkId, Criterion};
use sinum::ode::{
    rk4_integrate, Adaptive, AdaptiveMethod, AdaptiveOptions, ComponentTolerance, InitialStep,
    Point,
};

fn harmonic<const N: usize>(_: f64, y: &[f64; N]) -> Result<[f64; N], Infallible> {
    Ok(core::array::from_fn(|i| {
        if i % 2 == 0 {
            y[i + 1]
        } else {
            -y[i - 1]
        }
    }))
}

fn width<const N: usize>(group: &mut BenchmarkGroup<'_, WallTime>) {
    let point = Point {
        x: 0.0,
        state: core::array::from_fn(|i| if i % 2 == 0 { 1.0 } else { 0.0 }),
    };
    let bound = 1.0_f64;
    let check = |state: [f64; N]| {
        for pair in state.chunks_exact(2) {
            assert!((pair[0] - bound.cos()).abs() < 1e-8);
            assert!((pair[1] + bound.sin()).abs() < 1e-8);
        }
    };
    let run_rk4 = |start, end| rk4_integrate(harmonic::<N>, start, end, 0.03125, 1000).unwrap();
    check(run_rk4(point, bound).end.state);
    group.bench_function(BenchmarkId::new("rk4", N), |b| {
        b.iter(|| black_box(run_rk4(black_box(point), black_box(bound))))
    });

    let tol = [ComponentTolerance::new(1e-11, 1e-10).unwrap(); N];
    let config = AdaptiveOptions {
        initial_step: InitialStep::Given(0.125),
        min_step: 0.0,
        max_step: 1.0,
        max_steps: 1000,
        max_rejections: 100,
    };
    for (name, method) in [
        ("dopri5", AdaptiveMethod::Dopri5),
        ("dop853", AdaptiveMethod::Dop853),
    ] {
        let run = |start, end| {
            Adaptive::new(method, harmonic::<N>, tol, start, end, config)
                .unwrap()
                .solve()
                .unwrap()
        };
        check(run(point, bound).end.state);
        group.bench_function(BenchmarkId::new(name, N), |b| {
            b.iter(|| black_box(run(black_box(point), black_box(bound))))
        });
    }
}

pub(super) fn integrate(c: &mut Criterion) {
    let mut group = c.benchmark_group("ode_harmonic");
    width::<2>(&mut group);
    width::<6>(&mut group);
    width::<64>(&mut group);
}
