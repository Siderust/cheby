// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

use super::{evaluate, update, Coordinate, Diagnostics, Error, Linear, OdeState, Point};

pub(super) struct Tableau<const N: usize> {
    nodes: [f64; N],
    rows: [&'static [f64]; N],
    pub(super) weights: &'static [f64],
}

impl<const N: usize> Tableau<N> {
    pub(super) fn stages<X, S, E>(
        &self,
        rhs: &mut impl FnMut(X, &S) -> Result<S::Derivative, E>,
        diagnostics: &mut Diagnostics,
        start: &Point<X, S>,
        end: X,
        h: X::Step,
        first: &S::Derivative,
    ) -> Result<[Option<S::Derivative>; N], Error<E>>
    where
        X: Coordinate,
        S: OdeState<X::Step>,
    {
        let mut stages = [const { None }; N];
        for i in 1..N {
            let c = self.nodes[i];
            let x = if c == 1.0 {
                end
            } else {
                start.x.shifted(h.scaled(c))
            };
            if !x.is_finite() {
                return Err(Error::InvalidInterval);
            }
            let derivative = combine(self.rows[i], first, &stages);
            let state = update(&start.state, &derivative, h)?;
            stages[i] = Some(evaluate(rhs, diagnostics, x, &state)?);
        }
        Ok(stages)
    }
}

pub(super) fn combine<D: Linear>(weights: &[f64], first: &D, stages: &[Option<D>]) -> D {
    let mut sum = first.scaled(weights[0]);
    for (&weight, derivative) in weights.iter().zip(stages).skip(1) {
        if weight != 0.0 {
            let derivative = derivative
                .as_ref()
                .expect("tableau references a computed stage");
            sum = sum.plus(&derivative.scaled(weight));
        }
    }
    sum
}

pub(super) const RK4: Tableau<4> = Tableau {
    nodes: [0.0, 0.5, 0.5, 1.0],
    rows: [&[], &[0.5], &[0.0, 0.5], &[0.0, 0.0, 1.0]],
    weights: &[1.0 / 6.0, 1.0 / 3.0, 1.0 / 3.0, 1.0 / 6.0],
};

// Dormand & Prince (1980), tableau 2. Stage seven is evaluated at the fifth-order solution.
pub(super) const DOPRI5: Tableau<6> = Tableau {
    nodes: [0.0, 1.0 / 5.0, 3.0 / 10.0, 4.0 / 5.0, 8.0 / 9.0, 1.0],
    rows: [
        &[],
        &[1.0 / 5.0],
        &[3.0 / 40.0, 9.0 / 40.0],
        &[44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0],
        &[
            19_372.0 / 6_561.0,
            -25_360.0 / 2_187.0,
            64_448.0 / 6_561.0,
            -212.0 / 729.0,
        ],
        &[
            9_017.0 / 3_168.0,
            -355.0 / 33.0,
            46_732.0 / 5_247.0,
            49.0 / 176.0,
            -5_103.0 / 18_656.0,
        ],
    ],
    weights: &[
        35.0 / 384.0,
        0.0,
        500.0 / 1_113.0,
        125.0 / 192.0,
        -2_187.0 / 6_784.0,
        11.0 / 84.0,
    ],
};

pub(super) const DOPRI5_ERROR4: &[f64] = &[
    71.0 / 57_600.0,
    0.0,
    -71.0 / 16_695.0,
    71.0 / 1_920.0,
    -17_253.0 / 339_200.0,
    22.0 / 525.0,
    -1.0 / 40.0,
];

// Hairer, Nørsett & Wanner, §II.5. Coefficients from Principia (AGPL-3.0-only).
pub(super) const DOP853: Tableau<12> = Tableau {
    nodes: [
        0.0,
        0.052_600_151_958_767_73,
        0.078_900_227_938_151_6,
        0.118_350_341_907_227_4,
        0.281_649_658_092_772_6,
        0.333_333_333_333_333_3,
        0.25,
        0.307_692_307_692_307_7,
        0.651_282_051_282_051_3,
        0.6,
        0.857_142_857_142_857_1,
        1.0,
    ],
    rows: [
        &[],
        &[0.052_600_151_958_767_73],
        &[0.019_725_056_984_537_9, 0.059_175_170_953_613_7],
        &[0.029_587_585_476_806_85, 0.0, 0.088_762_756_430_420_54],
        &[
            0.241_365_134_159_266_7,
            0.0,
            -0.884_549_479_328_286_1,
            0.924_834_003_261_792,
        ],
        &[
            0.037_037_037_037_037_04,
            0.0,
            0.0,
            0.170_828_608_729_473_9,
            0.125_467_687_566_822_4,
        ],
        &[
            0.037_109_375,
            0.0,
            0.0,
            0.170_252_211_019_544,
            0.060_216_538_980_455_91,
            -0.017_578_125,
        ],
        &[
            0.037_092_000_118_504_79,
            0.0,
            0.0,
            0.170_383_925_712_24,
            0.107_262_030_446_373_3,
            -0.015_319_437_748_624_402,
            0.008_273_789_163_814_023,
        ],
        &[
            0.624_110_958_716_075_7,
            0.0,
            0.0,
            -3.360_892_629_446_941,
            -0.868_219_346_841_726,
            27.592_099_699_446_71,
            20.154_067_550_477_89,
            -43.489_884_181_069_96,
        ],
        &[
            0.477_662_536_438_264_4,
            0.0,
            0.0,
            -2.488_114_619_971_668,
            -0.590_290_826_836_843,
            21.230_051_448_181_19,
            15.279_233_632_882_42,
            -33.288_210_968_984_86,
            -0.020_331_201_708_508_63,
        ],
        &[
            -0.937_142_430_085_987_3,
            0.0,
            0.0,
            5.186_372_428_844_064,
            1.091_437_348_996_73,
            -8.149_787_010_746_927,
            -18.520_065_659_996_96,
            22.739_487_099_350_5,
            2.493_605_552_679_652,
            -3.046_764_471_898_22,
        ],
        &[
            2.273_310_147_516_538,
            0.0,
            0.0,
            -10.534_495_466_737_25,
            -2.000_872_058_224_862,
            -17.958_931_863_118_8,
            27.948_884_529_419_96,
            -2.858_998_277_135_024,
            -8.872_856_933_530_63,
            12.360_567_175_794_3,
            0.643_392_746_015_763_5,
        ],
    ],
    weights: &[
        0.054_293_734_116_568_73,
        0.0,
        0.0,
        0.0,
        0.0,
        4.450_312_892_752_409,
        1.891_517_899_314_5,
        -5.801_203_960_010_585,
        0.311_164_366_957_819_9,
        -0.152_160_949_662_516_1,
        0.201_365_400_804_030_3,
        0.044_710_615_727_772_59,
    ],
};

pub(super) const DOP853_ERROR5: &[f64] = &[
    0.013_120_044_994_194_88,
    0.0,
    0.0,
    0.0,
    0.0,
    -1.225_156_446_376_204_4,
    -0.495_758_949_657_250_2,
    1.664_377_182_454_986_4,
    -0.350_328_848_749_973_66,
    0.334_179_118_713_017_5,
    0.081_923_206_485_115_71,
    -0.022_355_307_863_886_294,
];

pub(super) const DOP853_ERROR3: &[f64] = &[
    0.054_293_734_116_568_73 - 0.244_094_488_188_976_4,
    0.0,
    0.0,
    0.0,
    0.0,
    4.450_312_892_752_409,
    1.891_517_899_314_5,
    -5.801_203_960_010_585,
    0.311_164_366_957_819_9 - 0.733_846_688_281_611_8,
    -0.152_160_949_662_516_1,
    0.201_365_400_804_030_3,
    0.044_710_615_727_772_59 - 0.022_058_823_529_411_766,
];

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tableau_consistency() {
        fn check<const N: usize>(tableau: &Tableau<N>) {
            for (i, (&node, row)) in tableau.nodes.iter().zip(tableau.rows).enumerate() {
                assert_eq!(row.len(), i);
                let scale = row.iter().map(|x| x.abs()).sum::<f64>().max(1.0);
                assert!((node - row.iter().sum::<f64>()).abs() < 4.0 * f64::EPSILON * scale);
            }
            assert!((1.0 - tableau.weights.iter().sum::<f64>()).abs() < 8.0 * f64::EPSILON);
        }
        check(&RK4);
        check(&DOPRI5);
        check(&DOP853);
        for residual in [DOPRI5_ERROR4, DOP853_ERROR5, DOP853_ERROR3] {
            assert!(residual.iter().sum::<f64>().abs() < 8.0 * f64::EPSILON);
        }
    }
}
