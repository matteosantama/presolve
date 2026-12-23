// SPDX-License-Identifier: Apache-2.0
// Modified for this library; copyright and attribution notices are in NOTICE.
use super::*;

#[test]
fn inactive_bound_multipliers_are_transferred_for_interior_point_iterates() {
    // x0 + 2*x1 >= 5 and x1 <= 2 imply x0 >= 1. Neither
    // bound need be active at an approximate interior-point solution.
    let tape = RecoveryTape {
        records: vec![
            Record::TightenedBound {
                column: 1,
                side: Side::Upper,
                old: f64::INFINITY,
                equation: Arc::new(Equation {
                    row: 1,
                    entries: vec![(1, -2.0)],
                    bounds: Bounds {
                        lower: -4.0,
                        upper: f64::INFINITY,
                    },
                }),
            },
            Record::DeletedRow(1),
            Record::TightenedBound {
                column: 0,
                side: Side::Lower,
                old: f64::NEG_INFINITY,
                equation: Arc::new(Equation {
                    row: 0,
                    entries: vec![(0, 1.0), (1, 2.0)],
                    bounds: Bounds {
                        lower: 5.0,
                        upper: f64::INFINITY,
                    },
                }),
            },
        ],
    };
    let mut p = Point {
        x: vec![1.0 + 3e-4, 2.0 - 1e-4],
        y: vec![0.0; 2],
        z: vec![1e-4, 0.0],
    };
    let complementarity = (p.x[0] - 1.0) * p.z[0];
    tape.recover(&mut p, Recovery::Solution);
    assert_eq!(p.z, [0.0, 0.0]);
    assert_eq!(p.y, [1e-4, 1e-4]);
    assert_eq!(p.y[0], 1e-4);
    assert_eq!(2.0 * p.y[0] - 2.0 * p.y[1], 0.0);
    let recovered = (p.x[0] + 2.0 * p.x[1] - 5.0) * p.y[0] + (4.0 - 2.0 * p.x[1]) * p.y[1];
    assert!((recovered - complementarity).abs() < 1e-18);
}

#[test]
fn coupled_substitution_recovers_stationarity_with_a_retained_bound() {
    // x0 + 2*x1 = 5; x0 >= 1. The objective is
    // .5*x^T [[2,1],[1,4]]*x + [0,-10]^T*x.
    // x=(1,2), native y=-.5, z=(4.5,0) satisfies the original KKT system.
    let tape = RecoveryTape {
        records: vec![Record::Substituted {
            column: 0,
            equation: Arc::new(Equation {
                row: 0,
                entries: vec![(0, 1.0), (1, 2.0)],
                bounds: Bounds::fixed(5.0),
            }),
            gradient: Gradient {
                constant: 0.0,
                terms: vec![(0, 2.0), (1, 1.0)],
            },
            other_rows: vec![],
            retained: true,
        }],
    };
    let mut p = Point {
        x: vec![0.0, 2.0],
        y: vec![-4.5],
        z: vec![0.0, 0.0],
    };
    tape.recover(&mut p, Recovery::Solution);
    assert_eq!(p.x, [1.0, 2.0]);
    assert_eq!(p.y, [-0.5]);
    assert_eq!(p.z, [4.5, 0.0]);
    assert_eq!(2.0 * p.x[0] + p.x[1], p.y[0] + p.z[0]);
    assert_eq!(p.x[0] + 4.0 * p.x[1] - 10.0, 2.0 * p.y[0] + p.z[1]);
}

#[test]
fn propagated_bounds_restore_farkas_multipliers_without_a_primal_point() {
    // x0 + 2*x1 >= 5, x1 <= 2 implies x0 >= 1.
    let tape = RecoveryTape {
        records: vec![Record::TightenedBound {
            column: 0,
            side: Side::Lower,
            old: f64::NEG_INFINITY,
            equation: Arc::new(Equation {
                row: 0,
                entries: vec![(0, 1.0), (1, 2.0)],
                bounds: Bounds {
                    lower: 5.0,
                    upper: f64::INFINITY,
                },
            }),
        }],
    };
    let mut p = Point {
        x: vec![f64::NAN; 2],
        y: vec![0.0],
        z: vec![3.0, 0.0],
    };
    tape.recover(&mut p, Recovery::PrimalInfeasibility);
    assert_eq!(p.y, [3.0]);
    assert_eq!(p.z, [0.0, -6.0]);
}

#[test]
fn aggregation_recovers_solution_and_recession_bounds_for_both_signs() {
    for ratio in [-2.0, 2.0] {
        let bounds = Bounds {
            lower: 1.0,
            upper: f64::INFINITY,
        };
        let tape = RecoveryTape {
            records: vec![Record::ParallelColumns {
                keep: 0,
                removed: 1,
                ratio,
                keep_bounds: bounds,
                removed_bounds: bounds,
            }],
        };
        let mut p = Point {
            x: vec![3.0 + ratio * 2.0, 0.0],
            y: vec![],
            z: vec![0.0; 2],
        };
        tape.recover(&mut p, Recovery::Solution);
        assert!(p.x.iter().all(|&x| bounds.contains(x)));
        assert_eq!(p.x[0] + ratio * p.x[1], 3.0 + ratio * 2.0);
        let mut p = Point {
            x: vec![ratio, 0.0],
            y: vec![],
            z: vec![0.0; 2],
        };
        tape.recover(&mut p, Recovery::DualInfeasibility);
        assert!(p.x.iter().all(|&x| x >= 0.0));
        assert_eq!(p.x[0] + ratio * p.x[1], ratio);
    }
}
#[test]
fn cone_slacks_are_recovered_before_earlier_variable_aggregation() {
    let tape = RecoveryTape {
        records: vec![
            Record::ParallelColumns {
                keep: 0,
                removed: 1,
                ratio: 2.,
                keep_bounds: Bounds::FREE,
                removed_bounds: Bounds::FREE,
            },
            Record::ConeSlack {
                row: 0,
                rhs: 5.,
                entries: vec![(0, 3.)],
            },
        ],
    };
    let mut point = Point {
        x: vec![7., 0.],
        y: vec![0.],
        z: vec![0.; 2],
    };
    let mut slacks = [0.];
    tape.recover_with_slacks(&mut point, Recovery::Solution, &mut slacks);
    assert_eq!(point.x[0] + 2. * point.x[1], 7.);
    assert_eq!(slacks[0], 5. - 3. * point.x[0] - 6. * point.x[1]);
    assert_eq!(slacks, [-16.]);
}
