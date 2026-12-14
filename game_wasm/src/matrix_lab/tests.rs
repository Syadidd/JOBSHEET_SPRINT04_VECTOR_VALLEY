use super::*;

fn approx(actual: &[f64], expected: &[f64]) {
    assert_eq!(actual.len(), expected.len());
    for (&a, &b) in actual.iter().zip(expected) {
        assert!((a - b).abs() <= EPS, "{a} differs from {b}");
    }
}
#[test]
fn rectangular_product_transpose_and_access() {
    let mut a = Matrix::new(2, 3, vec![2., 3., 1., 4., 5., 7.]);
    a.set(0, 2, -1.);
    assert_eq!(a.get(0, 2), -1.);
    let t = a.transpose();
    assert_eq!((t.rows, t.cols), (3, 2));
    approx(&t.data, &[2., 4., 3., 5., -1., 7.]);
    let p = a.multiply(&Matrix::new(3, 1, vec![1., -2., 3.])).unwrap();
    assert_eq!((p.rows, p.cols), (2, 1));
    approx(&p.data, &[-7., 15.]);
    assert!(a.multiply(&a).is_none());
    assert!(a.det_obe().is_none());
    assert!(a.inverse_gauss_jordan().is_none());
}
#[test]
fn determinant_accounts_for_row_swaps_and_singularity() {
    for (data, det) in [(vec![0., 3., 4., 2.], -12.), (vec![1., 2., 3., 6.], 0.)] {
        approx(&[Matrix::new(2, 2, data).det_obe().unwrap()], &[det]);
    }
    let a = Matrix::new(3, 3, vec![1., 2., 3., 0., 4., 5., 1., 0., 6.]);
    approx(&[a.det_obe().unwrap()], &[22.]);
}
#[test]
fn inverse_satisfies_identity_using_independent_product() {
    let a = Matrix::new(3, 3, vec![0., 1., 2., 1., 2., 1., 2., 0., 1.]);
    let inv = a.inverse_gauss_jordan().unwrap();
    assert_eq!((inv.rows, inv.cols), (3, 3));
    for i in 0..3 {
        for j in 0..3 {
            let product = (0..3)
                .map(|k| a.data[i * 3 + k] * inv.data[k * 3 + j])
                .sum();
            approx(&[product], &[if i == j { 1. } else { 0. }]);
        }
    }
    assert!(Matrix::new(2, 2, vec![0., 1., 0., 2.])
        .inverse_gauss_jordan()
        .is_none());
}
#[test]
fn rank_and_nullity_room4_dependent_rows_and_rank_nullity_theorem() {
    let cases = [
        (Matrix::new(2, 3, vec![1., 2., -1., 2., 4., -2.]), (1, 2)),
        (Matrix::new(3, 3, vec![1., 2., 3., 2., 4., 6., 1., 0., 1.]), (2, 1)),
        (Matrix::new(4, 2, vec![1., 0., 0., 1., 1., 1., 2., 3.]), (2, 0)),
        (Matrix::new(2, 2, vec![1., 0., 0., 1.]), (2, 0)),
    ];
    for (a, expected) in cases {
        let (rank, nullity) = a.rank_and_nullity();
        assert_eq!((rank, nullity), expected);
        assert_eq!(rank + nullity, a.cols);
        assert_eq!(a.transpose().rank_and_nullity().0, rank); // rank A = rank Aᵀ
    }
}

#[test]
fn nonhomogeneous_unique_infinite_inconsistent() {
    let a = Matrix::new(3, 2, vec![0., 1., 1., 2., 2., 0.]);
    let NonHomogenSolution::Unique(x) = solve_spl_non_homogen(&a, &[3., 8., 4.]) else {
        panic!("expected unique")
    };
    approx(&x, &[2., 3.]);
    let b = Matrix::new(2, 3, vec![0., 1., 1., 0., 2., 2.]);
    assert_eq!(
        solve_spl_non_homogen(&b, &[4., 8.]),
        NonHomogenSolution::Infinite
    );
    assert_eq!(
        solve_spl_non_homogen(&b, &[4., 7.]),
        NonHomogenSolution::Inconsistent
    );
}
#[test]
fn homogeneous_witness_is_nonzero_and_has_zero_residual() {
    let a = Matrix::new(2, 3, vec![1., 3., 0., 0., 1., 2.]);
    let HomogenSolution::NonTrivial(v) = solve_spl_homogen(&a) else {
        panic!("expected kernel vector")
    };
    assert_eq!(v.len(), 3);
    assert!(v.iter().any(|x| x.abs() > EPS));
    approx(&[v[0] + 3. * v[1], v[1] + 2. * v[2]], &[0., 0.]);
    assert_eq!(
        solve_spl_homogen(&Matrix::new(2, 2, vec![0., 2., 1., 1.])),
        HomogenSolution::TrivialOnly
    );
}
#[test]
fn cross_product_has_orientation_and_is_orthogonal() {
    let a = [1., -2., 3.];
    let b = [4., 1., 2.];
    let c = cross_product_3d(a, b);
    approx(&c, &[-7., 10., 9.]);
    for v in [a, b] {
        approx(&[v.iter().zip(c).map(|(x, y)| x * y).sum()], &[0.]);
    }
    approx(&cross_product_3d(a, a), &[0.; 3]);
}
#[test]
fn transpose_of_a_product_reverses_the_order() {
    // (AB)^T = B^T A^T, dan matriks identitas tidak mengubah hasil kali.
    let a = Matrix::new(2, 3, vec![1., 2., 3., 4., 5., 6.]);
    let b = Matrix::new(3, 2, vec![7., 8., 9., 10., 11., 12.]);
    let left = a.multiply(&b).unwrap().transpose();
    let right = b.transpose().multiply(&a.transpose()).unwrap();
    assert_eq!((left.rows, left.cols), (2, 2));
    approx(&left.data, &right.data);
    approx(&left.data, &[58., 139., 64., 154.]);
    let identity = Matrix::new(3, 3, vec![1., 0., 0., 0., 1., 0., 0., 0., 1.]);
    approx(&a.multiply(&identity).unwrap().data, &a.data);
    assert!(identity.multiply(&a).is_none());
}
#[test]
fn determinant_follows_the_product_rule_and_triangular_shortcut() {
    let a = Matrix::new(2, 2, vec![4., 7., 2., 6.]);
    let b = Matrix::new(2, 2, vec![0., 1., 5., 3.]);
    let ab = a.multiply(&b).unwrap();
    approx(
        &[ab.det_obe().unwrap()],
        &[a.det_obe().unwrap() * b.det_obe().unwrap()],
    );
    approx(&[a.det_obe().unwrap()], &[10.]);
    // Matriks segitiga atas: determinan = hasil kali diagonal.
    let upper = Matrix::new(3, 3, vec![2., 5., 1., 0., 3., 4., 0., 0., -2.]);
    approx(&[upper.det_obe().unwrap()], &[-12.]);
    // Transpos tidak mengubah determinan.
    approx(&[upper.transpose().det_obe().unwrap()], &[-12.]);
}
#[test]
fn inverse_matches_the_closed_form_and_undoes_itself() {
    // Invers 2x2 = (1/det) [[d, , [-c, a]].
    let a = Matrix::new(2, 2, vec![4., 7., 2., 6.]);
    let inv = a.inverse_gauss_jordan().unwrap();
    approx(&inv.data, &[0.6, -0.7, -0.2, 0.4]);
    // Invers dari invers adalah matriks semula.
    approx(&inv.inverse_gauss_jordan().unwrap().data, &a.data);
}
#[test]
fn cross_product_is_anticommutative_and_follows_the_right_hand_rule() {
    approx(&cross_product_3d([1., 0., 0.], [0., 1., 0.]), &[0., 0., 1.]);
    approx(&cross_product_3d([0., 1., 0.], [0., 0., 1.]), &[1., 0., 0.]);
    approx(&cross_product_3d([0., 0., 1.], [1., 0., 0.]), &[0., 1., 0.]);
    let a = [2., -1., 4.];
    let b = [3., 5., -2.];
    let ab = cross_product_3d(a, b);
    let ba = cross_product_3d(b, a);
    approx(&ab, &[-18., 16., 13.]);
    approx(&ba, &[18., -16., -13.]);
}

#[test]
fn p2_row_swap_needed_and_panel_b2_systems() {
    let s = Matrix::new(2, 2, vec![0., 1., 1., 0.]);
    let NonHomogenSolution::Unique(x) = solve_spl_non_homogen(&s, &[3., 2.]) else {
        panic!("expected unique")
    };
    approx(&x, &[2., 3.]);
    let a = Matrix::new(2, 2, vec![1., 2., 2., -1.]);
    let NonHomogenSolution::Unique(x) = solve_spl_non_homogen(&a, &[0., 5.]) else {
        panic!("expected unique")
    };
    approx(&x, &[2., -1.]);
    let b = Matrix::new(2, 2, vec![1., 2., 2., 4.]);
    assert_eq!(solve_spl_non_homogen(&b, &[3., 6.]), NonHomogenSolution::Infinite);
    assert_eq!(solve_spl_non_homogen(&b, &[3., 7.]), NonHomogenSolution::Inconsistent);
}
#[test]
fn p2_homogeneous_zero_matrix_and_middle_free_column() {
    let HomogenSolution::NonTrivial(v) = solve_spl_homogen(&Matrix::new(2, 2, vec![0.; 4])) else {
        panic!("expected kernel vector")
    };
    assert!(v.iter().any(|x| x.abs() > EPS));
    let a = Matrix::new(2, 3, vec![1., 0., 3., 0., 0., 1.]);
    let HomogenSolution::NonTrivial(v) = solve_spl_homogen(&a) else {
        panic!("expected kernel vector")
    };
    assert_eq!(v.len(), 3);
    assert!(v.iter().any(|x| x.abs() > EPS));
    approx(&[v[0] + 3. * v[2], v[2]], &[0., 0.]);
    let b = Matrix::new(2, 2, vec![1., 2., 2., 4.]);
    let HomogenSolution::NonTrivial(w) = solve_spl_homogen(&b) else {
        panic!("expected kernel vector")
    };
    approx(&[w[0] + 2. * w[1]], &[0.]);
}