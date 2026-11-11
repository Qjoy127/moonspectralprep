///|
test "quality metrics and similarity have defined degeneracies" {
  let s = spectrum([0.0, 1.0, 2.0, 3.0], [-1.0, 0.0, 1.0, 2.0])
  let q = quality(s)
  assert_eq(q.negative_fraction, 0.25)
  assert_eq(q.curvature_rms, 0.0)
  assert_eq(q.first_difference_mad, 0.0)
  assert_eq(q.mean, 0.5)
  assert_true(
    (spectral_correlation(s, affine_intensity(s, 2.0, 3.0)) - 1.0).abs() <
    1.0e-14,
  )
  assert_true(spectral_angle(s, affine_intensity(s, 2.0, 0.0)) < 1.0e-7)
}
