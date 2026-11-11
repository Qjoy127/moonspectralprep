///|
test "statistics definitions and large magnitudes" {
  assert_eq(mean([1.0, 2.0, 3.0]), 2.0)
  assert_eq(sample_deviation([1.0, 2.0, 3.0]), 1.0)
  assert_eq(quantile([5.0, 1.0, 3.0, 7.0], 0.5), 4.0)
  assert_eq(median_absolute_deviation([1.0, 1.0, 2.0, 3.0, 100.0]), 1.0)
  assert_true(
    (root_mean_square([1.0e90, -1.0e90]) / 1.0e90 - 1.0).abs() < 1.0e-12,
  )
  assert_eq(relative_rms([0.0, 0.0], [0.0, 0.0]), 0.0)
}
