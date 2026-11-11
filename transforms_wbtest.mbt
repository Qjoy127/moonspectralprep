///|
test "SNV and vector normalizations retain definitions" {
  let s = spectrum([0.0, 1.0, 2.0], [2.0, 4.0, 6.0])
  let standard = snv(s).values()
  assert_true(mean(standard).abs() < 1.0e-14)
  assert_true((sample_deviation(standard) - 1.0).abs() < 1.0e-14)
  let vector = unit_vector(s).values()
  assert_true((root_mean_square(vector) * 3.0.sqrt() - 1.0).abs() < 1.0e-14)
  assert_eq(range_normalize(s).values()[1], 0.5)
  let t = spectrum(s.axis(), [100.0, 10.0, 1.0])
  let a = absorbance(t, percent=true)
  assert_true(
    relative_rms(transmittance(a, percent=true).values(), t.values()) < 1.0e-14,
  )
  assert_eq(a.values()[2], 2.0)
}
