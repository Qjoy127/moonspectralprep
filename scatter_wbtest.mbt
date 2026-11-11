///|
test "frozen MSC learns training reference and removes affine scatter" {
  let base = spectrum([1.0, 2.0, 3.0, 4.0, 5.0], [1.0, 2.0, 4.0, 2.0, 1.0])
  let training = [
    affine_intensity(base, 0.8, -1.0),
    affine_intensity(base, 1.2, 1.0),
  ]
  let model = fit_scatter(training)
  let sample = affine_intensity(base, 2.5, 3.0)
  let result = model.transform(sample)
  assert_true((result.slope - 2.5).abs() < 1.0e-12)
  assert_true((result.intercept - 3.0).abs() < 1.0e-12)
  assert_true(relative_rms(result.spectrum.values(), base.values()) < 1.0e-12)
  assert_true(result.residual_rms < 1.0e-12)
  assert_true(relative_rms(model.reference().values(), base.values()) < 1.0e-12)
  assert_true(
    try {
      ignore(
        model.transform(spectrum([1.0, 2.0, 3.0, 4.0, 6.0], base.values())),
      )
      false
    } catch {
      Invalid(_) => true
      _ => false
    },
  )
}
