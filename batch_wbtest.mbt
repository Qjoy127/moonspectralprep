///|
test "batch scatter retains failures and training reference remains frozen" {
  let base = spectrum([0.0, 1.0, 2.0], [1.0, 3.0, 1.0])
  let other = affine_intensity(base, 1.0, 2.0)
  let summary = summarize_batch([base, other])
  assert_eq(summary.mean_spectrum.values()[1], 4.0)
  assert_true((summary.sample_deviations[0] - 2.0.sqrt()).abs() < 1.0e-12)
  let outcomes = scatter_batch(fit_scatter([base]), [
    other,
    spectrum(base.axis(), [2.0, 2.0, 2.0]),
    base,
  ])
  assert_eq(outcomes.length(), 3)
  match outcomes[0] {
    Corrected(index, _) => assert_eq(index, 0)
    _ => fail("expected first success")
  }
  match outcomes[1] {
    Rejected(index, _) => assert_eq(index, 1)
    _ => fail("expected explicit failure")
  }
  match outcomes[2] {
    Corrected(index, _) => assert_eq(index, 2)
    _ => fail("expected last success")
  }
}
