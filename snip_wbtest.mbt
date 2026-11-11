///|
test "snip clips a spike and preserves flat background" {
  let x = Array::makei(21, fn(i) { i.to_double() })
  let y = Array::make(21, 3.0)
  y[10] = 20.0
  for transformed in [true, false] {
    let result = snip(
      spectrum(x, y),
      half_window=5,
      count_transform=transformed,
    )
    assert_true((result.baseline[10] - 3.0).abs() < 1.0e-12)
    assert_true((result.corrected[10] - 17.0).abs() < 1.0e-12)
    assert_eq(result.iterations, 5)
  }
}
