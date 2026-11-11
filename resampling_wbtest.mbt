///|
test "resampling and crop respect physical boundaries" {
  let s = spectrum([0.0, 1.0, 3.0, 6.0], [1.0, 3.0, 7.0, 13.0])
  let result = resample(s, regular_axis(0.0, 6.0, 13))
  assert_true(is_uniform_axis(result))
  assert_false(is_uniform_axis(s))
  assert_eq(result.values()[5], 6.0)
  let selected = crop(s, 0.5, 4.0)
  assert_eq(selected.length(), 4)
  assert_eq(selected.values()[0], 2.0)
  assert_eq(selected.values()[3], 9.0)
  assert_true(
    try {
      ignore(interpolate(s, -0.1))
      false
    } catch {
      Invalid(_) => true
      _ => false
    },
  )
}
