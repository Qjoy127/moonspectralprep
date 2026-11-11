///|
test "piecewise integral handles partial segments zero crossings and chords" {
  let s = spectrum([0.0, 1.0, 2.0], [0.0, 2.0, 0.0])
  let full = integrate_band(s, 0.0, 2.0)
  assert_eq(full.area, 2.0)
  assert_eq(full.positive_centroid, Some(1.0))
  assert_eq(integrate_band(s, 0.5, 1.5).area, 1.5)
  let affine = spectrum([0.0, 1.0, 2.0], [-1.0, 0.0, 1.0])
  let crossing = integrate_band(affine, 0.0, 2.0)
  assert_eq(crossing.area, 0.0)
  assert_eq(crossing.positive_area, 0.5)
  match crossing.positive_centroid {
    Some(v) => assert_true((v - 5.0 / 3.0).abs() < 1.0e-14)
    None => fail("positive centroid missing")
  }
  assert_eq(integrate_band(affine, 0.0, 2.0, remove_chord=true).area, 0.0)
  assert_eq(band_ratio(full, full), 1.0)
}
