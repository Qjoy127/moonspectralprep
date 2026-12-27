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

///|
test "SNIP keeps half-unit peaks through a rounded clipping level" {
  let x = [0.0, 1.0, 2.0]
  for a in [1.0000000000000002, 10000000000000002.0] {
    let b = (a.reinterpret_as_uint64() + 1UL).reinterpret_as_double()
    let s = spectrum(x, [a, b, b])
    let fit = snip(s, half_window=1)
    assert_eq(fit.baseline, [a, b, b])
    assert_eq(fit.corrected, [0.0, (b - a) * 0.5, 0.0])
    assert_eq(
      pipeline([Snip(1, false, false), RangeNormalize]).run(s).spectrum.values(),
      [0.0, 1.0, 0.0],
    )
  }
}

///|
test "unequal adjacent counts bound the clip without erasing weak peaks" {
  let x = [0.0, 1.0, 2.0]
  for a in [0.125, 1024.0, 1.0e6, 1.0e16, 1.0e90] {
    let b = (a.reinterpret_as_uint64() + 1UL).reinterpret_as_double()
    let c = (a.reinterpret_as_uint64() + 2UL).reinterpret_as_double()
    for y in [[a, c, b], [b, c, a], [a, 2.0 * a, b]] {
      let fit = snip(spectrum(x, y), half_window=1, count_transform=true)
      assert_true(fit.baseline[1] >= a && fit.baseline[1] <= b)
      if y[1] == c {
        assert_true((fit.corrected[1] / (b - a) - 1.5).abs() < 1.0e-14)
      }
    }
  }
}

///|
test "synchronous clipping carries fractional levels across radii" {
  let x = regular_axis(0.0, 6.0, 7)
  let y = [0.0, 4.0, 2.0, 6.0, 8.0, 2.0, 0.0]
  let s = spectrum(x, y.map(fn(v) { v + 1.0e16 }))
  for decreasing in [true, false] {
    let fit = snip(s, half_window=3, decreasing~)
    let end_peak = if decreasing { 1.5 } else { 0.0 }
    assert_eq(fit.corrected, [0.0, 3.0, 0.0, 6.0, 7.0, end_peak, 0.0])
    let count = snip(s, half_window=3, decreasing~, count_transform=true)
    for i in 0..<x.length() {
      assert_true((count.corrected[i] - fit.corrected[i]).abs() < 1.0e-14)
    }
  }
}

///|
test "count clipping keeps the nonlinear midpoint across count scales" {
  let x = [0.0, 1.0, 2.0]
  // F^-1((F(left) + F(right)) / 2), independently evaluated at 100 digits.
  for
    (y, expected) in [
      ([0.0, 10.0, 24.0], 6.003252008723021),
      ([100.0, 118.0, 136.0], 1.4916330946433278),
      ([1024.0, 1024.0000000000002, 1024.0000000000005], 2.755605166277601e-29),
      ([1.0e-30, 5.0e-30, 3.0e-30], 3.0e-30),
    ] {
    let fit = snip(spectrum(x, y), half_window=1, count_transform=true)
    assert_true((fit.corrected[1] / expected - 1.0).abs() < 1.0e-13)
  }
}

///|
// Removing the same background from equally spaced peak heights must
// not create curvature, even when the three differences round differently.
fn check_snip_peaks(transformed : Bool) -> Unit raise {
  let x = regular_axis(0.0, 6.0, 7)
  let y = [0.1, 1.0, 0.1, 2.0, 0.1, 3.0, 0.1]
  let s = spectrum(x, y)
  let peaks = Resample([1.0, 3.0, 5.0])
  for decreasing in [true, false] {
    let clip = Snip(1, decreasing, transformed)
    let derivative = LocalPolynomial(3, 2, 1)
    expect_degenerate(s, [clip, peaks, derivative, RangeNormalize])
    let fit = pipeline([clip, peaks, Arpls(iteration_options())])
    for path in [fit, pipeline_from_json(fit.to_json())] {
      assert_eq(path.run(s).spectrum.values(), [0.0, 0.0, 0.0])
    }
    for gain in [1.0, 0.1, 2.0] {
      let p = pipeline([Affine(gain, 0.0), clip, peaks, derivative])
      assert_eq(p.run(s).spectrum.values(), Array::make(3, 0.5 * gain))
    }
  }
  y[3] = 2.0000000000000004
  let out = pipeline([Snip(1, true, transformed), peaks]).run(spectrum(x, y)).spectrum
  assert_true(integrate_band(out, 1.0, 5.0, remove_chord=true).area > 0.0)
}

///|
test "raw SNIP retains an exact progression of peak heights" {
  check_snip_peaks(false)
}

///|
test "count SNIP retains an exact progression of peak heights" {
  check_snip_peaks(true)
}

///|
test "calibrated count ramps retain nonlinear curvature beneath a level ulp" {
  let x = [0.0, 1.0, 2.0]
  let base = 1329227995784915872903807060280344576.0 // 2^120
  // Independent decimal evaluation of F inverse at the mean of F endpoints.
  for
    (step, expected) in [
      (36893488147419103232.0, 518.0109656684459),
      (221360928884514619392.0, 18648.39476406405),
      (368934881474191032320.0, 51801.09656684458),
    ] {
    let s = affine_intensity(spectrum(x, [0.0, 1.0, 2.0]), step, base)
    let r = snip(s, half_window=1, count_transform=true)
    assert_true((r.corrected[1] / expected - 1.0).abs() < 1.0e-12)
    assert_eq(snip(s, half_window=1).corrected, [0.0, 0.0, 0.0])
  }
}

///|
test "two count clipping radii retain fractional levels through integration" {
  let base = 1329227995784915872903807060280344576.0
  let unit = 295147905179352825856.0
  let x = regular_axis(0.0, 6.0, 7)
  let p = pipeline([Snip(2, true, true), Resample([0.0, 3.0, 6.0])])
  for row in [[0, 10, 3, 2, 3, 10, 2], [2, 10, 3, 2, 3, 10, 0]] {
    let s = spectrum(x, row.map(v => base + v.to_double() * unit))
    let peak = p.run(s).spectrum
    let m = integrate_band(peak, 0.0, 6.0, remove_chord=true)
    assert_true((m.area / 149187.15811251238 - 1.0).abs() < 1.0e-12)
    assert_eq(m.positive_centroid, Some(3.0))
  }
}

///|
test "symmetric count shoulders give unit band ratio after calibration" {
  let a = spectrum(regular_axis(0.0, 4.0, 5), [0.0, 1.0, 2.0, 1.0, 0.0])
  let p = pipeline([
    Affine(36893488147419103232.0, 1329227995784915872903807060280344576.0),
    Snip(1, true, true),
  ])
  let s = p.run(a).spectrum
  assert_eq(
    band_ratio(integrate_band(s, 0.0, 1.0), integrate_band(s, 3.0, 4.0)),
    1.0,
  )
}
