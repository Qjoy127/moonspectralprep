///|
fn expect_degenerate(input : Spectrum, steps : Array[Step]) -> Unit raise {
  let p = pipeline(steps)
  for path in [p, pipeline_from_json(p.to_json())] {
    assert_true(
      try {
        ignore(path.run(input))
        false
      } catch {
        Numerical(_) => true
        e => raise e
      },
    )
  }
}

///|
test "sparse mask interpolation on an exact line cannot synthesize a peak" {
  let x = [0.0, 11.0, 15.0, 22.0]
  let input = spectrum(x, x)
  let mask = [true, true, false, true]
  assert_eq(masked_polynomial_baseline(input, mask, degree=1).baseline, x)
  expect_degenerate(input, [PolynomialBaseline(mask, 1), RangeNormalize])
  for gap in 2..<50 {
    let n = 3 * gap + 1
    let axis = Array::makei(n, fn(i) { 400.0 + i.to_double() })
    let vals = Array::makei(n, fn(i) { i.to_double() })
    let m = Array::makei(n, fn(i) { i % gap == 0 })
    let s = spectrum(axis, vals)
    let step = PolynomialBaseline(m, 1)
    expect_degenerate(s, [step, RangeNormalize])
    vals[1] = vals[1] + 0.03125
    let pos = pipeline([step, RangeNormalize]).run(s.with_values(vals))
    assert_eq(pos.spectrum.values()[1], 1.0)
  }
}

///|
test "one representable level outside the mask survives at a non-knot" {
  let x = [0.0, 11.0, 22.0, 25.0, 33.0]
  let y = x.copy()
  y[3] = 25.000000000000004
  let mask = [true, true, true, false, true]
  let bg = masked_polynomial_baseline(spectrum(x, y), mask, degree=1)
  assert_eq(bg.corrected[3], y[3] - x[3])
}

///|
test "signed trapezoids retain cancellation before taking ratios" {
  let x = regular_axis(0.0, 4.0, 5)
  let unit = spectrum(x, Array::make(5, 1.0))
  let num = integrate_band(unit, 0.0, 4.0)
  for k in 0..<5 {
    let e = k.to_double() / 137438953472.0
    let y = [65536.0, 32768.0 + e, -65536.0, -32768.0, 65536.0 - 2.0 * e]
    let den = integrate_band(unit.with_values(y), 0.0, 4.0)
    assert_eq(den.area, 0.0)
    assert_true(
      try {
        ignore(band_ratio(num, den))
        false
      } catch {
        Numerical(_) => true
        e => raise e
      },
    )
  }
}

///|
test "cancellation and real tiny areas under reversal and scaling" {
  let x = regular_axis(0.0, 4.0, 5)
  let mut h = 1.0
  for _ in 0..<61 {
    let e = h / 18014398509481984.0
    for scale in [1.0, 16.0] {
      let t = e * scale
      for z in [h, h - 2.0 * t] {
        let expected = if z == h { t } else { 0.0 }
        for y in [[h, t, -h, 0.0, z], [z, 0.0, -h, t, h]] {
          assert_eq(integrate_band(spectrum(x, y), 0.0, 4.0).area, expected)
        }
      }
    }
    h = h * 2.0
  }
}

///|
test "mean is idempotent on constant spectra before unit normalization" {
  for n in 3..<66 {
    let x = regular_axis(0.0, (n - 1).to_double(), n)
    let flags = Array::make(n, true)
    let vals = Array::make(n, 0.1)
    assert_eq(mean(vals), 0.1)
    let blank = spectrum(x, vals)
    expect_degenerate(blank, [PolynomialBaseline(flags, 0), UnitVector])
    flags[1] = false
    vals[1] = 0.6
    let flow = pipeline([PolynomialBaseline(flags, 0), UnitVector])
    assert_eq(flow.run(blank.with_values(vals)).spectrum.values()[1], 1.0)
  }
}

///|
test "irregular windows agree on a constant physical derivative" {
  let axis = [0.0, 1.0, 2.0, 4.0, 7.0, 8.0, 11.0]
  for j in 1..<33 {
    let k = j.to_double()
    let s = spectrum(axis, axis.map(fn(t) { k * t * t }))
    expect_degenerate(s, [LocalPolynomial(5, 2, 2), RangeNormalize])
    for degree in [2, 3, 4] {
      let d = local_polynomial(s, window=5, degree~, derivative=2)
      assert_eq(d.values(), Array::make(7, 2.0 * k))
    }
    let ctrl = s.with_values(axis.map(fn(t) { t * t * (k + t) }))
    let pos = pipeline([LocalPolynomial(5, 3, 2), RangeNormalize]).run(ctrl)
    for i in 0..<axis.length() {
      assert_true((pos.spectrum.values()[i] - axis[i] / 11.0).abs() < 1.0e-11)
    }
  }
}

///|
test "irregular polynomial smoothing preserves all representable input values" {
  let t = Array::makei(17, fn(i) { (i + i * i / 7 - 8).to_double() })
  for d in 1..<7 {
    let y = t.map(fn(x) {
      let mut z = 1.0
      for _ in 0..<d {
        z = z * x
      }
      z + 65536.0
    })
    let s = spectrum(t.map(fn(z) { 813.0 + 3.0 * z }), y)
    assert_eq(local_polynomial(s, window=9, degree=d).values(), y)
  }
}

///|
test "adjacent derivative windows do not invent contrast through rounding" {
  let t = Array::makei(17, fn(i) { (i + i * i / 7 - 8).to_double() })
  for k in [1.0, 3.0, 7.0, 11.0] {
    let s = spectrum(
      t.map(fn(z) { 813.0 + k * z }),
      t.map(fn(z) { 65536.0 + z * z }),
    )
    let first = LocalPolynomial(9, 2, 1)
    let last = LocalPolynomial(9, 1, 1)
    expect_degenerate(s, [first, last, RangeNormalize])
    let out = pipeline([first, last]).run(s).spectrum.values()
    assert_eq(out, Array::make(17, 2.0 / (k * k)))
    let d1 = local_polynomial(s, window=9, degree=2, derivative=1)
    let d2 = local_polynomial(d1, window=9, degree=1, derivative=1)
    assert_eq(d2.values(), out)
    let changed = d1.with_values(s.axis())
    assert_eq(
      local_polynomial(changed, window=9, degree=1, derivative=1).values(),
      Array::make(17, 1.0),
    )
    let reset = pipeline([first, Affine(0.0, 3.0), last]).run(s)
    assert_eq(reset.spectrum.values(), Array::make(17, 0.0))
  }
}

///|
test "positive weight and centroid survive subnormal segments and zero crossings" {
  for n in 3..<41 {
    let x = regular_axis(0.0, 1.0, n)
    let s = spectrum(x, Array::make(n, 1.0e-323))
    let b = integrate_band(s, 0.0, 1.0)
    assert_eq(b.positive_area, b.area)
    assert_eq(b.positive_centroid, Some(0.5))
  }
  let tri = spectrum([-1.0, 0.0, 1.0], [-1.0e-323, 1.0e-323, -1.0e-323])
  let m = integrate_band(tri, -1.0, 1.0)
  assert_eq(m.positive_area, 5.0e-324)
  assert_eq(m.positive_centroid, Some(0.0))
}

///|
test "interpolation across the origin retains small coordinates and values" {
  for h in [9007199254740992.0, 1.0e30, 1.0e95] {
    let x = [-h, h, 2.0 * h]
    let s = spectrum(x, x)
    let inner = [-1.0, 0.0, 0.25, 1.5]
    assert_eq(interpolate(s, 0.25), 0.25)
    assert_eq(resample(s, inner).values(), inner)
    assert_eq(crop(s, 0.25, 2.0 * h).values(), [0.25, h, 2.0 * h])
  }
}

///|
test "regular grids do not displace the origin by rounding the step" {
  let axis = regular_axis(-1.0e30, 1.0e30, 79)
  assert_eq(axis[39], 0.0)
  for i in 0..<39 {
    assert_eq(axis[i], -axis[78 - i])
  }
}

///|
test "zero derivative on a tiny physical axis has no intermediate overflow" {
  let x = [0.0, 1.0e-200, 2.0e-200]
  let s = spectrum(x, x)
  assert_eq(local_polynomial(s, window=3, degree=2, derivative=2).values(), [
    0.0, 0.0, 0.0,
  ])
  assert_eq(fit_polynomial(x, x, 2).evaluate(0.0, derivative=2), 0.0)
}
