///|
test "Raman blanks cannot give a plausible ratio after baseline and smoothing" {
  let axis = regular_axis(200.0, 1800.0, 401)
  let flow = pipeline([
    Asls(0.001, iteration_options(lambda=10000.0, max_iterations=100)),
    LocalPolynomial(7, 2, 0),
  ])
  for level in [0.0, 1.0, 100.0, 60000.0] {
    let fit = flow.run(spectrum(axis, Array::make(401, level)))
    let first = integrate_band(fit.spectrum, 700.0, 900.0, remove_chord=true)
    let second = integrate_band(fit.spectrum, 1080.0, 1320.0, remove_chord=true)
    assert_eq(first.area, 0.0)
    assert_eq(second.area, 0.0)
    assert_true(
      try {
        ignore(band_ratio(first, second))
        false
      } catch {
        Numerical(_) => true
        err => raise err
      },
    )
  }
}

///|
test "equal endpoints stay equal in all interpolation paths without hiding weak peaks" {
  let grid = [0.0, 1.0, 5.0, 10.0]
  let flat = spectrum([0.0, 5.0, 10.0], [3.0, 3.0, 3.0])
  assert_eq(interpolate(flat, 1.0), 3.0)
  assert_eq(align_batch([flat], grid)[0].values(), Array::make(4, 3.0))
  let flow = pipeline([Resample(grid), RangeNormalize])
  assert_true(
    try {
      ignore(flow.run(flat))
      false
    } catch {
      Numerical(_) => true
      err => raise err
    },
  )
  let weak = flat.with_values([3.0, 3.0 + 1.0e-12, 3.0])
  assert_eq(flow.run(weak).spectrum.values()[2], 1.0)
}

///|
test "frozen MSC rejects a constant member even with a low variance reference" {
  let axis = [0.0, 1.0, 2.0]
  let flat = spectrum(axis, [0.1, 0.1, 0.1])
  for
    reference in [
      [1.0, 2.0, 3.0],
      [0.01, 0.010000000000010001, 0.01000000000002],
    ] {
    let base = spectrum(axis, reference)
    let model = fit_scatter([base])
    let results = scatter_batch(model, [base, flat, base])
    match results[1] {
      Rejected(1, _) => ()
      _ => fail("constant sample accepted")
    }
    for i in [0, 2] {
      match results[i] {
        Corrected(index, fit) => {
          assert_eq(index, i)
          assert_true((fit.slope - 1.0).abs() < 1.0e-12)
        }
        _ => fail("valid neighbor rejected")
      }
    }
    assert_eq(model.reference().values(), reference)
  }
}

///|
test "a local derivative of a constant cannot generate structure through SNV" {
  let blank = spectrum(regular_axis(400.0, 410.0, 11), Array::make(11, 3.0))
  for w in [5, 7, 9, 11] {
    for order in [1, 2] {
      let d = local_polynomial(blank, window=w, degree=2, derivative=order)
      assert_eq(d.values(), Array::make(11, 0.0))
      assert_true(
        try {
          ignore(pipeline([LocalPolynomial(w, 2, order), Snv]).run(blank))
          false
        } catch {
          Numerical(_) => true
          err => raise err
        },
      )
    }
  }
}

///|
test "arPLS cannot short circuit on a large DC offset" {
  let y = [0.0, 0.125, 0.0, 0.5, 0.0, 0.0625, 0.0]
  let opts = iteration_options(lambda=1.0, max_iterations=1, tolerance=1.0e-6)
  for offset in [0.0, 1.0e10, -1.0e10] {
    let s = spectrum(regular_axis(0.0, 6.0, 7), y.map(fn(v) { v + offset }))
    let once = arpls(s, options=opts)
    assert_false(once.converged)
    assert_true((once.relative_change - 0.280014).abs() < 0.00001)
    assert_true(
      try {
        ignore(pipeline([Arpls(opts)]).run(s))
        false
      } catch {
        Numerical(_) => true
        err => raise err
      },
    )
    let full = arpls(s, options=iteration_options(lambda=1.0))
    assert_true(full.converged && full.iterations > 1)
    assert_true((full.corrected[3] - 0.5).abs() < 1.0e-5)
  }
}

///|
test "affine Whittaker minimum survives small weights and large penalties" {
  let y = [1.0, 2.0, 3.0]
  let w = Array::make(3, 1.0e-8)
  for lambda in [1.0e4, 4.0e7, 1.0e8, 1.0e12] {
    let fit = whittaker(y, w, lambda)
    assert_eq(fit, y)
    assert_eq(whittaker_objective(y, fit, w, lambda), 0.0)
    fit[0] = 99.0
    assert_eq(y[0], 1.0)
  }
}

///|
test "chord removal cancels a flat band exactly but not a weak peak" {
  let blank = spectrum([0.0, 1.0, 3.0], [60000.0, 60000.0, 60000.0])
  let bg = integrate_band(blank, 0.0, 3.0, remove_chord=true)
  assert_eq(bg.area, 0.0)
  let y = blank.values()
  y[1] = y[1] + 1.0e-9
  let peak = integrate_band(blank.with_values(y), 0.0, 3.0, remove_chord=true)
  assert_eq(peak.area, (y[1] - y[0]) * 1.5)
  assert_eq(band_ratio(peak, peak), 1.0)
  assert_true(
    try {
      ignore(band_ratio(peak, bg))
      false
    } catch {
      Numerical(_) => true
      err => raise err
    },
  )
}

///|
test "AsLS keeps exact affine inputs independent of length" {
  for n in [5, 7, 11, 21, 101] {
    let grid = regular_axis(0.0, (n - 1).to_double(), n)
    for y in [Array::make(n, 1.0), grid.map(fn(t) { t + 1.0 })] {
      let a = asls(spectrum(grid, y))
      assert_true(a.converged)
      assert_eq(a.corrected, Array::make(n, 0.0))
    }
  }
}

///|
test "subnormal vectors retain unit length and direction" {
  let s = spectrum([0.0, 1.0, 2.0], [1.0, 1.0, 1.0])
  for scale in [1.0e-323, 1.0e-180, 1.0, 1.0e99] {
    let small = s.with_values(Array::make(3, scale))
    assert_true(
      (root_mean_square(unit_vector(small).values()) * 3.0.sqrt() - 1.0).abs() <
      1.0e-14,
    )
    assert_true(spectral_angle(small, s) < 1.0e-14)
  }
}

///|
test "Whittaker agrees with the rank-one solution even when the penalty dominates" {
  let y = [0.0, 1.0, 0.0]
  for
    w in [[1.0e-8, 1.0e-8, 1.0e-8], [1.0e-8, 1.0e8, 1.0e-8], [0.1, 1.0e-8, 5.0]] {
    for lambda in [1.0, 4.0e7, 1.0e12] {
      // D has a single row. Solve its scalar normal equation for the residual.
      let k = 2.0 / (1.0 / lambda + 1.0 / w[0] + 4.0 / w[1] + 1.0 / w[2])
      let expected = [k / w[0], 1.0 - 2.0 * k / w[1], k / w[2]]
      let fit = whittaker(y, w, lambda)
      for i in 0..<3 {
        assert_true((fit[i] - expected[i]).abs() < 1.0e-11)
      }
    }
  }
  let peak = whittaker([0.0, 0.0, 1.0, 0.0, 0.0], Array::make(5, 1.0e-8), 4.0e7)
  for v in peak {
    assert_true((v - 0.2).abs() < 1.0e-12)
  }
}

///|
test "SNV preserves its mean and sample variance at very different intensity scales" {
  for
    y in [
      [0.0, 0.125, 0.125],
      [1.0e10, 1.0e10 + 0.125, 1.0e10 + 0.125],
      [0.0, 1.0e-323, 1.0e-323],
      [-1.0e100, 1.0e100, 1.0e100],
    ] {
    let r = snv(spectrum([0.0, 1.0, 2.0], y)).values()
    assert_true(mean(r).abs() < 1.0e-14)
    assert_true((sample_deviation(r) - 1.0).abs() < 1.0e-14)
  }
}

///|
test "SNIP preserves unclipped counts exactly, including tiny signals" {
  let x = regular_axis(0.0, 10.0, 11)
  for v in [0.1, 60000.0, 1.0e-20] {
    let y = Array::make(11, v)
    let fit = snip(spectrum(x, y), half_window=3, count_transform=true)
    assert_eq(fit.corrected, Array::make(11, 0.0))
    y[5] = v * 2.0
    let peak = snip(spectrum(x, y), half_window=3, count_transform=true)
    assert_true((peak.corrected[5] / v - 1.0).abs() < 1.0e-13)
    for i in 0..<11 {
      if i != 5 {
        assert_eq(peak.corrected[i], 0.0)
      }
    }
  }
}

///|
test "second derivatives cannot introduce peaks on an affine ramp" {
  let x = regular_axis(0.0, 10.0, 11)
  let line = spectrum(x, x.map(fn(t) { 1.0 + t }))
  for degree in [2, 3, 4] {
    let d = local_polynomial(line, window=7, degree~, derivative=2)
    assert_eq(d.values(), Array::make(11, 0.0))
  }
}

///|
test "scalar and batch interpolation retain a small distance to the right endpoint" {
  let s = spectrum([-1.0e16, 0.0, 1.0], [1.0e16, 0.0, 1.0])
  assert_eq(interpolate(s, -1.0), 1.0)
  assert_eq(resample(s, [-2.0, -1.0, 0.0]).values(), [2.0, 1.0, 0.0])
}

///|
test "integer collinear samples have zero chord area at non-binary fractions" {
  let x = [0.0, 1.0, 49.0]
  let s = spectrum(x, x.map(fn(t) { 100.0 - 60000.0 * t }))
  assert_eq(integrate_band(s, 0.0, 49.0, remove_chord=true).area, 0.0)
}

///|
test "replayed alignment and second derivative preserve an exact integer line" {
  let x = [0.0, 1.0, 26.0]
  let s = spectrum(x, x.map(fn(t) { 100.0 - 60000.0 * t }))
  let grid = regular_axis(0.0, 26.0, 27)
  let flow = pipeline([Resample(grid), LocalPolynomial(3, 2, 2)])
  assert_eq(
    pipeline_from_json(flow.to_json()).run(s).spectrum.values(),
    Array::make(27, 0.0),
  )
}

///|
test "arPLS convergence ignores a representable linear trend as well as a DC shift" {
  let x = regular_axis(0.0, 6.0, 7)
  let y = [0.0, 0.125, 0.0, 0.5, 0.0, 0.0625, 0.0]
  let options = iteration_options(lambda=1.0, max_iterations=1)
  let reference = arpls(spectrum(x, y), options~)
  for slope in [-1.0e14, 5.0e13, 1.0e14] {
    let v = Array::makei(7, fn(i) { y[i] + x[i] * slope })
    let actual = arpls(spectrum(x, v), options~)
    assert_false(actual.converged)
    assert_eq(actual.relative_change, reference.relative_change)
    assert_eq(actual.corrected, reference.corrected)
  }
}
