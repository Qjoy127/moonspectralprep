///|
test "arpls handles affine signal and bounded iterations" {
  let x = Array::makei(31, fn(i) { i.to_double() })
  let affine = x.map(fn(v) { 2.0 + 0.3 * v })
  let exact = arpls(
    spectrum(x, affine),
    options=iteration_options(lambda=100.0),
  )
  assert_true(exact.converged)
  assert_true(root_mean_square(exact.corrected) < 1.0e-9)
  let y = Array::makei(31, fn(i) {
    let t = i.to_double() - 15.0
    3.0 +
    0.05 * i.to_double() +
    8.0 * @math.exp(-t * t / 4.0) +
    0.03 * @math.sin(i.to_double())
  })
  let result = arpls(
    spectrum(x, y),
    options=iteration_options(lambda=100.0, max_iterations=100),
  )
  assert_true(result.corrected[15] > 7.0)
  assert_true(result.iterations <= 100)
  for w in result.weights {
    assert_true(w >= 1.0e-8 && w <= 1.0)
  }
  assert_true(
    relative_rms(whittaker(y, result.weights, 100.0), result.baseline) < 1.0e-14,
  )
}

///|
test "arPLS cannot converge on a single mirrored negative pair" {
  for n in [4, 5, 6, 7, 8, 9, 10, 11, 15, 21, 31] {
    let x = regular_axis(0.0, (n - 1).to_double(), n)
    for drift in [0.0, 0.25] {
      let y = Array::makei(n, fn(i) {
        drift * i.to_double() + (if i == 0 || i == n - 1 { 0.0 } else { 1.0 })
      })
      let s = spectrum(x, y)
      let result = arpls(s)
      assert_false(result.converged)
      assert_eq(result.iterations, 1)
      assert_eq(result.corrected[0], result.corrected[n - 1])
      assert_true(
        try {
          ignore(pipeline([Arpls(iteration_options())]).run(s))
          false
        } catch {
          Numerical(_) => true
          err => raise err
        },
      )
    }
  }
  let s = spectrum([0.0, 1.0, 2.0, 3.0], [0.0, 1.0, 1.0, 0.0])
  for lambda in [0.001, 1.0, 9999.0, 10000.0, 10001.0, 1.0e7] {
    let r = arpls(s, options=iteration_options(lambda~))
    assert_false(r.converged)
    assert_true((r.corrected[1] - lambda / (1.0 + 2.0 * lambda)).abs() < 1.0e-9)
  }
}

///|
test "arPLS still updates on genuine negative spread with and without symmetry" {
  let opts = iteration_options(max_iterations=1)
  for y in [[0.0, 1.0, 1.01, 0.0], [0.0, 0.1, 1.0, 0.1, 0.0]] {
    let x = regular_axis(0.0, (y.length() - 1).to_double(), y.length())
    let r = arpls(spectrum(x, y), options=opts)
    assert_true(r.relative_change > 0.0 && r.relative_change < 1.0)
  }
}

///|
test "arPLS excludes numerical zero and detects equal negatives without symmetry" {
  // Construct y = (I + lambda D2' D2) z so the first solution and
  // residual are known independently of the factorization.
  for
    (z, r) in [
      ([0.0, 1.0, 1.0, 0.0, -1.0], [-1.0, 1.0, 1.0, -1.0, 0.0]),
      ([0.0, 0.0, -3.0, -5.0, -5.0], [-3.0, 7.0, -3.0, -3.0, 2.0]),
      ([0.0, 0.0, 1.0, 2.0], [1.0, -2.0, 1.0, 0.0]),
    ] {
    let x = regular_axis(0.0, (z.length() - 1).to_double(), z.length())
    for lambda in [0.0009765625, 0.5, 1.0, 1000.0, 10000.0, 1.0e6, 1.0e7] {
      let y = Array::makei(z.length(), fn(i) { z[i] + lambda * r[i] })
      let s = spectrum(x, y)
      let options = iteration_options(lambda~)
      let a = arpls(s, options~)
      assert_false(a.converged)
      assert_eq(a.iterations, 1)
      assert_eq(a.relative_change, 1.0)
      assert_true(
        try {
          ignore(pipeline([Arpls(options)]).run(s))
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
test "strict arPLS rejects equal endpoint residuals on asymmetric six-channel data" {
  let s = spectrum(regular_axis(0.0, 5.0, 6), [
    0.0, 816.0, 1126.0, 826.0, 917.0, 2.0,
  ])
  let options = iteration_options(lambda=100.0)
  let r = arpls(s, options~)
  assert_false(r.converged)
  assert_eq(r.iterations, 1)
  assert_eq(r.corrected, [-600.0, 200.0, 500.0, 200.0, 300.0, -600.0])
  let flow = pipeline([Arpls(options)])
  for p in [flow, pipeline_from_json(flow.to_json())] {
    assert_true(
      try {
        ignore(p.run(s))
        false
      } catch {
        Numerical(_) => true
        err => raise err
      },
    )
  }
  // A real, small perturbation must survive the refinement trigger.
  let y = s.values()
  y[2] = y[2] + 1.0e-6
  let varied = arpls(s.with_values(y), options~)
  assert_true(varied.converged)
}

///|
// Reference: solve the pentadiagonal system on y-100 in 150-digit decimal
// arithmetic. Tiny oscillatory tails change the number of observations,
// even though their magnitudes have no visible effect on the mean sum.
test "arPLS counts genuine negative tails before admitting a strict pipeline" {
  let y = Array::make(501, 100.0)
  y[250] = 116.0
  y[290] = 101.25
  let s = spectrum(regular_axis(0.0, 500.0, 501), y)
  let options = iteration_options(
    lambda=10.01,
    max_iterations=1,
    tolerance=0.05,
  )
  let a = arpls(s, options~)
  assert_true((a.relative_change - 0.05993426336643552).abs() < 1.0e-13)
  assert_eq(a.corrected.filter(fn(v) { v < 0.0 }).length(), 254)
  assert_false(a.converged)
  let flow = pipeline([Arpls(options)])
  for p in [flow, pipeline_from_json(flow.to_json())] {
    assert_true(
      try {
        ignore(p.run(s))
        false
      } catch {
        Numerical(_) => true
        err => raise err
      },
    )
  }
  let allowed = arpls(
    s,
    options=iteration_options(lambda=10.01, max_iterations=1, tolerance=0.06),
  )
  assert_true(allowed.converged)
}

///|
test "both weighting rules resolve oscillations below a fixed residual grid" {
  let y = Array::make(1001, 100.0)
  y[500] = 116.0
  y[540] = 101.25
  let s = spectrum(regular_axis(0.0, 1000.0, 1001), y)
  let options = iteration_options(lambda=1.3, max_iterations=1, tolerance=0.65)
  let a = asls(s, options~)
  assert_true((a.relative_change - 0.6997217229088215).abs() < 1.0e-13)
  assert_false(a.converged)
  assert_eq(a.corrected.filter(fn(v) { v > 0.0 }).length(), 500)
  let b = arpls(s, options~)
  assert_eq(b.corrected.filter(fn(v) { v < 0.0 }).length(), 501)
  assert_true((b.relative_change - 0.044909404221899575).abs() < 1.0e-13)
  assert_eq(a.corrected, b.corrected)
}

///|
// The exact residual has 2047 positive and 2050 negative entries. Some
// are too small for even a subnormal Double, but they still carry a sign.
test "long blank tails retain the sign used in both reweighting rules" {
  let y = Array::make(4097, 100.0)
  y[2048] = 116.0
  y[2088] = 100.5
  let s = spectrum(regular_axis(0.0, 4096.0, 4097), y)
  let opts = iteration_options(lambda=1.0, max_iterations=1, tolerance=0.5)
  let adaptive = iteration_options(
    lambda=1.0,
    max_iterations=1,
    tolerance=0.025,
  )
  let a = asls(s, options=opts)
  let b = arpls(s, options=adaptive)
  assert_false(a.converged)
  assert_false(b.converged)
  assert_true((a.relative_change - 0.6998151190698095).abs() < 1.0e-13)
  assert_true((b.relative_change - 0.026260276868906657).abs() < 1.0e-13)
  assert_eq(a.corrected[0], 0.0)
  assert_eq(b.corrected[4096], 0.0)
  for flow in [pipeline([Arpls(adaptive)]), pipeline([Asls(0.01, opts)])] {
    for p in [flow, pipeline_from_json(flow.to_json())] {
      assert_true(
        try {
          ignore(p.run(s))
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
test "an antisymmetric signal has no central residual in either direction" {
  let x = regular_axis(0.0, 512.0, 513)
  for direction in [1.0, -1.0] {
    let y = Array::makei(513, fn(i) {
      let a = if i % 2 == 0 { direction } else { -direction }
      if i == 256 {
        100.0
      } else if i < 256 {
        100.0 + a
      } else {
        100.0 - a
      }
    })
    let s = spectrum(x, y)
    let options = iteration_options(max_iterations=1, tolerance=0.05)
    let a = arpls(s, options~)
    assert_false(a.converged)
    assert_true((a.relative_change - 0.09966048).abs() < 1.0e-8)
    assert_eq(a.corrected[256], 0.0)
    let normal = arpls(s, options=iteration_options(tolerance=0.05))
    assert_true(normal.converged)
    assert_eq(normal.iterations, 4)
    let b = asls(s, options=iteration_options(max_iterations=1, tolerance=0.7))
    assert_true(b.converged)
    assert_true((b.relative_change - 0.69938890).abs() < 1.0e-8)
    let c = asls(s, options=iteration_options(max_iterations=2))
    assert_eq(c.weights[256], 0.99)
    let flow = pipeline([Arpls(options)])
    for p in [flow, pipeline_from_json(flow.to_json())] {
      assert_true(
        try {
          ignore(p.run(s))
          false
        } catch {
          Numerical(_) => true
          err => raise err
        },
      )
    }
    y[256] = 100.00000000000001
    let perturbed = asls(
      s.with_values(y),
      options=iteration_options(max_iterations=2),
    )
    assert_eq(perturbed.weights[256], 0.01)
  }
}

///|
// The first sample is an exact contact even without reflection symmetry.
// With lambda=1 the baseline is z/3, not recoverable by dyadic rounding.
test "nondyadic boundary contacts are not oscillatory tails" {
  let cycle = [0.0, 1.0, 2.0, 2.0, 1.0, 0.0, 2.0, 1.0, 1.0, 2.0]
  let z = Array::makei(515, fn(i) { cycle[i % 10] })
  let r = Array::make(515, 0.0)
  for i in 0..<513 {
    let d = z[i] - 2.0 * z[i + 1] + z[i + 2]
    r[i] = r[i] + d
    r[i + 1] = r[i + 1] - 2.0 * d
    r[i + 2] = r[i + 2] + d
  }
  assert_eq(r[0], 0.0)
  let x = regular_axis(0.0, 514.0, 515)
  for reverse in [true, false] {
    let y = Array::makei(515, fn(i) {
      let j = if reverse { 514 - i } else { i }
      (z[j] + r[j]) / 3.0
    })
    let s = spectrum(x, y)
    let a = asls(s, options=iteration_options(lambda=1.0, max_iterations=2))
    let b = arpls(s, options=iteration_options(lambda=1.0, max_iterations=1))
    let negative = r.filter(fn(v) { v < 0.0 }).map(fn(v) { v / 3.0 })
    let deviation = sample_deviation(negative)
    let threshold = 2.0 * deviation - mean(negative)
    let expected = r.map(fn(v) {
      1.0 / (1.0 + @math.exp(2.0 * (v / 3.0 - threshold) / deviation))
    })
    assert_true(
      (b.relative_change - relative_difference(expected, Array::make(515, 1.0))).abs() <
      1.0e-13,
    )
    for i in 0..<515 {
      let j = if reverse { 514 - i } else { i }
      assert_eq(a.weights[i], if r[j] > 0.0 { 0.01 } else { 0.99 })
      assert_eq(b.corrected[i], r[j] / 3.0)
    }
  }
}

///|
test "arPLS distinguishes vanished residual magnitude from an exact line" {
  let x = regular_axis(0.0, 3.0, 4)
  for lambda in [1.0e-250, 1.0e-310] {
    let options = iteration_options(lambda~, max_iterations=1)
    for h in [1.0e-80, 1.0e-95, 1.0e-200] {
      let s = spectrum(x, [0.0, h, h, 0.0])
      let r = arpls(s, options~)
      assert_false(r.converged)
      assert_eq(r.corrected, [0.0, 0.0, 0.0, 0.0])
      assert_eq(r.relative_change, 1.0)
      expect_degenerate(s, [Arpls(options)])
      assert_true(arpls(s.with_values([h, h, h, h]), options~).converged)
    }
  }
}

///|
test "arPLS updates from relative residuals when absolute units underflow" {
  for n in [4, 12, 53] {
    let x = regular_axis(0.0, (n - 1).to_double(), n)
    let y = Array::makei(n, fn(i) { if i % 2 == 0 { 1.0 } else { 0.0 } })
    let s = spectrum(x, y)
    for lambda in [1.0e-250, 1.0e-310] {
      let options = iteration_options(lambda~, max_iterations=1)
      let r = arpls(s.with_values(y.map(fn(v) { v * 1.0e60 })), options~)
      assert_true(r.relative_change > 0.0 && r.relative_change < 1.0)
      let tiny = arpls(s.with_values(y.map(fn(v) { v * 1.0e-80 })), options~)
      assert_true((tiny.relative_change - r.relative_change).abs() < 1.0e-14)
      assert_eq(tiny.converged, r.converged)
    }
  }
}
