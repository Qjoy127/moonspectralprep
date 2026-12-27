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

///|
test "equivalent fractional and percent transmissions keep their linear absorbance" {
  let x = [400.0, 401.0, 402.0]
  for t in [[1.0, 0.5, 0.25], [0.5625, 0.75, 1.0], [0.125, 0.25, 0.5]] {
    let reference = absorbance(spectrum(x, t))
    for percent in [true, false] {
      let scale = if percent { 100.0 } else { 1.0 }
      let s = spectrum(x, t.map(fn(v) { v * scale }))
      let step = Absorbance(percent)
      assert_eq(absorbance(s, percent~).values(), reference.values())
      expect_degenerate(s, [step, LocalPolynomial(3, 2, 1), RangeNormalize])
      let p = pipeline([step, Arpls(iteration_options())])
      for flow in [p, pipeline_from_json(p.to_json())] {
        assert_eq(flow.run(s).spectrum.values(), [0.0, 0.0, 0.0])
      }
    }
  }
}

///|
test "absorbance distinguishes geometric subranges from a real one-ulp change" {
  let x = regular_axis(0.0, 7.0, 8)
  let t = [0.21, 1.0, 0.75, 0.5625, 0.421875, 0.31640625, 0.2373046875, 0.4]
  let s = spectrum(x, t)
  expect_degenerate(s, [
    Absorbance(false),
    Crop(1.0, 6.0),
    LocalPolynomial(3, 2, 1),
    RangeNormalize,
  ])
  assert_eq(
    integrate_band(absorbance(s), 1.0, 6.0, remove_chord=true).area,
    0.0,
  )
  t[5] = (t[5].reinterpret_as_uint64() - 1UL).reinterpret_as_double()
  let changed = absorbance(spectrum(x, t))
  assert_true(integrate_band(changed, 1.0, 6.0, remove_chord=true).area > 0.0)
}

///|
test "absorbance preserves exactly linear physical slopes after skipping channels" {
  let x = [400.0, 401.0, 403.0, 404.0, 406.0]
  for percent in [true, false] {
    let scale = if percent { 100.0 } else { 1.0 }
    let t = [1.0, 0.5, 0.125, 0.0625, 0.015625].map(fn(v) { v * scale })
    let s = spectrum(x, t)
    let step = Absorbance(percent)
    expect_degenerate(s, [step, LocalPolynomial(3, 2, 2), RangeNormalize])
    expect_degenerate(s, [step, LocalPolynomial(3, 2, 1), RangeNormalize])
    let a = absorbance(s, percent~)
    assert_eq(integrate_band(a, 400.0, 406.0, remove_chord=true).area, 0.0)
    let dense = spectrum(regular_axis(400.0, 406.0, 7), [
      1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625,
    ])
    assert_eq(resample(absorbance(dense), x).values(), a.values())
    t[2] = (t[2].reinterpret_as_uint64() - 1UL).reinterpret_as_double()
    let changed = absorbance(spectrum(x, t), percent~)
    assert_true(
      integrate_band(changed, 400.0, 406.0, remove_chord=true).area > 0.0,
    )
    ignore(
      range_normalize(
        local_polynomial(changed, window=3, degree=2, derivative=2),
      ),
    )
  }
}

///|
test "absorbance respects nonbinary ratios and both index and physical straight sections" {
  let x = [-3.0, -2.5, -1.75, -1.5, -0.5]
  for
    t in [
      [1.0, 0.5625, 0.2373046875, 0.177978515625, 0.05631351470947265625],
      [
        0.05631351470947265625, 0.1001129150390625, 0.2373046875, 0.31640625, 1.0,
      ],
    ] {
    let a = absorbance(spectrum(x, t))
    assert_eq(integrate_band(a, -3.0, -0.5, remove_chord=true).area, 0.0)
    expect_degenerate(a, [LocalPolynomial(3, 2, 2), RangeNormalize])
  }
  let split = absorbance(
    spectrum([0.0, 1.0, 3.0, 9.0, 13.0], [1.0, 0.5, 0.25, 0.03125, 0.0078125]),
  )
  assert_true(arpls(crop(split, 0.0, 3.0)).converged)
  assert_eq(integrate_band(split, 1.0, 13.0, remove_chord=true).area, 0.0)
}

///|
test "absorbance of exact quadratic powers has no peak under a background mask" {
  let x = regular_axis(400.0, 404.0, 5)
  let mask = [true, true, false, true, true]
  for factor in [0.5, 0.75, 0.625, 0.875] {
    let inner = factor * factor
    let edge = inner * inner * inner * inner
    for peak in [1.0, 0.8125] {
      for percent in [true, false] {
        let scale = if percent { 100.0 } else { 1.0 }
        let t = [edge, inner, 1.0, inner, edge].map(fn(v) { v * peak * scale })
        let s = spectrum(x, t)
        let step = Absorbance(percent)
        expect_degenerate(s, [step, PolynomialBaseline(mask, 2), RangeNormalize])
        expect_degenerate(s, [step, LocalPolynomial(3, 2, 2), RangeNormalize])
        let a = absorbance(s, percent~)
        assert_true(
          masked_polynomial_baseline(a, mask, degree=2).corrected.all(fn(v) {
            v == 0.0
          }),
        )
        t[2] = (t[2].reinterpret_as_uint64() - 1UL).reinterpret_as_double()
        let changed = absorbance(spectrum(x, t), percent~)
        assert_true(
          masked_polynomial_baseline(changed, mask, degree=2).corrected[2] > 0.0,
        )
      }
    }
  }
}

///|
test "a valid calibrated full scale uses the public physical domain" {
  let s = spectrum([400.0, 401.0, 402.0], [100.0, 50.0, 25.0])
  let converted = affine_intensity(s, 0.01, 0.0)
  assert_eq(converted.values(), [1.0, 0.5, 0.25])
  let p = pipeline([Affine(0.01, 0.0), Absorbance(false)])
  for flow in [p, pipeline_from_json(p.to_json())] {
    assert_eq(
      flow.run(s).spectrum.values(),
      absorbance(s, percent=true).values(),
    )
  }
  expect_degenerate(s, [
    Affine(0.01, 0.0),
    Absorbance(false),
    LocalPolynomial(3, 2, 1),
    RangeNormalize,
  ])
  let bad = (1.0.reinterpret_as_uint64() + 1UL).reinterpret_as_double()
  assert_true(
    try {
      ignore(absorbance(s.with_values([bad, 0.5, 0.25])))
      false
    } catch {
      Invalid(_) => true
      e => raise e
    },
  )
}

///|
test "unrelated optical channels cannot change a masked quadratic after cropping" {
  let mask = [true, true, false, true, true]
  for offset in [0, 17, 80] {
    let x = regular_axis(
      400.0 - offset.to_double(),
      484.0 - offset.to_double(),
      85,
    )
    for ratio in [0.75, 0.703125, 0.953125] {
      let inner = ratio * ratio
      let edge = inner * inner * inner * inner
      let segment = [edge, inner, 1.0, inner, edge]
      let raw = Array::makei(85, fn(i) {
        if i >= offset && i < offset + 5 {
          segment[i - offset]
        } else {
          (2 * i + 1).to_double() / 256.0
        }
      })
      let s = spectrum(x, raw)
      let steps = [
        Absorbance(false),
        Crop(400.0, 404.0),
        PolynomialBaseline(mask, 2),
        RangeNormalize,
      ]
      expect_degenerate(s, steps)
      let band = crop(absorbance(s), 400.0, 404.0)
      assert_eq(band.values(), absorbance(crop(s, 400.0, 404.0)).values())
      assert_true(
        masked_polynomial_baseline(band, mask, degree=2).corrected.all(fn(v) {
          v == 0.0
        }),
      )
      raw[offset + 2] = (1.0.reinterpret_as_uint64() - 1UL).reinterpret_as_double()
      assert_eq(pipeline(steps).run(spectrum(x, raw)).spectrum.values()[2], 1.0)
    }
  }
}

///|
test "out-of-band calibrated full scale cannot break a geometric region" {
  let x = regular_axis(400.0, 404.0, 5)
  for top in [100.0, 99.0] {
    let s = spectrum(x, [top, 64.0, 48.0, 36.0, 27.0])
    let mask = [true, false, false, true]
    expect_degenerate(s, [
      Affine(0.01, 0.0),
      Absorbance(false),
      Crop(401.0, 404.0),
      PolynomialBaseline(mask, 1),
      RangeNormalize,
    ])
    let a = absorbance(affine_intensity(s, 0.01, 0.0))
    assert_eq(integrate_band(a, 401.0, 404.0, remove_chord=true).area, 0.0)
    let weak = (48.0.reinterpret_as_uint64() - 1UL).reinterpret_as_double()
    let changed = absorbance(
      affine_intensity(s.with_values([top, 64.0, weak, 36.0, 27.0]), 0.01, 0.0),
    )
    assert_true(
      integrate_band(changed, 401.0, 404.0, remove_chord=true).area > 0.0,
    )
  }
}

///|
test "inverse optical conversions preserve a linear blank without reviving changed data" {
  let x = regular_axis(400.0, 404.0, 5)
  let s = spectrum(x, [0.0, 0.25, 0.5, 0.75, 1.0])
  for per in [true, false] {
    expect_degenerate(s, [
      Transmittance(per),
      Absorbance(per),
      LocalPolynomial(3, 2, 2),
      Snv,
    ])
    expect_degenerate(s, [
      Transmittance(per),
      Crop(401.0, 404.0),
      Absorbance(per),
      LocalPolynomial(3, 2, 1),
      RangeNormalize,
    ])
    let t = transmittance(s, percent=per)
    assert_eq(absorbance(t, percent=per).values(), s.values())
    let y = t.values()
    y[2] = y[1]
    assert_eq(
      absorbance(t.with_values(y), percent=per).values()[2],
      absorbance(spectrum(x, y), percent=per).values()[1],
    )
    let interpolated = resample(t, [400.0, 400.5, 401.0])
    assert_true(absorbance(interpolated, percent=per).values()[1] < 0.125)
    let w = (0.5.reinterpret_as_uint64() + 1UL).reinterpret_as_double()
    let a = s.with_values([0.0, 0.25, w, 0.75, 1.0])
    let restored = absorbance(transmittance(a, percent=per), percent=per)
    assert_true(
      integrate_band(restored, 400.0, 404.0, remove_chord=true).area > 0.0,
    )
  }
}

///|
test "absorbance then transmission preserves linear samples and explicit output units" {
  let x = regular_axis(400.0, 404.0, 5)
  let y = [1.0, 0.8125, 0.625, 0.4375, 0.25]
  for per in [false, true] {
    let s = spectrum(x, y.map(fn(v) { if per { 100.0 * v } else { v } }))
    for output in [false, true] {
      let restored = transmittance(absorbance(s, percent=per), percent=output)
      assert_eq(
        restored.values(),
        y.map(fn(v) { if output { 100.0 * v } else { v } }),
      )
      expect_degenerate(s, [
        Absorbance(per),
        Transmittance(output),
        LocalPolynomial(3, 2, 1),
        RangeNormalize,
      ])
    }
  }
}

///|
test "a median or uniform transmission gain preserves a linear absorbance blank" {
  let x = regular_axis(400.0, 408.0, 9)
  let s = spectrum(x, Array::makei(9, fn(i) { 2.0 + 0.25 * i.to_double() }))
  for per in [true, false] {
    for
      op in [
        Median(3),
        Affine(0.5, 0.0),
        Affine(if per { 0.01 } else { 100.0 }, 0.0),
      ] {
      let changed = match op {
        Affine(g, _) => g != 0.5
        _ => false
      }
      expect_degenerate(s, [
        Transmittance(per),
        op,
        Absorbance(if changed { !per } else { per }),
        Crop(401.0, 407.0),
        LocalPolynomial(3, 2, 2),
        Snv,
      ])
    }
    let t = transmittance(s, percent=per)
    let gain = absorbance(affine_intensity(t, 0.5, 0.0), percent=per)
    assert_true((gain.values()[2] - 2.8010299956639813).abs() < 1.0e-14)
    let offset = affine_intensity(t, 0.5, 0.02)
    assert_true(
      (absorbance(offset, percent=per).values()[2] -
      absorbance(spectrum(x, offset.values()), percent=per).values()[2]).abs() <
      1.0e-14,
    )
  }
}

///|
test "a median or constant absorbance shift preserves a linear transmission blank" {
  let x = regular_axis(400.0, 408.0, 9)
  for per in [true, false] {
    let s = spectrum(
      x,
      Array::makei(9, fn(i) {
        (1.0 - i.to_double() / 16.0) * (if per { 100.0 } else { 1.0 })
      }),
    )
    for op in [Median(3), Affine(1.0, 2.0), Affine(1.0, 0.25)] {
      expect_degenerate(s, [
        Absorbance(per),
        op,
        Transmittance(per),
        Crop(401.0, 407.0),
        LocalPolynomial(3, 2, 2),
        Snv,
      ])
    }
    let a = absorbance(s, percent=per)
    let shifted = transmittance(affine_intensity(a, 1.0, 2.0), percent=per)
    assert_true((shifted.values()[2] - s.values()[2] / 100.0).abs() < 1.0e-14)
    assert_true(
      try {
        ignore(transmittance(affine_intensity(a, 1.0, -0.5), percent=per))
        false
      } catch {
        Invalid(_) => true
        e => raise e
      },
    )
    assert_true(
      try {
        ignore(transmittance(affine_intensity(a, 1.0, 400.0), percent=per))
        false
      } catch {
        Numerical(_) => true
        e => raise e
      },
    )
  }
}

///|
test "recovered full transmission remains admissible in the other unit" {
  let s = spectrum([400.0, 401.0, 402.0], [7000.0, 3500.0, 1750.0])
  for per in [false, true] {
    let scale = if per { 100.0 / 7000.0 } else { 1.0 / 7000.0 }
    let steps = [Affine(scale, 0.0), Absorbance(per), Transmittance(!per)]
    let p = pipeline(steps)
    for q in [p, pipeline_from_json(p.to_json())] {
      let t = q.run(s).spectrum
      assert_eq(
        t.values(),
        if per {
          [1.0, 0.5, 0.25]
        } else {
          [100.0, 50.0, 25.0]
        },
      )
      assert_eq(
        absorbance(t, percent=!per).values(),
        absorbance(s.with_values([1.0, 0.5, 0.25])).values(),
      )
    }
    steps.push(Absorbance(!per))
    ignore(pipeline_from_json(pipeline(steps).to_json()).run(s))
  }
}

///|
test "interpolatory smoothing does not erase exact inverse information" {
  let x = regular_axis(400.0, 404.0, 5)
  let s = spectrum(x, [0.0, 0.25, 0.5, 0.75, 1.0])
  let mask = [true, false, false, false, true]
  for per in [true, false] {
    for size in [3, 5] {
      expect_degenerate(s, [
        Transmittance(per),
        LocalPolynomial(size, size - 1, 0),
        Absorbance(per),
        PolynomialBaseline(mask, 1),
        RangeNormalize,
      ])
    }
    let smoothed = local_polynomial(
      transmittance(s, percent=per),
      window=3,
      degree=1,
    )
    assert_true(absorbance(smoothed, percent=per).values()[1] < 0.25)
  }
}

///|
test "only the newly interpolated channels lose their optical inverse" {
  let x = regular_axis(400.0, 408.0, 9)
  let a = spectrum(x, Array::makei(9, fn(i) { 2.0 + 0.25 * i.to_double() }))
  let t = spectrum(x, Array::makei(9, fn(i) { 1.0 - i.to_double() / 16.0 }))
  for per in [false, true] {
    expect_degenerate(a, [
      Transmittance(per),
      Crop(400.5, 407.5),
      Absorbance(per),
      Crop(401.0, 407.0),
      LocalPolynomial(3, 2, 2),
      Snv,
    ])
    expect_degenerate(t, [
      Absorbance(false),
      Crop(400.5, 407.5),
      Transmittance(per),
      Crop(401.0, 407.0),
      LocalPolynomial(3, 2, 2),
      Snv,
    ])
    let w = transmittance(crop(absorbance(t), 400.5, 407.5), percent=per)
    let k = if per { 100.0 } else { 1.0 }
    assert_true((w.values()[0] - k * 0.9375.sqrt()).abs() < 1.0e-12)
    assert_eq(w.values()[1], 0.9375 * k)
  }
}

///|
test "new samples on flat optical segments keep the same inverse as their neighbours" {
  let x = regular_axis(400.0, 404.0, 5)
  let blank = spectrum(x, Array::make(5, 0.25))
  for per in [false, true] {
    for step in [LocalPolynomial(3, 2, 1), Asls(0.05, iteration_options())] {
      expect_degenerate(blank, [
        Transmittance(per),
        Crop(400.5, 403.5),
        Absorbance(per),
        step,
        RangeNormalize,
      ])
    }
    let x2 = regular_axis(399.0, 405.0, 7)
    let plateau = spectrum(x2, [0.125, 0.25, 0.25, 0.25, 0.25, 0.25, 0.5])
    let axis = [399.5, 400.0, 400.25, 401.0, 402.5, 403.0, 404.0, 404.5]
    for back in [true, false] {
      let first = if back { Absorbance(per) } else { Transmittance(per) }
      let last = if back { Transmittance(per) } else { Absorbance(per) }
      expect_degenerate(plateau, [
        first,
        Resample(axis),
        last,
        Crop(400.0, 404.0),
        LocalPolynomial(3, 2, 1),
        RangeNormalize,
      ])
      let out = pipeline([first, Resample(axis), last]).run(plateau).spectrum
      assert_true(out.values()[0] < 0.25 && out.values()[7] > 0.25)
      assert_eq(integrate_band(out, 400.0, 404.0, remove_chord=true).area, 0.0)
    }
  }
}

///|
test "transmission gain across units keeps the full scale anchor and adjacent slope" {
  let x = regular_axis(400.0, 406.0, 7)
  for (start, gain) in [(1.0, 0.1), (2.0, 1.0), (3.0, 10.0), (4.0, 100.0)] {
    let y = Array::makei(7, fn(i) { start + 0.25 * i.to_double() })
    let s = spectrum(x, y)
    let steps = [Transmittance(true), Affine(gain, 0.0), Absorbance(false)]
    let p = pipeline(steps)
    for q in [p, pipeline_from_json(p.to_json())] {
      assert_eq(q.run(s).spectrum.values(), [
        0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5,
      ])
    }
    steps.push(LocalPolynomial(3, 2, 2))
    steps.push(Snv)
    expect_degenerate(s, steps)
    y[3] = (y[3].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
    ignore(pipeline(steps).run(spectrum(x, y)))
  }
}

///|
test "absorbance multiplier preserves a pure polynomial transmission background" {
  let x = regular_axis(400.0, 406.0, 7)
  for per in [false, true] {
    let unit = if per { 100.0 } else { 1.0 }
    let y = Array::makei(7, fn(i) { (7 - i).to_double() / 32.0 * unit })
    let s = spectrum(x, y)
    for out in [false, true] {
      for power in [2, 3, 4] {
        let steps = [
          Absorbance(per),
          Affine(power.to_double(), 0.0),
          Transmittance(out),
          PolynomialBaseline(Array::make(7, true), power),
          Snv,
        ]
        expect_degenerate(s, steps)
        let weak = s.values()
        weak[3] = (weak[3].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
        ignore(
          pipeline_from_json(pipeline(steps).to_json()).run(spectrum(x, weak)),
        )
      }
      let squared = spectrum(x, y.map(fn(v) { v * v / unit }))
      expect_degenerate(squared, [
        Absorbance(per),
        Affine(0.5, 0.25),
        Transmittance(out),
        LocalPolynomial(3, 2, 2),
        Snv,
      ])
    }
  }
}

///|
test "equal phase transmission resampling does not bend a linear absorbance trend" {
  let x = regular_axis(400.0, 405.0, 6)
  let y = [0.0, 0.25, 0.5, 0.75, 1.0, 1.25]
  let s = spectrum(x, y)
  for per in [false, true] {
    for phase in [0.5, 0.25, 0.75] {
      let axis = regular_axis(400.0 + phase, 404.0 + phase, 5)
      let steps = [Transmittance(per), Resample(axis), Absorbance(per)]
      let converted = pipeline(steps).run(s).spectrum
      let expected = 0.0 -
        @math.ln(1.0 - phase + phase * @math.pow(10.0, -0.25)) / @math.ln(10.0)
      assert_true((converted.values()[0] - expected).abs() < 1.0e-14)
      steps.push(LocalPolynomial(3, 2, 2))
      steps.push(Snv)
      expect_degenerate(s, steps)
      let weak = s.values()
      weak[2] = (weak[2].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
      ignore(pipeline(steps).run(s.with_values(weak)))
    }
    let uneven = [400.5, 401.5, 402.25, 403.5, 404.5]
    let changed = [
      Transmittance(per),
      Resample(uneven),
      Absorbance(per),
      LocalPolynomial(3, 2, 2),
      Snv,
    ]
    ignore(pipeline(changed).run(s))
  }
}

///|
test "normalizing transmission by a common norm only shifts absorbance" {
  let x = regular_axis(400.0, 404.0, 5)
  for base in [0.0, 2.0, 300.0] {
    let s = spectrum(x, Array::makei(5, fn(i) { base + 0.25 * i.to_double() }))
    for per in [false, true] {
      for out in [false, true] {
        let steps = [Transmittance(per), UnitVector, Absorbance(out)]
        let y = pipeline(steps).run(s).spectrum.values()
        let expected = 0.5 *
          @math.ln(
            1.0 + @math.pow(10.0, -0.5) + 0.1 + @math.pow(10.0, -1.5) + 0.01,
          ) /
          @math.ln(10.0)
        assert_true(
          (y[0] - expected - (if out { 2.0 } else { 0.0 })).abs() < 1.0e-13,
        )
        steps.push(LocalPolynomial(3, 2, 2))
        steps.push(Snv)
        expect_degenerate(s, steps)
        let weak = s.values()
        weak[2] = (weak[2].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
        ignore(
          pipeline_from_json(pipeline(steps).to_json()).run(s.with_values(weak)),
        )
      }
    }
  }
}

///|
test "zero-intercept scatter correction retains optical ratios but a dark offset changes them" {
  let x = regular_axis(400.0, 404.0, 5)
  let s = spectrum(x, [0.0, 0.25, 0.5, 0.75, 1.0])
  let t = transmittance(s)
  let scaled = t.with_values(t.values().map(fn(t) { 0.5 * t }))
  let model = fit_scatter([scaled, scaled])
  let exact = model.transform(t)
  assert_eq(exact.slope, 2.0)
  assert_eq(exact.intercept, 0.0)
  assert_eq(exact.residual_rms, 0.0)
  assert_eq(exact.spectrum.values(), scaled.values())
  let perturbed = scaled.values()
  perturbed[3] = (perturbed[3].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
  let distinct = scatter_reference(scaled.with_values(perturbed)).transform(t)
  assert_true(distinct.residual_rms > 0.0)
  expect_degenerate(s, [
    Transmittance(false),
    Scatter(model),
    Absorbance(false),
    LocalPolynomial(3, 2, 2),
    Snv,
  ])
  let offset = scaled.with_values(scaled.values().map(fn(v) { v + 0.125 }))
  let changed = fit_scatter([offset, offset])
  ignore(
    pipeline([
      Transmittance(false),
      Scatter(changed),
      Absorbance(false),
      LocalPolynomial(3, 2, 2),
      Snv,
    ]).run(s),
  )
}

///|
test "positive gain cannot recover information lost to quantized transmission" {
  let x = regular_axis(0.0, 2.0, 3)
  for per in [true, false] {
    let b = if per { 325.0 } else { 323.0 }
    let s = spectrum(x, [b + 0.2, b + 0.5, b + 0.2])
    let t = transmittance(s, percent=per)
    let u = 1UL.reinterpret_as_double()
    assert_eq(t.values(), [u, u, u])
    let ops = [Transmittance(per), Affine(1.0e20, 0.0), Absorbance(false)]
    let a = pipeline(ops).run(s).spectrum.values()
    assert_eq(a, [a[0], a[0], a[0]])
    assert_true((a[0] - 303.3062153431158).abs() < 1.0e-12)
    ops.push(RangeNormalize)
    expect_degenerate(s, ops)
    let signal = s.with_values([b + 0.2, b - 0.2, b + 0.2])
    ignore(pipeline(ops).run(signal))
  }
}

///|
test "an intervening dark-scale gain commits subnormal optical readings" {
  let s = spectrum([1.0, 2.0, 3.0], [303.2, 303.5, 303.2])
  let ops = [
    Transmittance(false),
    Affine(1.0e-20, 0.0),
    Affine(1.0e20, 0.0),
    Absorbance(false),
  ]
  let a = pipeline(ops).run(s).spectrum.values()
  for value in a {
    assert_true((value - 303.3062153431158).abs() < 1.0e-12)
  }
  ops.push(RangeNormalize)
  expect_degenerate(s, ops)
}

///|
test "decimal transmission of integral absorbance steps preserves affine dependence" {
  let x = [501.0, 510.0, 600.0]
  let mask = [true, false, true]
  for start in [0.0, 0.125, 1.0, 2.5, 15.0] {
    let s = spectrum(x, [start + 2.0, start + 1.0, start])
    for per in [false, true] {
      let steps = [Transmittance(per), PolynomialBaseline(mask, 1), Snv]
      expect_degenerate(s, steps)
      let t = transmittance(s, percent=per)
      let b = masked_polynomial_baseline(t, mask, degree=1)
      assert_eq(b.corrected, [0.0, 0.0, 0.0])
      for up in [false, true] {
        let y = s.values()
        let v = y[1].reinterpret_as_uint64()
        y[1] = (if up { v + 1UL } else { v - 1UL }).reinterpret_as_double()
        let out = pipeline(steps).run(s.with_values(y)).spectrum.values()
        assert_true(if up { out[1] < -1.0 } else { out[1] > 1.0 })
      }
    }
  }
}

///|
test "resampling a decadic transmission ramp does not generate curvature" {
  let x = [501.0, 510.0, 600.0]
  for per in [false, true] {
    for start in [0.0, 0.25, 1.0, 100.0] {
      let s = spectrum(x, [start + 2.0, start + 1.0, start])
      let target = [501.0, 534.0, 567.0, 600.0]
      expect_degenerate(s, [
        Transmittance(per),
        Resample(target),
        LocalPolynomial(3, 2, 2),
        Snv,
      ])
      let t = transmittance(s, percent=per)
      assert_eq(integrate_band(t, 501.0, 600.0, remove_chord=true).area, 0.0)
    }
  }
}

///|
test "a transmission crossing at a retained level cannot turn into a peak" {
  let x = [0.0, 11.0, 12.0, 13.0, 24.0]
  let target = [10.0, 12.0, 14.0]
  for start in [0.0, 0.25, 2.0, 25.0] {
    let s = spectrum(x, [start, start + 2.0, start + 1.0, start + 2.0, start])
    for per in [false, true] {
      let ops = [Transmittance(per), Resample(target), Absorbance(per)]
      let a = pipeline(ops).run(s).spectrum
      ops.push(RangeNormalize)
      expect_degenerate(s, ops)
      assert_eq(a.values(), Array::make(3, start + 1.0))
      assert_eq(integrate_band(a, 10.0, 14.0, remove_chord=true).area, 0.0)
      for up in [false, true] {
        let y = s.values()
        let m = y[2].reinterpret_as_uint64()
        y[2] = (if up { m + 1UL } else { m - 1UL }).reinterpret_as_double()
        let z = pipeline(ops).run(s.with_values(y)).spectrum.values()
        assert_eq(z, if up { [0.0, 1.0, 0.0] } else { [1.0, 0.0, 1.0] })
      }
    }
  }
}

///|
test "multiple transmission resamplings agree at exact crossings within an interval" {
  let x = [0.0, 11.0, 12.0, 13.0, 24.0]
  let s = spectrum(x, [0.0, 2.0, 1.0, 2.0, 0.0])
  for per in [false, true] {
    expect_degenerate(s, [
      Transmittance(per),
      Resample([9.0, 11.0, 12.0, 13.0, 15.0]),
      Resample([10.0, 12.0, 14.0]),
      Absorbance(per),
      RangeNormalize,
    ])
  }
}

///|
test "transmission crossings between different slopes share one inverse" {
  let x = [0.0, 10.0, 11.0, 110.0, 111.0, 121.0]
  let a = spectrum(x, [0.0, 1.0, 0.0, 2.0, 0.0, 1.0])
  for t in [1.0, 5.0, 8.0] {
    let target = [t, 11.0 + 9.0 * t, 111.0 + t]
    let y = absorbance(resample(transmittance(a), target))
    assert_eq(
      integrate_band(y, target[0], target[2], remove_chord=true).area,
      0.0,
    )
    expect_degenerate(a, [
      Transmittance(false),
      Resample(target),
      Absorbance(false),
      RangeNormalize,
    ])
  }
}

///|
test "a geometric progression interpolated in transmission is linear in absorbance" {
  let x = [1000.0, 1030.0, 1078.0]
  let target = [1000.0, 1025.0, 1050.0]
  for start in [0.0, 0.125, 1.5, 20.0] {
    let s = spectrum(x, [start, start + 1.0, start + 2.0])
    for per in [false, true] {
      let t = resample(transmittance(s, percent=per), target)
      if start == 0.0 && !per {
        assert_eq(t.values(), [1.0, 0.25, 0.0625])
      }
      let a = absorbance(t, percent=per)
      assert_eq(
        integrate_band(a, target[0], target[2], remove_chord=true).area,
        0.0,
      )
      for
        op in [
          PolynomialBaseline([true, false, true], 1),
          LocalPolynomial(3, 2, 2),
        ] {
        let ops = [
          Transmittance(per),
          Resample(target),
          Absorbance(per),
          op,
          UnitVector,
        ]
        expect_degenerate(s, ops)
        let y = s.values()
        y[1] = (y[1].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
        ignore(pipeline(ops).run(s.with_values(y)))
      }
    }
  }
}

///|
test "a geometric transmission progression without any original knots has no curvature" {
  let s = spectrum([0.0, 72.0, 144.0], [0.0, 1.0, 2.0])
  let target = [40.0, 60.0, 70.0]
  let t = resample(transmittance(s), target)
  assert_eq(t.values(), [0.5, 0.25, 0.125])
  expect_degenerate(s, [
    Transmittance(false),
    Resample(target),
    Absorbance(false),
    Asls(0.1, iteration_options()),
    UnitVector,
  ])
}

///|
test "an absorbance offset can exactly cancel a shared radical in transmission" {
  let x = regular_axis(400.0, 440.0, 5)
  let s = spectrum(x, [10.0, 22.5, 40.0, 62.5, 90.0])
  for per in [false, true] {
    let ops = [Absorbance(true), Affine(0.5, 0.5), Transmittance(per)]
    let t = pipeline(ops).run(s).spectrum
    assert_eq(
      t.values(),
      if per {
        [10.0, 15.0, 20.0, 25.0, 30.0]
      } else {
        [0.1, 0.15, 0.2, 0.25, 0.3]
      },
    )
    ops.push(LocalPolynomial(3, 2, 2))
    ops.push(RangeNormalize)
    expect_degenerate(s, ops)
    let weak = s.values()
    weak[2] = (weak[2].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
    ignore(pipeline(ops).run(s.with_values(weak)))
  }
}

///|
test "relative optical square and fourth roots keep proportional channels with arbitrary gains" {
  let x = regular_axis(400.0, 440.0, 5)
  for (q, scale) in [(2, 0.5), (4, 0.25), (8, 0.125)] {
    let s = spectrum(
      x,
      Array::makei(5, fn(i) {
        3.0 * @math.pow((i + 1).to_double() / 8.0, q.to_double())
      }),
    )
    for offset in [0.0, 0.375, 0.5, 1.0] {
      let ops = [Absorbance(true), Affine(scale, offset), Transmittance(true)]
      let t = pipeline(ops).run(s).spectrum
      let v = 100.0 * @math.pow(0.03, scale) * @math.pow(10.0, -offset) / 8.0
      for i in 0..<5 {
        assert_true((t.values()[i] / v - (i + 1).to_double()).abs() < 1.0e-13)
      }
      assert_eq(integrate_band(t, 400.0, 440.0, remove_chord=true).area, 0.0)
      ops.push(LocalPolynomial(3, 2, 2))
      ops.push(Snv)
      expect_degenerate(s, ops)
    }
  }
}

///|
test "a distant unrelated observation cannot spoil a shared optical root" {
  let s = spectrum(regular_axis(400.0, 460.0, 7), [
    11.0, 10.0, 22.5, 40.0, 62.5, 90.0, 7.0,
  ])
  expect_degenerate(s, [
    Absorbance(true),
    Affine(0.5, 0.5),
    Transmittance(true),
    Crop(410.0, 450.0),
    LocalPolynomial(3, 2, 2),
    UnitVector,
  ])
}

///|
test "an optical root over a short band is unchanged by many unrelated neighbours" {
  let x = regular_axis(400.0, 528.0, 129)
  let t = Array::makei(129, fn(i) { (i + 1).to_double() / 137.0 })
  for i in 0..<7 {
    let v = (i + 1).to_double() / 8.0
    t[i + 61] = 0.75 * v * v
  }
  let s = spectrum(x, t)
  expect_degenerate(s, [
    Absorbance(false),
    Affine(0.5, 0.0),
    Transmittance(true),
    Crop(461.0, 467.0),
    LocalPolynomial(3, 2, 2),
    UnitVector,
  ])
}

///|
test "removing an absorbance reference preserves the transmission ratios" {
  let x = regular_axis(400.0, 650.0, 6)
  for per in [true, false] {
    let unit = if per { 100.0 } else { 1.0 }
    let s = spectrum(
      x,
      [0.5, 0.5, 0.4375, 0.375, 0.3125, 0.25].map(fn(v) { v * unit }),
    )
    for out in [false, true] {
      for degree in [0, 1] {
        let ops = [
          Absorbance(per),
          PolynomialBaseline([true, true, false, false, false, false], degree),
          Transmittance(out),
          Crop(450.0, 650.0),
        ]
        let t = pipeline(ops).run(s).spectrum
        assert_eq(
          t.values(),
          [1.0, 0.875, 0.75, 0.625, 0.5].map(fn(v) {
            if out {
              100.0 * v
            } else {
              v
            }
          }),
        )
        ops.push(LocalPolynomial(3, 2, 2))
        ops.push(Snv)
        expect_degenerate(s, ops)
        let y = s.values()
        y[3] = (y[3].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
        ignore(pipeline(ops).run(s.with_values(y)))
      }
    }
  }
}

///|
test "removing a sloping absorbance reference with exact geometric transmission" {
  let x = regular_axis(400.0, 650.0, 6)
  let s = spectrum(x, [0.5, 0.25, 0.109375, 0.046875, 0.01953125, 0.0078125])
  let ops = [
    Absorbance(false),
    PolynomialBaseline([true, true, false, false, false, false], 1),
    Transmittance(false),
    Crop(450.0, 650.0),
  ]
  assert_eq(pipeline(ops).run(s).spectrum.values(), [
    1.0, 0.875, 0.75, 0.625, 0.5,
  ])
  ops.push(LocalPolynomial(3, 2, 2))
  ops.push(UnitVector)
  expect_degenerate(s, ops)
}

///|
test "inverse cache does not reject a valid negative absorbance residual" {
  let s = spectrum([400.0, 450.0, 500.0], [1.0, 1.0e-200, 1.0])
  let result = pipeline([
      Absorbance(false),
      PolynomialBaseline([true, true, false], 1),
    ]).run(s).spectrum
  assert_eq(result.values(), [0.0, 0.0, -400.0])
  try {
    ignore(transmittance(result))
    assert_true(false)
  } catch {
    Invalid(_) => ()
    e => raise e
  }
}

///|
test "cropping excludes an out-of-domain channel after a sparse background fit" {
  let x = regular_axis(0.0, 7.0, 8)
  let t = [
    0.5, 0.21875, 0.125, 0.0546875, 0.0234375, 0.009765625, 0.00390625, 0.005859375,
  ]
  let s = spectrum(x, t)
  let fit = pipeline([
      Absorbance(false),
      PolynomialBaseline(
        [true, false, true, false, false, false, false, false],
        1,
      ),
    ]).run(s).spectrum
  assert_true(fit.values()[7] < 0.0)
  let ops = [
    Crop(2.0, 6.0),
    Transmittance(false),
    LocalPolynomial(3, 2, 2),
    UnitVector,
  ]
  expect_degenerate(fit, ops)
  ignore(transmittance(affine_intensity(fit, 2.0, 1.0)))
}

///|
test "absorbance midpoint of 36% and 25% is 30% transmission" {
  let s = spectrum([400.0, 401.0, 401.5, 402.5, 403.0, 404.0], [
    50.0, 40.0, 36.0, 25.0, 20.0, 10.0,
  ])
  let steps = [
    Absorbance(true),
    Resample(regular_axis(400.0, 404.0, 5)),
    Transmittance(true),
  ]
  let t = pipeline(steps).run(s).spectrum
  assert_eq(t.values(), [50.0, 40.0, 30.0, 20.0, 10.0])
  assert_eq(integrate_band(t, 400.0, 404.0, remove_chord=true).area, 0.0)
  steps.push(PolynomialBaseline([true, false, false, false, true], 1))
  steps.push(Snv)
  expect_degenerate(s, steps)
  let y = s.values()
  y[2] = (y[2].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
  ignore(pipeline_from_json(pipeline(steps).to_json()).run(s.with_values(y)))
}

///|
test "all inserted absorbance samples preserve exact weighted geometric means" {
  let x = [0.0, 3.0, 4.0, 7.0, 8.0, 11.0, 12.0, 15.0, 16.0, 19.0]
  // At weight 1/3 the geometric mean of (8k,k) equals 4k.
  let s = spectrum(x, [8.0, 1.0, 16.0, 2.0, 24.0, 3.0, 32.0, 4.0, 40.0, 5.0])
  let ops = [
    Absorbance(true),
    Resample([1.0, 5.0, 9.0, 13.0, 17.0]),
    Transmittance(false),
    LocalPolynomial(3, 2, 2),
    UnitVector,
  ]
  expect_degenerate(s, ops)
  let y = s.values()
  y[5] = (y[5].reinterpret_as_uint64() - 1UL).reinterpret_as_double()
  ignore(pipeline(ops).run(s.with_values(y)))
}

///|
test "equivalent geometric means share their irrational scale across pairs" {
  let x = regular_axis(400.0, 470.0, 8)
  let axes = [405.0, 425.0, 445.0, 465.0]
  for pair in [(16.0, 50.0), (20.0, 40.0), (8.0, 100.0)] {
    let (a, b) = pair
    let s = spectrum(x, [10.0, 20.0, a, b, 30.0, 60.0, 40.0, 80.0])
    let read = [Absorbance(true), Resample(axes), Transmittance(true)]
    for
      step in [
        PolynomialBaseline([true, true, true, true], 1),
        LocalPolynomial(3, 2, 2),
        Asls(0.01, iteration_options()),
      ] {
      let steps = read.copy()
      steps.push(step)
      steps.push(Snv)
      expect_degenerate(s, steps)
    }
    assert_eq(
      integrate_band(
        pipeline(read).run(s).spectrum,
        405.0,
        465.0,
        remove_chord=true,
      ).area,
      0.0,
    )
    let y = s.values()
    y[2] = (a.reinterpret_as_uint64() + 1UL).reinterpret_as_double()
    read.push(PolynomialBaseline([true, true, true, true], 1))
    read.push(Snv)
    ignore(pipeline(read).run(s.with_values(y)))
  }
}

///|
test "geometric means share a radical even with different interpolation weights" {
  // 2^(1/3) and 4^(1/6) are identical, even on different spans.
  let x = [0.0, 3.0, 7.0, 13.0, 14.0, 17.0, 21.0, 27.0]
  let s = spectrum(x, [1.0, 2.0, 2.0, 8.0, 3.0, 6.0, 4.0, 16.0])
  let ops = [
    Absorbance(true),
    Resample([1.0, 8.0, 15.0, 22.0]),
    Transmittance(false),
    LocalPolynomial(3, 2, 2),
    UnitVector,
  ]
  expect_degenerate(s, ops)
}

///|
test "exact absorbance shifts preserve zero after a dark correction" {
  let x = [1000.0, 1001.0, 1002.0]
  let s = spectrum(x, [100.0, 10.0, 100.0])
  let ops = [
    Absorbance(true),
    Affine(1.0, 1.0),
    Transmittance(true),
    Affine(1.0, -1.0),
  ]
  assert_eq(pipeline(ops).run(s).spectrum.values(), [9.0, 0.0, 9.0])
  ops.push(Absorbance(true))
  let p = pipeline(ops)
  for q in [p, pipeline_from_json(p.to_json())] {
    try {
      ignore(q.run(s))
      assert_true(false)
    } catch {
      Invalid(_) => ()
      e => raise e
    }
    let y = s.values()
    y[1] = (y[1].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
    assert_true(q.run(s.with_values(y)).spectrum.values()[1] > 15.0)
  }
}

///|
test "decimal gains on optical readings preserve dark subtraction and adjacent signals" {
  let x = [1000.0, 1001.0, 1002.0]
  let s = spectrum(x, [0.0, 1.0, 0.0])
  let t = transmittance(s, percent=true)
  let dark = affine_intensity(affine_intensity(t, 0.1, 0.0), 1.0, -1.0)
  assert_eq(dark.values(), [9.0, 0.0, 9.0])
  assert_eq(affine_intensity(t, 0.1, -1.0).values(), dark.values())
  let next = (0.1.reinterpret_as_uint64() + 1UL).reinterpret_as_double()
  let weak = affine_intensity(affine_intensity(t, next, 0.0), 1.0, -1.0)
  assert_true(weak.values()[1] > 0.0)
}

///|
test "a constant absorbance fit can have no zero residual at any reference channel" {
  let x = regular_axis(400.0, 460.0, 7)
  let s = spectrum(x, [16.0, 4.0, 8.0, 12.0, 16.0, 20.0, 64.0])
  let ops = [
    Absorbance(true),
    PolynomialBaseline([true, false, false, false, false, false, true], 0),
    Crop(410.0, 450.0),
    Transmittance(false),
  ]
  let t = pipeline(ops).run(s).spectrum
  assert_eq(t.values(), [0.125, 0.25, 0.375, 0.5, 0.625])
  let dark = affine_intensity(t, 1.0, -0.125)
  assert_eq(dark.values()[0], 0.0)
  let read = ops.copy()
  read.push(Affine(1.0, -0.125))
  read.push(Absorbance(false))
  let p = pipeline(read)
  for q in [p, pipeline_from_json(p.to_json())] {
    try {
      ignore(q.run(s))
      assert_true(false)
    } catch {
      Invalid(_) => ()
      e => raise e
    }
    let y = s.values()
    y[1] = (y[1].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
    assert_true(q.run(s.with_values(y)).spectrum.values()[0] > 15.0)
  }
  ops.push(LocalPolynomial(3, 2, 2))
  ops.push(Snv)
  expect_degenerate(s, ops)
}

///|
test "constant geometric references share one scale across a crop, including irrational roots" {
  let x = regular_axis(400.0, 470.0, 8)
  for last in [32.0, 48.0] {
    let s = spectrum(x, [4.0, 32.0, 2.0, 4.0, 6.0, 8.0, 10.0, last])
    let ops = [
      Absorbance(true),
      PolynomialBaseline(
        [true, true, false, false, false, false, false, true],
        0,
      ),
      Crop(420.0, 460.0),
      Transmittance(true),
    ]
    let t = pipeline(ops).run(s).spectrum
    if last == 32.0 {
      assert_eq(affine_intensity(t, 1.0, -12.5).values()[0], 0.0)
    }
    assert_eq(integrate_band(t, 420.0, 460.0, remove_chord=true).area, 0.0)
    ops.push(PolynomialBaseline([true, false, false, false, true], 1))
    ops.push(UnitVector)
    expect_degenerate(s, ops)
    let y = s.values()
    y[4] = (y[4].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
    ignore(pipeline(ops).run(s.with_values(y)))
  }
}

///|
test "multi-point optical regression preserves a sloped blank without exact anchors" {
  let x = regular_axis(400.0, 480.0, 9)
  let mask = [true, true, false, false, false, false, false, true, true]
  for ratio in [0.5, 0.75, 0.9375] {
    // The four mask log errors are proportional to [-1,1,1,-1]. Both
    // their sum and their first moment vanish, so the exact reference
    // is 32 * ratio^i despite not passing through a single observation.
    let y = [2.0, 0.5, 0.125, 0.25, 0.375, 0.5, 0.625, 0.5, 2.0]
    let mut reference = 32.0
    for i in 0..<y.length() {
      y[i] = reference * y[i]
      reference = reference * ratio
    }
    let s = spectrum(x, y)
    for percent in [false, true] {
      let ops = [
        Absorbance(true),
        PolynomialBaseline(mask, 1),
        Crop(420.0, 460.0),
        Transmittance(percent),
      ]
      let t = pipeline(ops).run(s).spectrum
      let unit = if percent { 100.0 } else { 1.0 }
      for i in 0..<5 {
        assert_eq(t.values()[i], unit * (i + 1).to_double() / 8.0)
      }
      let dark = affine_intensity(t, 1.0, -unit / 8.0)
      assert_eq(dark.values()[0], 0.0)
      assert_true(
        try {
          ignore(absorbance(dark, percent~))
          false
        } catch {
          Invalid(_) => true
          e => raise e
        },
      )
      assert_eq(integrate_band(t, 420.0, 460.0, remove_chord=true).area, 0.0)
      ops.push(LocalPolynomial(3, 2, 2))
      ops.push(Snv)
      expect_degenerate(s, ops)
      for up in [false, true] {
        let z = s.values()
        let bits = z[4].reinterpret_as_uint64()
        z[4] = (if up { bits + 1UL } else { bits - 1UL }).reinterpret_as_double()
        ignore(pipeline(ops).run(s.with_values(z)))
      }
    }
  }
}

///|
test "optical projection keeps common irrational scales across sparse mask powers" {
  // On the mask R = 9^(x/4)/4096, x in {0,4,16,20}. Multipliers
  // 2,1/2,1/2,2 cancel both fitted moments. At 5,7,...,13 the
  // corrected transmission is (i+1)/(8*sqrt(3)), a straight line.
  let x = [0.0, 4.0, 5.0, 7.0, 9.0, 11.0, 13.0, 16.0, 20.0]
  let y = [
    2.0,
    4.5,
    9.0 / 8,
    54.0 / 8,
    243.0 / 8,
    972.0 / 8,
    3645.0 / 8,
    3280.5,
    118098.0,
  ].map(fn(y) { y / 4096.0 })
  let mask = [true, true, false, false, false, false, false, true, true]
  for percent in [true, false] {
    let s = spectrum(x, y)
    let ops = [
      Absorbance(true),
      PolynomialBaseline(mask, 1),
      Crop(5.0, 13.0),
      Transmittance(percent),
    ]
    let t = pipeline(ops).run(s).spectrum
    assert_eq(integrate_band(t, 5.0, 13.0, remove_chord=true).area, 0.0)
    let unit = if percent { 100.0 } else { 1.0 }
    for i in 0..<5 {
      assert_true(
        (t.values()[i] / unit - (i + 1).to_double() / (8.0 * 3.0.sqrt())).abs() <
        1.0e-15,
      )
    }
    ops.push(LocalPolynomial(3, 2, 2))
    ops.push(Snv)
    expect_degenerate(s, ops)
    let z = s.values()
    z[4] = (z[4].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
    ignore(pipeline(ops).run(s.with_values(z)))
  }
}

///|
test "quadratic optical projection cancels three masked moments in either direction" {
  // R = 32 * 2^(-(i-4)^2); offsets in log2 are [3,-4,4,-3].
  let x = regular_axis(400.0, 480.0, 9)
  let y = [8.0 / 2048, 1.0 / 256, 0.25, 4.0, 12.0, 8.0, 1.25, 1.0, 1.0 / 16384]
  let mask = [true, true, false, false, false, false, false, true, true]
  for reverse in [false, true] {
    let s = spectrum(
      x,
      if reverse {
        Array::makei(9, fn(i) { y[8 - i] })
      } else {
        y
      },
    )
    let ops = [
      Absorbance(true),
      PolynomialBaseline(mask, 2),
      Crop(420.0, 460.0),
      Transmittance(false),
    ]
    let t = pipeline(ops).run(s).spectrum
    for i in 0..<5 {
      assert_eq(
        t.values()[i],
        (if reverse { 5 - i } else { i + 1 }).to_double() / 8.0,
      )
    }
    assert_eq(integrate_band(t, 420.0, 460.0, remove_chord=true).area, 0.0)
    ops.push(LocalPolynomial(3, 2, 2))
    ops.push(Snv)
    expect_degenerate(s, ops)
  }
}

///|
test "absorbance range scaling preserves the optical inverse across whole decades" {
  let x = regular_axis(0.0, 9.0, 10)
  let mask = Array::makei(10, fn(i) { i == 1 || i == 9 })
  for span in [1, 2, 3, 4, 5, 6] {
    let y = [10.0, 8.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0].map(fn(v) {
      let mut z = 1.0
      for _ in 0..<span {
        z = z * v / 16.0
      }
      z
    })
    for pct in [true, false] {
      let u = if pct { 100.0 } else { 1.0 }
      let s = spectrum(x, y.map(fn(v) { v * u }))
      let ops = [
        Absorbance(pct),
        RangeNormalize,
        PolynomialBaseline(mask, 1),
        Crop(2.0, 8.0),
        Transmittance(pct),
      ]
      let t = pipeline(ops).run(s).spectrum
      assert_eq(affine_intensity(t, 1.0, -u / 2.0).values()[3], 0.0)
      assert_eq(integrate_band(t, 2.0, 8.0, remove_chord=true).area, 0.0)
      ops.push(LocalPolynomial(5, 4, 3))
      ops.push(UnitVector)
      expect_degenerate(s, ops)
      let z = s.values()
      z[5] = (z[5].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
      ignore(pipeline(ops).run(s.with_values(z)))
    }
  }
  let s = spectrum(x, Array::makei(10, fn(i) { (i + 1).to_double() * 10.0 }))
  let p = pipeline([
    Absorbance(true),
    RangeNormalize,
    Transmittance(true),
    Crop(4.0, 9.0),
    Affine(1.0, -50.0),
    Absorbance(true),
  ])
  assert_true(
    try {
      ignore(p.run(s))
      false
    } catch {
      Invalid(_) => true
      e => raise e
    },
  )
}

///|
test "an out-of-band extrapolated background cannot invalidate retained optical samples" {
  for far in [360.0, 5000.0] {
    for reverse in [false, true] {
      let x = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, far]
      let y = [64.0, 8.0, 1.0, 1.0, 0.75, 0.5, 0.3125, 0.125, 0.25, 1.0]
      if reverse {
        for i in 0..<4 {
          let v = y[i]
          y[i] = y[8 - i]
          y[8 - i] = v
        }
      }
      let mask = [
        true, true, false, false, false, false, false, true, true, false,
      ]
      let s = spectrum(x, y)
      let a = pipeline([Absorbance(true), PolynomialBaseline(mask, 1)]).run(s).spectrum
      let t = transmittance(crop(a, 2.0, 6.0))
      assert_eq(integrate_band(t, 2.0, 6.0, remove_chord=true).area, 0.0)
      let ops = [
        Absorbance(true),
        PolynomialBaseline(mask, 1),
        Crop(2.0, 6.0),
        Transmittance(false),
        LocalPolynomial(3, 2, 2),
        Snv,
      ]
      expect_degenerate(s, ops)
      assert_true(
        try {
          ignore(transmittance(a))
          false
        } catch {
          Invalid(_) => true
          e => raise e
        },
      )
      // When the distant channel remains, the cache must not hide a
      // real underflow or domain error, even after another operation.
      let kept = resample(a, [2.0, 4.0, 6.0, far])
      if reverse && far == 360.0 {
        assert_true(transmittance(kept).values()[3] > 0.0)
      } else {
        assert_true(
          try {
            ignore(transmittance(kept))
            false
          } catch {
            Invalid(_) | Numerical(_) => true
            e => raise e
          },
        )
      }
    }
  }
}

///|
test "optical interpolation depends only on participating channels" {
  for far in [-1100.0, 800.0, 406.0] {
    let base = [400.0, 401.0, 402.0, 403.0, 404.0, 405.0]
    let x = if far < 400.0 { [far] + base } else { base + [far] }
    let mask = x.map(fn(t) { t == 400.0 || t == 401.0 })
    for ramp in [false, true] {
      let y = if ramp {
        [50.0, 25.0, 4.5, 1.5625, 2.0, 0.6103515625]
      } else {
        [50.0, 25.0, 1.125, 6.25, 2.0, 1.265625]
      }
      let s = spectrum(x, if far < 400.0 { [1.0] + y } else { y + [0.5] })
      let step : Step = if ramp {
        Resample([402.5, 403.5, 404.5])
      } else {
        Crop(402.5, 405.0)
      }
      let p = pipeline([
        Absorbance(true),
        PolynomialBaseline(mask, 1),
        step,
        Transmittance(true),
        Affine(1.0, -30.0),
      ])
      let z = pipeline_from_json(p.to_json()).run(s).spectrum
      assert_eq(z.values()[0], 0.0)
      if ramp {
        assert_eq(z.values(), [0.0, 10.0, 20.0])
      }
      assert_true(
        try {
          ignore(absorbance(z, percent=true))
          false
        } catch {
          Invalid(_) => true
          e => raise e
        },
      )
    }
  }
}

///|
test "resampling and a subsequent crop isolate signed optical residuals" {
  let mask = [true, true, false, false, false, false, false]
  for far in [50.0, 50.5] {
    let s = spectrum(regular_axis(400.0, 460.0, 7), [
      50.0, 50.0, 18.0, 12.5, 32.0, 19.53125, far,
    ])
    let a = pipeline([Absorbance(true), PolynomialBaseline(mask, 0)]).run(s).spectrum
    for
      axis in [
        [425.0, 435.0, 445.0],
        [425.0, 435.0, 445.0, 460.0],
        [425.0, 435.0, 445.0, 459.999],
      ] {
      let t = transmittance(crop(resample(a, axis), 425.0, 445.0), percent=true)
      assert_eq(affine_intensity(t, 1.0, -30.0).values(), [0.0, 10.0, 20.0])
      assert_eq(integrate_band(t, 425.0, 445.0, remove_chord=true).area, 0.0)
    }
  }
}

///|
test "a measured correction outside an absorbance band leaves its inverse unchanged" {
  let x = regular_axis(450.0, 520.0, 8)
  for
    first in [
      30.0,
      (30.0.reinterpret_as_uint64() + 1UL).reinterpret_as_double(),
    ] {
    let a = absorbance(
      spectrum(x, [first, 40.0, 50.0, 60.0, 70.0, 80.0, 90.0, 25.0]),
      percent=true,
    )
    for last in [0.125, 1.0, 600.0] {
      let b = a.subtract_baseline([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, last])
      let t = transmittance(crop(b, 450.0, 510.0), percent=true)
      assert_eq(affine_intensity(t, 1.0, -30.0).values()[0], first - 30.0)
      if first == 30.0 {
        assert_eq(integrate_band(t, 450.0, 510.0, remove_chord=true).area, 0.0)
      }
    }
  }
}

///|
test "nondecimal optical gains cannot turn a full-scale blank into a unit vector" {
  let x = [0.0, 1.0, 2.0]
  for per in [false, true] {
    let full = if per { 100.0 } else { 1.0 }
    for gain in [2.0, 4.0, 16.0, 128.0] {
      let v = full / gain
      let blank = spectrum(x, [v, v, v])
      let low = (v.reinterpret_as_uint64() - 1UL).reinterpret_as_double()
      let high = (v.reinterpret_as_uint64() + 1UL).reinterpret_as_double()
      let weak = blank.with_values([v, low, v])
      let t = transmittance(absorbance(blank, percent=per), percent=per)
      let a = absorbance(affine_intensity(t, gain, 0.0), percent=per)
      assert_eq(a.values(), [0.0, 0.0, 0.0])
      for output in [false, true] {
        let steps = [
          Absorbance(per),
          Transmittance(output),
          Affine(gain, 0.0),
          Absorbance(output),
          UnitVector,
        ]
        expect_degenerate(blank, steps)
        let p = pipeline(steps)
        for q in [p, pipeline_from_json(p.to_json())] {
          assert_eq(q.run(weak).spectrum.values(), [0.0, 1.0, 0.0])
          assert_true(
            try {
              ignore(q.run(blank.with_values([v, high, v])))
              false
            } catch {
              Invalid(_) => true
              e => raise e
            },
          )
        }
      }
    }
  }
}

///|
test "transmission gain cancels exact geometric and background ratios" {
  for per in [false, true] {
    let steps = [
      Transmittance(per),
      Affine(2.0, 0.0),
      Absorbance(per),
      UnitVector,
    ]
    let raw = spectrum([0.0, 1.0, 2.0, 3.0], [0.25, 1.0, 0.25, 1.0])
    expect_degenerate(
      raw,
      [Absorbance(false), Resample([0.5, 1.5, 2.5]), ..steps],
    )
    let s = spectrum([0.0, 1.0, 2.0, 3.0, 4.0], [
      0.75, 0.375, 0.375, 0.375, 0.75,
    ])
    let bg = [
      Absorbance(false),
      PolynomialBaseline([true, false, false, false, true], 0),
      Crop(1.0, 3.0),
      ..steps,
    ]
    expect_degenerate(s, bg)
    let peak = s.with_values([0.75, 0.375, 0.1875, 0.375, 0.75])
    assert_eq(pipeline(bg).run(peak).spectrum.values(), [0.0, 1.0, 0.0])
  }
}

///|
test "reciprocal gains retain nonzero absorbance below transmission resolution" {
  let s = spectrum([0.0, 1.0, 2.0], [0.0, 1.0e-75, 0.0])
  for gain in [2.0, 8.0, 0.125] {
    let p = pipeline([
      Transmittance(false),
      Affine(gain, 0.0),
      Affine(1.0 / gain, 0.0),
      Absorbance(false),
    ])
    assert_eq(p.run(s).spectrum.values(), s.values())
  }
}

///|
test "measured full scale uses the same reference with or without optical round trip" {
  let x = [0.0, 1.0, 2.0]
  for per in [false, true] {
    let full = if per { 100.0 } else { 1.0 }
    for gain in [3.0, 5.0, 7.0, 9.0, 11.0, 13.0, 19.0, 23.0, 32.0] {
      let v = full / gain
      if v * gain != full {
        continue
      }
      let blank = spectrum(x, [v, v, v])
      let low = (v.reinterpret_as_uint64() - 2UL).reinterpret_as_double()
      for s in [blank, blank.with_values([v, low, v])] {
        let direct = absorbance(affine_intensity(s, gain, 0.0), percent=per)
        let t = transmittance(absorbance(s, percent=per), percent=per)
        let a = absorbance(affine_intensity(t, gain, 0.0), percent=per)
        assert_eq(a.values(), direct.values())
      }
    }
  }
}

///|
test "optical gains with no full-scale channel retain every small deficit" {
  for per in [false, true] {
    for gain in [2.0, 4.0, 8.0, 16.0] {
      let v = (if per { 100.0 } else { 1.0 }) / gain
      let y = [1UL, 2UL, 3UL].map(i => {
        (v.reinterpret_as_uint64() - i).reinterpret_as_double()
      })
      let s = spectrum([0.0, 1.0, 2.0], y)
      for op in [UnitVector, Affine(4503599627370496.0, 0.0)] {
        let ops = [Affine(gain, 0.0), Absorbance(per), op]
        let expected = pipeline(ops).run(s).spectrum.values()
        let p = pipeline([Absorbance(per), Transmittance(per), ..ops])
        for q in [p, pipeline_from_json(p.to_json())] {
          assert_eq(q.run(s).spectrum.values(), expected)
        }
      }
    }
  }
}
