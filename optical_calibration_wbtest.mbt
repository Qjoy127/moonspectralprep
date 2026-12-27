///|
test "opposite absorbance offsets leave no normalizable transmission or band" {
  let x = [0.0, 1.0, 2.0, 3.0, 4.0]
  for per in [false, true] {
    let full = if per { 100.0 } else { 1.0 }
    let y = [0.25, 0.75, 0.25, 0.5, 0.25].map(v => v * full)
    for d in [0.125, 0.25, 0.1, 0.3, 1.25] {
      let steps = [
        Absorbance(per),
        Affine(1.0, d),
        Affine(1.0, -d),
        Transmittance(per),
      ]
      let blank = spectrum(x, Array::make(5, full))
      expect_degenerate(blank, [..steps, Affine(1.0, -full), UnitVector])
      let p = pipeline(steps)
      for q in [p, pipeline_from_json(@json.parse(p.to_json().stringify()))] {
        let t = q.run(spectrum(x, y)).spectrum
        let diff = t.subtract_baseline(y)
        assert_eq(diff.values(), Array::make(5, 0.0))
        expect_degenerate(diff, [RangeNormalize])
        assert_eq(integrate_band(diff, 0.0, 2.0, remove_chord=true).area, 0.0)
        assert_eq(integrate_band(diff, 2.0, 4.0, remove_chord=true).area, 0.0)
      }
    }
  }
}

///|
test "split decimal attenuation preserves one-ulp peaks and rejects a blank" {
  for n in [1, 2, 4, 8] {
    let ops = [Absorbance(true)]
    for _ in 0..<n {
      ops.push(Affine(1.0, 1.0 / n.to_double()))
    }
    ops.push(Transmittance(true))
    let p = pipeline_from_json(@json.parse(pipeline(ops).to_json().stringify()))
    for extra in [0.0, 1.4210854715202004e-14, 0.001] {
      let y = [25.0, 75.0 + extra, 25.0, 50.0, 25.0]
      let t = p.run(spectrum(regular_axis(0.0, 4.0, 5), y)).spectrum
      let diff = t.subtract_baseline([2.5, 7.5, 2.5, 5.0, 2.5])
      if extra == 0.0 {
        expect_degenerate(diff, [RangeNormalize])
        expect_degenerate(diff, [UnitVector])
      } else {
        let expected = [0.0, 1.0, 0.0, 0.0, 0.0]
        assert_eq(range_normalize(diff).values(), expected)
        assert_eq(unit_vector(diff).values(), expected)
      }
    }
  }
}

///|
test "affine composition survives optical round trips and channel selection" {
  let x = regular_axis(0.0, 4.0, 5)
  let y = [0.125, 0.75, 0.25, 0.5, 0.25]
  let a = absorbance(spectrum(x, y))
  for d in [0.125, 0.3] {
    let b = affine_intensity(a, 2.0, d)
    let c = absorbance(transmittance(b, percent=true), percent=true)
    for mid in [b, c] {
      let selected = resample(mid, [1.0, 2.0, 4.0])
      let t = transmittance(affine_intensity(selected, 0.5, -d / 2.0))
      expect_degenerate(t.subtract_baseline([0.75, 0.25, 0.25]), [UnitVector])
      let median = median_filter(mid, window=3)
      let smooth = transmittance(affine_intensity(median, 0.5, -d / 2.0))
      let reference = median_filter(spectrum(x, y), window=3)
      expect_degenerate(smooth.subtract_baseline(reference.values()), [
        UnitVector,
      ])
    }
  }
}

///|
test "interpolated absorbance cancels an offset on original and new knots" {
  let a = absorbance(spectrum([0.0, 1.0, 2.0], [1.0, 0.25, 1.0]))
  let shifted = affine_intensity(a, 1.0, 0.125)
  let finer = resample(shifted, regular_axis(0.0, 2.0, 5))
  let t = transmittance(affine_intensity(finer, 1.0, -0.125))
  expect_degenerate(t.subtract_baseline([1.0, 0.5, 0.25, 0.5, 1.0]), [
    UnitVector,
  ])
}

///|
test "a decimal transmission gain between absorbance offsets is one calibration" {
  let t = spectrum([0.0, 1.0, 2.0], [25.0, 50.0, 75.0])
  let u = pipeline([
      Absorbance(true),
      Affine(1.0, 0.125),
      Transmittance(true),
      Affine(0.1, 0.0),
      Absorbance(true),
      Affine(1.0, -0.125),
      Transmittance(true),
    ]).run(t).spectrum
  expect_degenerate(u.subtract_baseline([2.5, 5.0, 7.5]), [UnitVector])
}

///|
test "a near-full synthesized transmission retains a real sub-ulp deficit" {
  let s = spectrum([0.0, 1.0, 2.0], [0.0, 1.0e-19, 0.0])
  let t = pipeline([
      Transmittance(true),
      Absorbance(true),
      Affine(1.0, 1.0),
      Transmittance(true),
      Affine(1.0, -10.0),
      UnitVector,
    ]).run(s).spectrum
  assert_eq(t.values(), [0.0, -1.0, 0.0])
}

///|
test "fractional offsets commute with a common nondecimal transmission gain" {
  let blank = spectrum([0.0, 1.0, 2.0], [0.25, 0.375, 0.5])
  for k in [2.0, 0.5, 1.5] {
    let ops = [
      Absorbance(false),
      Affine(1.0, 0.125),
      Transmittance(false),
      Affine(k, 0.0),
      Absorbance(false),
      Affine(1.0, -0.125),
      Transmittance(false),
    ]
    let q = pipeline_from_json(@json.parse(pipeline(ops).to_json().stringify()))
    let t = q.run(blank).spectrum
    expect_degenerate(t.subtract_baseline(blank.values().map(v => v * k)), [
      UnitVector,
    ])
  }
}

///|
test "reference divided by blank preserves exact lines and a real peak" {
  let blank = spectrum([500.0, 550.0, 600.0], [100.0, 40.0, 25.0])
  let convert = [Absorbance(true), Affine(-1.0, 1.0), Transmittance(true)]
  let detrend = PolynomialBaseline([true, false, true], 1)
  let bg = [10.0, 25.0, 40.0]
  let raw = pipeline(convert).run(blank).spectrum
  assert_eq(raw.subtract_baseline(bg).values(), [0.0, 0.0, 0.0])
  for norm in [UnitVector, RangeNormalize, Snv] {
    expect_degenerate(blank, [..convert, detrend, norm])
  }
  let peak = blank.with_values([100.0, 31.25, 25.0])
  let p = pipeline_from_json(
    @json.parse(pipeline([..convert, detrend]).to_json().stringify()),
  )
  assert_eq(p.run(peak).spectrum.values(), [0.0, 7.0, 0.0])
  let weak = blank.with_values([100.0, 39.99999999999999, 25.0])
  assert_eq(unit_vector(p.run(weak).spectrum).values(), [0.0, 1.0, 0.0])
}

///|
test "integer path length changes keep a linear transmission blank" {
  let path = spectrum([0.0, 1047552.0, 1048575.0], [1.0, 0.5, 0.25])
  let ops = [Absorbance(false), Affine(10.0, 0.0), Transmittance(false)]
  let baseline = [1.0, 0.0009765625, 0.00000095367431640625]
  let raw = pipeline(ops).run(path).spectrum
  expect_degenerate(raw.subtract_baseline(baseline), [UnitVector])
  expect_degenerate(
    path,
    [..ops, PolynomialBaseline([true, false, true], 1), Snv],
  )
  for k in [9, 11, 16, 31, 64, 128] {
    let y = transmittance(
      affine_intensity(absorbance(path), k.to_double(), 0.0),
      percent=true,
    )
    let d = 1N << k
    expect_degenerate(
      y.subtract_baseline([
        100.0,
        grid_value(100N, d, 0),
        grid_value(100N, d * d, 0),
      ]),
      [UnitVector],
    )
  }
}

///|
test "reciprocal powers and roots cancel decimal reference factors" {
  let s = spectrum([0.0, 1.0, 2.0], [100.0, 25.0, 6.25])
  for
    (k, b, reference) in [
      (-0.5, 1.0, [10.0, 20.0, 40.0]),
      (-2.0, 3.0, [0.1, 1.6, 25.6]),
    ] {
    let t = transmittance(
      affine_intensity(absorbance(s, percent=true), k, b),
      percent=true,
    )
    assert_eq(t.values(), reference)
    let scaled = if k == -2.0 { affine_intensity(t, 10.0, 0.0) } else { t }
    let bg = if k == -2.0 { [1.0, 16.0, 256.0] } else { reference }
    expect_degenerate(scaled.subtract_baseline(bg), [UnitVector])
  }
}

///|
test "exact sample deviation leaves a physical zero after SNV and offset" {
  let s = spectrum([500.0, 510.0, 520.0, 530.0], [1.0, 5.0, 1.0, 1.0])
  let steps = [Snv, Affine(1.0, 0.5)]
  assert_eq(pipeline(steps).run(s).spectrum.values(), [0.0, 2.0, 0.0, 0.0])
  assert_eq(pipeline([..steps, Transmittance(true)]).run(s).spectrum.values(), [
    100.0, 1.0, 100.0, 100.0,
  ])
  ignore(pipeline([..steps, Snip(1, true, true)]).run(s))
}

///|
test "exact Euclidean norm cannot turn dark channels into transmission" {
  let s = spectrum(regular_axis(400.0, 600.0, 5), [3.0, 2.0, 1.0, 1.0, 1.0])
  let u = unit_vector(s)
  expect_degenerate(u.subtract_baseline([0.75, 0.5, 0.25, 0.25, 0.25]), [
    UnitVector,
  ])
  let dark = crop(affine_intensity(u, 1.0, -0.25), 500.0, 600.0)
  assert_true(
    try absorbance(dark) catch {
      Invalid(_) => true
      e => raise e
    } noraise {
      _ => false
    },
  )
}

///|
test "a measured curve cancels a common calibration before exponentiation" {
  let t = spectrum([0.0, 1.0, 2.0], [25.0, 50.0, 7.5])
  for k in [0.125, 0.25, 0.5, 0.75, -0.5] {
    let a = affine_intensity(absorbance(t, percent=true), 1.0, k)
    let net = a.subtract_baseline([k, k, k + 1.0])
    let restored = transmittance(net, percent=true)
    expect_degenerate(restored.subtract_baseline([25.0, 50.0, 75.0]), [
      UnitVector,
    ])
  }
}

///|
test "out-of-band dark subtraction cannot erase an untouched absorption peak" {
  let x = regular_axis(0.0, 6.0, 7)
  for percent in [false, true] {
    let full = if percent { 100.0 } else { 1.0 }
    for e in [4.336808689942018e-19, 1.3877787807814457e-17, 1.0e-80] {
      let s = spectrum(x, [0.0, 0.0, e, 4.0 * e, 2.0 * e, 0.0, 0.0])
      let t = transmittance(s, percent~)
      for dark in [full, 1.5 * full, -full, 0.125 * full] {
        for first in [true, false] {
          let bg = Array::make(7, 0.0)
          bg[if first { 0 } else { 6 }] = dark
          let z = t.subtract_baseline(bg)
          if dark != 0.125 * full {
            assert_true(
              try absorbance(z, percent~) catch {
                Invalid(_) => true
                err => raise err
              } noraise {
                _ => false
              },
            )
          }
          let y = absorbance(crop(z, 1.0, 5.0), percent~)
          assert_eq(y.values(), [0.0, e, 4.0 * e, 2.0 * e, 0.0])
          assert_eq(range_normalize(y).values(), [0.0, 0.25, 1.0, 0.5, 0.0])
        }
      }
    }
  }
}

///|
test "corrected dark channels can be replaced but never revived from their old inverse" {
  let e = 4.336808689942018e-19
  let x = regular_axis(0.0, 6.0, 7)
  let t = transmittance(spectrum(x, [0.0, 0.0, e, 0.0, 2.0 * e, 0.0, 0.0]))
  let dark = t.subtract_baseline([0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
  let fixed = dark.subtract_baseline([0.0, 0.0, 0.0, -0.1, 0.0, 0.0, 0.0])
  assert_eq(absorbance(fixed).values(), [0.0, 0.0, e, 1.0, 2.0 * e, 0.0, 0.0])
  let kept = resample(dark, [1.0, 2.0, 4.0, 5.0])
  assert_eq(absorbance(kept).values(), [0.0, e, 2.0 * e, 0.0])
  let median = median_filter(dark, window=3)
  assert_eq(absorbance(median).values(), [
    0.0,
    0.0,
    e,
    2.0 * e,
    2.0 * e,
    0.0,
    0.0,
  ])
  let blank = transmittance(spectrum(x, Array::make(7, 0.0)))
  let b = blank.subtract_baseline([1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
  expect_degenerate(absorbance(crop(b, 1.0, 6.0)), [UnitVector])
}

///|
test "dark and overrange corrections remain local across gain and fractional selection" {
  let e = 4.336808689942018e-19
  let x = regular_axis(0.0, 6.0, 7)
  let t = transmittance(spectrum(x, [0.0, 0.0, e, 0.0, 2.0 * e, 0.0, 0.0]))
  let dark = t.subtract_baseline([1.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0])
  let again = crop(crop(dark, 0.0, 5.5), 1.0, 5.0)
  let expected = [0.0, e, 0.0, 2.0 * e, 0.0]
  assert_eq(absorbance(again).values(), expected)
  let pc = affine_intensity(dark, 100.0, 0.0)
  assert_eq(absorbance(crop(pc, 1.0, 5.0), percent=true).values(), expected)
  let reduced = affine_intensity(crop(dark, 1.0, 6.0), 0.5, 0.0)
  assert_eq(absorbance(reduced).values()[5], 0.0)
}

///|
test "small measured corrections to a synthetic blank survive a remote dark channel" {
  let e = 4.336808689942018e-19
  let x = regular_axis(0.0, 5.0, 6)
  for percent in [false, true] {
    let full = if percent { 100.0 } else { 1.0 }
    let t = transmittance(spectrum(x, Array::make(6, 0.0)), percent~)
    for dark in [0.0, full, -e * full] {
      let net = t.subtract_baseline([
        dark,
        0.0,
        e * full,
        4.0 * e * full,
        2.0 * e * full,
        0.0,
      ])
      let a = if dark < 0.0 {
        let all = absorbance(net, percent~)
        assert_eq(all.values()[0], 0.0)
        crop(all, 1.0, 5.0)
      } else {
        absorbance(crop(net, 1.0, 5.0), percent~)
      }
      // -log10(1-d) / d = 1/ln(10) to better than one ulp here.
      let y = affine_intensity(a, 1.0 / e, 0.0).values()
      for i, v in [0.0, 1.0, 4.0, 2.0, 0.0] {
        assert_true((y[i] - v * 0.4342944819032518).abs() < 1.0e-15)
      }
    }
  }
}

///|
test "opposite transmission offsets cannot create a peak, curvature or area" {
  let x = regular_axis(0.0, 4.0, 5)
  let a = spectrum(x, [0.125, 0.25, 0.375, 0.5, 0.625])
  for per in [false, true] {
    for k in [0.125, -1.0, 0.1, 1.0e30] {
      let steps = [
        Transmittance(per),
        Affine(1.0, k),
        Affine(1.0, -k),
        Absorbance(per),
      ]
      let restored = pipeline(steps).run(a).spectrum
      let residual = snip(restored, half_window=1).corrected
      assert_eq(residual, Array::make(5, 0.0))
      assert_eq(integrate_band(restored, 0.0, 4.0, remove_chord=true).area, 0.0)
      for norm in [RangeNormalize, UnitVector, Snv] {
        expect_degenerate(a, [..steps, Snip(1, true, false), norm])
      }
      expect_degenerate(a, [..steps, LocalPolynomial(3, 2, 2), RangeNormalize])
    }
  }
}

///|
test "reversed transmission gains commute with selecting and ranking channels" {
  let x = regular_axis(0.0, 6.0, 7)
  let a = spectrum(x, [0.0, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75])
  for k in [-1.0, 2.0, -0.5] {
    let moved = affine_intensity(transmittance(a), k, 1.0)
    let selected = crop(median_filter(moved, window=3), 1.0, 5.0)
    let restored = affine_intensity(selected, 1.0 / k, -1.0 / k)
    expect_degenerate(restored, [
      Absorbance(false),
      Snip(1, true, false),
      RangeNormalize,
    ])
    let half = affine_intensity(selected, 0.5 / k, -0.5 / k)
    expect_degenerate(half, [
      Absorbance(false),
      PolynomialBaseline([true, false, false, false, true], 1),
      RangeNormalize,
    ])
    let knots = resample(
      resample(moved, [0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]),
      x,
    )
    expect_degenerate(affine_intensity(knots, 1.0 / k, -1.0 / k), [
      Absorbance(false),
      Snip(1, true, false),
      UnitVector,
    ])
  }
}

///|
test "transmission offsets preserve true peaks, never ignore a real correction" {
  let x = regular_axis(0.0, 4.0, 5)
  for peak in [5.551115123125783e-17, 1.0e-20, 1.0e-80] {
    let a = spectrum(x, [0.0, 0.0, peak, 0.0, 0.0])
    let moved = affine_intensity(transmittance(a), -1.0, 1.0)
    let restored = affine_intensity(moved, -1.0, 1.0)
    assert_eq(absorbance(restored).values(), a.values())
  }
  let t = transmittance(spectrum(x, Array::make(5, 0.0)))
  let moved = affine_intensity(t, 1.0, -0.5)
  let real = affine_intensity(moved, 1.0, 0.49999999999999994)
  assert_true(absorbance(real).values()[0] > 0.0)
  let flat = affine_intensity(moved, 0.0, 0.5)
  assert_true(
    (absorbance(flat).values()[2] - 0.3010299956639812).abs() < 1.0e-15,
  )
}

///|
test "individually reversed transmission backgrounds restore the absorption grid" {
  let x = regular_axis(0.0, 4.0, 5)
  let a = spectrum(x, [0.125, 0.25, 0.375, 0.5, 0.625])
  let t = transmittance(a)
  let bg = [0.5, 0.75, -0.25, 0.0, 0.0625]
  let net = t.subtract_baseline(bg)
  let restored = net.subtract_baseline(bg.map(v => -v))
  expect_degenerate(restored, [
    Absorbance(false),
    Snip(1, true, false),
    RangeNormalize,
  ])
  let shifted = affine_intensity(t, 1.0, 0.125)
  let partial = shifted.subtract_baseline([1.0, 0.125, 0.125, 0.125, 1.0])
  expect_degenerate(crop(partial, 1.0, 3.0), [
    Absorbance(false),
    Snip(1, true, false),
    UnitVector,
  ])
}

///|
test "averaging common and opposite transmission offsets preserves a blank" {
  let x = regular_axis(0.0, 4.0, 5)
  let a = spectrum(x, [0.125, 0.25, 0.375, 0.5, 0.625])
  let t = transmittance(a)
  let shifted = affine_intensity(t, 1.0, 0.125)
  let u = summarize_batch([shifted, shifted]).mean_spectrum
  let v = summarize_batch([shifted, affine_intensity(t, 1.0, -0.125)]).mean_spectrum
  for y in [affine_intensity(u, 1.0, -0.125), v] {
    expect_degenerate(y, [
      Absorbance(false),
      Snip(1, true, false),
      RangeNormalize,
    ])
  }
}

///|
test "a physical conversion in between opposite corrections is reversible" {
  let x = regular_axis(0.0, 4.0, 5)
  let a = spectrum(x, [0.125, 0.25, 0.375, 0.5, 0.625])
  let t = transmittance(a)
  let shifted = affine_intensity(t, 1.0, 0.125)
  for per in [false, true] {
    let reencoded = transmittance(absorbance(shifted), percent=per)
    let out = affine_intensity(reencoded, 1.0, if per { -12.5 } else { -0.125 })
    expect_degenerate(out, [
      Absorbance(per),
      Snip(1, true, false),
      RangeNormalize,
    ])
  }
}

///|
test "reversing a transmission span has no normalized absorption peak" {
  for per in [false, true] {
    for i in 1..<16 {
      let x = [1000.0, 1000.0 + i.to_double(), 1016.0]
      let v = i.to_double() / 16.0
      let s = spectrum(x, [0.0, v, 1.0])
      let steps = [
        Transmittance(per),
        RangeNormalize,
        Affine(90.0, 10.0),
        Absorbance(true),
        PolynomialBaseline([true, false, true], 1),
      ]
      expect_degenerate(s, [..steps, RangeNormalize])
      expect_degenerate(s, [..steps, UnitVector])
      let next = (v.reinterpret_as_uint64() + 1UL).reinterpret_as_double()
      let real = pipeline(steps).run(s.with_values([0.0, next, 1.0])).spectrum
      assert_eq(real.values(), [0.0, next - v, 0.0])
    }
  }
}

///|
test "dark compensation commutes with a decimal path attenuation" {
  let s = spectrum([1000.0, 1001.0, 1008.0], [0.0, 0.125, 1.0])
  for k in [0.5, 1.0] {
    let steps = [
      Transmittance(true),
      Affine(k, -5.0 * k),
      Absorbance(true),
      Affine(1.0, 1.0),
      Transmittance(true),
      Affine(1.0, 0.5 * k),
      Absorbance(true),
    ]
    expect_degenerate(
      s,
      [..steps, PolynomialBaseline([true, false, true], 1), Snv],
    )
    expect_degenerate(s, [..steps, LocalPolynomial(3, 2, 1), RangeNormalize])
  }
}

///|
test "mixed transmission gains preserve the common input and weak peaks" {
  let x = regular_axis(0.0, 4.0, 5)
  for y in [[0.125, 0.25, 0.375, 0.5, 0.625], [0.0, 0.0, 1.0e-20, 0.0, 0.0]] {
    let s = spectrum(x, y)
    let t = transmittance(s)
    let moved = affine_intensity(t, 1.0, 0.125)
    for pair in [[t, moved], [moved, t]] {
      let restored = affine_intensity(
        summarize_batch(pair).mean_spectrum,
        1.0,
        -0.0625,
      )
      assert_eq(absorbance(restored).values(), y)
      assert_eq(
        snip(absorbance(restored), half_window=1).corrected,
        snip(s, half_window=1).corrected,
      )
    }
  }
}

///|
test "unequal gains and opposite offsets can cancel in a batch" {
  let x = regular_axis(0.0, 4.0, 5)
  let a = spectrum(x, [0.125, 0.25, 0.375, 0.5, 0.625])
  let t = transmittance(a)
  for offset in [0.0, 0.125] {
    let lo = affine_intensity(t, 0.5, offset)
    let hi = affine_intensity(t, 1.5, -offset)
    let s = summarize_batch([lo, hi]).mean_spectrum
    expect_degenerate(s, [
      Absorbance(false),
      Snip(1, true, false),
      RangeNormalize,
    ])
  }
  let flat = transmittance(a.with_values(Array::make(5, 0.0)))
  let split = summarize_batch([affine_intensity(flat, -1.0, 1.0), flat]).mean_spectrum
  assert_true(
    (absorbance(split).values()[0] - 0.3010299956639812).abs() < 1.0e-15,
  )
}
