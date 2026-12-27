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
test "split attenuation across a reversed detector offset preserves signed one-ulp areas" {
  let axis = regular_axis(0.0, 4.0, 5)
  let blank = [2.5, 7.5, 2.5, 5.0, 2.5]
  let direct = pipeline([
    Absorbance(true),
    Affine(1.0, 1.0),
    Transmittance(true),
  ])
  // The temporary offset hides the entire spectrum at Double precision.
  let split = pipeline([
    Absorbance(true),
    Affine(1.0, 0.5),
    Transmittance(true),
    Affine(1.0, 1.0e30),
    Affine(1.0, -1.0e30),
    Absorbance(true),
    Affine(1.0, 0.5),
    Transmittance(true),
  ])
  let replay = pipeline_from_json(@json.parse(split.to_json().stringify()))
  let ulp = 1.4210854715202004e-14
  for delta in [-ulp, 0.0, ulp] {
    let s = spectrum(axis, [25.0, 75.0 + delta, 25.0, 50.0, 25.0])
    for p in [direct, split, replay] {
      let t = p.run(s).spectrum
      let r = t.subtract_baseline(blank)
      assert_eq(r.values(), [0.0, delta / 10.0, 0.0, 0.0, 0.0])
      assert_eq(
        integrate_band(r, 0.0, 2.0, remove_chord=true).area,
        delta / 10.0,
      )
      assert_eq(integrate_band(r, 2.0, 4.0, remove_chord=true).area, 0.0)
      if delta == 0.0 {
        assert_eq(t.values(), blank)
        expect_degenerate(r, [UnitVector])
        expect_degenerate(r, [RangeNormalize])
      } else {
        assert_eq(unit_vector(r).values(), [0.0, delta / ulp, 0.0, 0.0, 0.0])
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

///|
test "a constant batch row has zero gain even in first position" {
  let x = [0.0, 1.0, 16.0]
  for per in [true, false] {
    for m in [0.0625, 0.06250000000000001] {
      let a = spectrum(x, [0.0, m, 1.0])
      let t = transmittance(a, percent=per)
      for bias in [0.0, 0.125] {
        let dark = affine_intensity(t, 0.0, -bias)
        let hi = affine_intensity(t, 2.0, bias)
        for rows in [[hi, dark], [dark, hi], [t, hi, dark]] {
          let s = absorbance(summarize_batch(rows).mean_spectrum, percent=per)
          assert_eq(
            integrate_band(s, 0.0, 16.0, remove_chord=true).area,
            (m - 0.0625) * 8.0,
          )
        }
      }
    }
  }
}

///|
test "averaging with a dark scan preserves a weaker than displayed deficit" {
  let y = [0.0, 1.0e-30, 0.0]
  let a = spectrum([0.0, 1.0, 2.0], y)
  let t = transmittance(a)
  let blank = a.with_values([0.0, 0.0, 0.0])
  for pair in [[blank, t], [t, blank]] {
    let restored = affine_intensity(
      summarize_batch(pair).mean_spectrum,
      2.0,
      0.0,
    )
    assert_eq(absorbance(restored).values(), y)
  }
}

///|
test "batch calibration checks actual transmission units" {
  let x = [0.0, 1.0, 16.0]
  let t = transmittance(spectrum(x, [0.0, 0.0625, 1.0]))
  let h = affine_intensity(t, 100.0, 0.0)
  let lo = affine_intensity(t, -98.0, 0.0)
  for pair in [[h, lo], [lo, h]] {
    let a = absorbance(summarize_batch(pair).mean_spectrum)
    assert_eq(integrate_band(a, 0.0, 16.0, remove_chord=true).area, 0.0)
  }
}

///|
test "a reference that only appears constant still changes the sample" {
  let x = [0.0, 1.0, 2.0]
  let t = transmittance(spectrum(x, [0.0, 0.25, 0.5]))
  let dark = affine_intensity(spectrum(x, [0.0, -1.0e-20, 0.0]), 1.0, 0.125)
  let u = affine_intensity(t, 2.0, -0.125)
  for rows in [[dark, u], [u, dark]] {
    let a = absorbance(summarize_batch(rows).mean_spectrum)
    assert_true(integrate_band(a, 0.0, 2.0, remove_chord=true).area > 0.0)
  }
}

///|
test "OD windows retain exact rational and shared irrational transmission ratios" {
  for
    v in [
      [1.0, 8.0, 1.0, 8.0, 27.0],
      [5.0, 8.0, 3.0, 40.0, 27.0],
      [3.0, 24.0, 2.0, 24.0, 81.0],
    ] {
    for k in [1.0, 0.0078125] {
      let s = spectrum(regular_axis(0.0, 4.0, 5), v.map(y => y * k))
      let steps : Array[Step] = [
        Absorbance(k == 1.0),
        LocalPolynomial(3, 0, 0),
        Transmittance(k == 1.0),
        Crop(1.0, 3.0),
      ]
      let line = PolynomialBaseline([true, false, true], 1)
      for norm in [RangeNormalize, UnitVector, Snv] {
        expect_degenerate(s, [..steps, line, norm])
      }
      expect_degenerate(s, [..steps, LocalPolynomial(3, 2, 1), RangeNormalize])
      let changed = s.values()
      changed[3] = changed[3] * 1.0000000000000002
      let peak = pipeline([..steps, line, RangeNormalize]).run(
        s.with_values(changed),
      )
      assert_eq(peak.spectrum.values(), [0.0, 1.0, 0.0])
    }
  }
}

///|
test "zero net T at a smoothed dark reference is not a physical signal" {
  for q in 1..<=50 {
    let d = q.to_double()
    let s = spectrum([0.0, 2.0, 5.0], [d / 2.0, d, 2.0 * d])
    let a = local_polynomial(absorbance(s, percent=true), window=3, degree=0)
    let net = affine_intensity(transmittance(a, percent=true), 1.0, -d)
    assert_eq(net.values(), [0.0, 0.0, 0.0])
    expect_degenerate(net, [UnitVector])
    assert_true(
      try {
        ignore(absorbance(net, percent=true))
        false
      } catch {
        Invalid(_) => true
        e => raise e
      },
    )
  }
}

///|
test "smoothing logarithms of perfect powers preserves the fitted multiplier" {
  // The residual orders [1,-3,3,-1,0] annihilate moments 0..2.
  for degree in 0..<=2 {
    let s = spectrum([1.0, 3.0, 5.0, 7.0, 9.0], [6.0, 0.375, 24.0, 1.5, 3.0])
    expect_degenerate(s, [
      Absorbance(true),
      LocalPolynomial(5, degree, 0),
      Transmittance(true),
      Affine(1.0, -3.0),
      UnitVector,
    ])
  }
}

///|
test "a measured plateau stays flat across a factor partition" {
  let y : Array[Double] = [
    3.0, 13.0, 17.0, 19.0, 23.0, 29.0, 31.0, 37.0, 41.0, 43.0, 47.0, 53.0, 59.0,
    61.0, 67.0, 71.0, 84.0, 84.0, 84.0, 89.0, 97.0, 101.0, 103.0, 107.0, 109.0, 113.0,
    127.0, 131.0, 137.0, 139.0, 149.0, 151.0, 157.0, 163.0,
  ].map(a => a / 4.0)
  let s = spectrum(regular_axis(0.0, 33.0, 34), y)
  let steps : Array[Step] = [Absorbance(true), Crop(16.0, 18.0), RangeNormalize]
  expect_degenerate(s, steps)
  y[17] = 20.999999999999996
  assert_eq(pipeline(steps).run(s.with_values(y)).spectrum.values(), [
    0.0, 1.0, 0.0,
  ])
}

///|
test "mean measured OD is a logarithm of the combined product" {
  let x = [0.0, 1.0, 2.0]
  let a = absorbance(spectrum(x, [63.0, 3.0, 63.0]), percent=true)
  for v in [21.0, 20.999999999999996] {
    let b = absorbance(spectrum(x, [1.0, v, 1.0]), percent=true)
    for rows in [[a, b], [b, a]] {
      let m = summarize_batch(rows).mean_spectrum
      if v == 21.0 {
        expect_degenerate(m, [RangeNormalize])
        expect_degenerate(m, [LocalPolynomial(3, 2, 2), UnitVector])
      } else {
        assert_eq(range_normalize(m).values(), [0.0, 1.0, 0.0])
      }
    }
  }
}

///|
test "standardizing a reversed response cancels before batch averaging" {
  let x = [0.0, 1.0, 2.0]
  for center in [false, true] {
    let a = if center {
      snv(spectrum(x, [1.0, 2.0, 1.0]))
    } else {
      unit_vector(spectrum(x, [1.0, -1.0, 1.0]))
    }
    for v in [1.0, 1.0000000000000002] {
      let b = if center {
        snv(spectrum(x, [4.0, v, 4.0 * v]))
      } else {
        unit_vector(spectrum(x, [-3.0, 3.0, -3.0 * v]))
      }
      let m = summarize_batch([a, b]).mean_spectrum
      if v == 1.0 {
        assert_eq(m.values(), [0.0, 0.0, 0.0])
        expect_degenerate(m, [RangeNormalize])
        expect_degenerate(m, [UnitVector])
      } else {
        ignore(range_normalize(m))
      }
    }
  }
}

///|
test "calibrating each measured absorbance before averaging cannot invent a band" {
  let x = [0.0, 1.0, 2.0]
  for k in [1.0, 0.5, 2.0, -0.5] {
    for d in [0.5, -0.5, 0.125] {
      let a = absorbance(spectrum(x, [9.0, 1.0, 9.0]), percent=true)
      let b = absorbance(spectrum(x, [3.0, 27.0, 3.0]), percent=true)
      let after = affine_intensity(summarize_batch([a, b]).mean_spectrum, k, d)
      let pair = [affine_intensity(a, k, d), affine_intensity(b, k, d)]
      for rows in [pair, [pair[1], pair[0]]] {
        let m = summarize_batch(rows).mean_spectrum
        assert_eq(m.values(), after.values())
        expect_degenerate(m, [RangeNormalize])
        assert_eq(integrate_band(m, 0.0, 2.0, remove_chord=true).area, 0.0)
        if k > 0.0 && d >= 0.0 {
          expect_degenerate(m, [
            Transmittance(true),
            Absorbance(true),
            RangeNormalize,
          ])
        }
      }
    }
  }
}

///|
test "different OD offsets and an adjacent real measured deficit" {
  let x = [0.0, 1.0, 2.0]
  let a = absorbance(spectrum(x, [2.0, 18.0, 2.0]), percent=true)
  for v in [3.0, 2.9999999999999996, 3.0000000000000004] {
    let b = absorbance(spectrum(x, [27.0, v, 27.0]), percent=true)
    let m = summarize_batch([a, affine_intensity(b, 1.0, 0.25)]).mean_spectrum
    if v == 3.0 {
      expect_degenerate(m, [RangeNormalize])
    } else {
      assert_eq(
        range_normalize(m).values(),
        if v < 3.0 {
          [0.0, 1.0, 0.0]
        } else {
          [1.0, 0.0, 1.0]
        },
      )
    }
  }
}

///|
test "absorbance coadd uses signed path lengths before logarithms" {
  let x = [0.0, 1.0, 2.0]
  let a = absorbance(spectrum(x, [3.0, 1.0, 3.0]), percent=true)
  for k in [2.0, -2.0] {
    let y = if k > 0.0 { [3.0, 27.0, 3.0] } else { [27.0, 3.0, 27.0] }
    let b = absorbance(spectrum(x, y), percent=true)
    let m = summarize_batch([affine_intensity(a, k, 1.0), b]).mean_spectrum
    expect_degenerate(m, [RangeNormalize])
  }
}

///|
test "calibrated coadd keeps zero sidebands physical around a true absorption" {
  let p = pipeline([Absorbance(true), Affine(1.0, 0.5)])
  let x = [0.0, 1.0, 2.0]
  let m = summarize_batch([
      p.run(spectrum(x, [90.0, 90.0, 40.0])).spectrum,
      p.run(spectrum(x, [24.0, 12.0, 54.0])).spectrum,
    ]).mean_spectrum
  let t = pipeline([
    PolynomialBaseline([true, false, true], 0),
    Transmittance(true),
  ]).run(m).spectrum.values()
  assert_eq(t[0], 100.0)
  assert_eq(t[2], 100.0)
  assert_true((t[1] - 70.71067811865476).abs() < 1.0e-12)
}

///|
test "unequal optical paths preserve constant weighted measured products" {
  let x = [0.0, 1.0, 2.0]
  for k in [2.0, -2.0] {
    for i in 2..<=7 {
      for j in 1..<=2 {
        let f = i.to_double()
        let r = j.to_double()
        let y = if k > 0.0 {
          [r, f * f * r, r]
        } else {
          [f * f * r, r, f * f * r]
        }
        let a = absorbance(spectrum(x, [f, 1.0, f]), percent=true)
        let b = absorbance(spectrum(x, y), percent=true)
        let m = summarize_batch([affine_intensity(a, k, 1.0), b]).mean_spectrum
        expect_degenerate(m, [RangeNormalize])
      }
    }
  }
}

///|
// Unrelated absorption bands force several factor tables. The three
// references at equal spacing are a geometric progression in T, hence
// exactly collinear in OD even when they share no local factor table.
fn continuum_scan(
  first : Double,
  middle : Double,
  last : Double,
) -> Spectrum raise SpectralError {
  let y : Array[Double] = [
    257.0, 263.0, 269.0, 271.0, 277.0, 281.0, 283.0, 293.0, 307.0, 311.0, 313.0,
    317.0, 331.0, 337.0, 347.0, 349.0, 353.0, 359.0, 367.0, 373.0, 379.0, 383.0,
    389.0, 397.0, 401.0, 409.0, 419.0, 421.0, 431.0, 433.0, 439.0, 443.0, 449.0,
    457.0, 461.0, 463.0, 467.0, 479.0, 487.0, 491.0, 499.0, 503.0, 509.0, 521.0,
    523.0, 541.0, 547.0, 557.0, 563.0, 569.0, 571.0, 577.0, 587.0, 593.0, 599.0,
    601.0, 607.0, 613.0, 617.0, 619.0, 631.0, 641.0, 643.0, 647.0, 653.0, 659.0,
    661.0, 673.0, 677.0, 683.0, 691.0, 701.0, 709.0, 719.0, 727.0, 733.0, 739.0,
    743.0, 751.0, 757.0, 761.0,
  ].map(v => v / 65536.0)
  y[0] = first
  y[40] = middle
  y[80] = last
  spectrum(regular_axis(0.0, 80.0, 81), y)
}

///|
test "sparse OD references cannot invent a signed peak at a true continuum contact" {
  let mask = Array::makei(81, i => i == 0 || i == 80)
  for v in [0.40625, 0.40624999999999994, 0.40625000000000006] {
    let raw = continuum_scan(169.0 / 256.0, v, 0.25)
    let a = absorbance(raw)
    let fit = masked_polynomial_baseline(a, mask, degree=1)
    let p = pipeline([Absorbance(false), PolynomialBaseline(mask, 1)])
    let r = pipeline_from_json(@json.parse(p.to_json().stringify())).run(raw).spectrum
    assert_eq(fit.corrected, r.values())
    let anchors = resample(r, [0.0, 40.0, 80.0])
    if v == 0.40625 {
      assert_eq(fit.corrected[40], 0.0)
      expect_degenerate(anchors, [RangeNormalize])
      assert_eq(transmittance(r).values()[40], 1.0)
    } else if v < 0.40625 {
      assert_eq(range_normalize(anchors).values(), [0.0, 1.0, 0.0])
      assert_true(transmittance(r).values()[40] < 1.0)
    } else {
      assert_eq(range_normalize(anchors).values(), [1.0, 0.0, 1.0])
      assert_true(
        try {
          ignore(transmittance(r))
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
test "selecting measured knots commutes with logarithms and differentiation" {
  for pair in [(13.0, 8.0), (29.0, 16.0), (59.0, 53.0), (271.0, 229.0)] {
    let (p, q) = pair
    let high = if p > 100.0 { 512.0 } else { 64.0 }
    let raw = continuum_scan(
      p * p / (high * high),
      p * q / (high * high),
      q * q / (high * high),
    )
    let axis = [0.0, 40.0, 80.0]
    let selected = resample(absorbance(raw), axis)
    assert_eq(selected.values(), absorbance(resample(raw, axis)).values())
    expect_degenerate(selected, [LocalPolynomial(3, 2, 1), RangeNormalize])
    expect_degenerate(selected, [LocalPolynomial(3, 2, 2), UnitVector])
  }
}

///|
test "non-midpoint contacts with shared composite scale and genuine neighbors" {
  let mask = Array::makei(81, i => i == 0 || i == 80)
  let t = continuum_scan(0.75 * 707281.0 / 1048576.0, 0.01, 0.75)
  let y = t.values()
  y[60] = 0.75 * 29.0 / 32.0
  let a = affine_intensity(absorbance(t.with_values(y)), 0.5, 0.125)
  assert_eq(masked_polynomial_baseline(a, mask, degree=1).corrected[60], 0.0)
  expect_degenerate(resample(a, [0.0, 60.0, 80.0]), [
    LocalPolynomial(3, 2, 1),
    RangeNormalize,
  ])
  y[60] = y[60] - 1.0 / 65536.0
  let b = affine_intensity(absorbance(t.with_values(y)), 0.5, 0.125)
  assert_true(masked_polynomial_baseline(b, mask, degree=1).corrected[60] > 0.0)
}

///|
test "OD zero calibration before local average preserves a straight transmitted response" {
  let x = regular_axis(0.0, 4.0, 5)
  for offset in [0.015625, 0.125, 0.5, 1.0] {
    for peak in [27.0, 26.999999999999996, 27.000000000000004] {
      let measurement = spectrum(x, [1.0, 8.0, 1.0, 8.0, peak])
      let a = pipeline([
          Absorbance(true),
          Affine(1.0, offset),
          LocalPolynomial(3, 0, 0),
          Transmittance(true),
          Crop(1.0, 3.0),
        ]).run(measurement).spectrum
      let area = integrate_band(a, 1.0, 3.0, remove_chord=true).area
      if peak == 27.0 {
        assert_eq(area, 0.0)
      } else {
        assert_true((area > 0.0) == (peak < 27.0) && area != 0.0)
      }
    }
  }
}

///|
test "fractional OD offset of averaged scans remains a common transmission multiplier" {
  let x = [0.0, 1.0, 2.0]
  for offset in [0.015625, 0.125, 0.5, 1.0] {
    let p = pipeline([Absorbance(true), Affine(1.0, offset)])
    let a = p.run(spectrum(x, [1.0, 2.0, 3.0])).spectrum
    for v in [12.0, 11.999999999999998, 12.000000000000002] {
      let b = p.run(spectrum(x, [4.0, 8.0, v])).spectrum
      let avg = summarize_batch([a, b]).mean_spectrum
      let t = transmittance(avg, percent=true)
      let area = integrate_band(t, 0.0, 2.0, remove_chord=true).area
      if v == 12.0 {
        assert_eq(area, 0.0)
      } else {
        assert_true((area > 0.0) == (v < 12.0) && area != 0.0)
      }
    }
  }
}
