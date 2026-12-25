///|
/// Apply a finite affine intensity calibration; scale may be negative.
pub fn affine_intensity(
  input : Spectrum,
  scale : Double,
  offset : Double,
) -> Spectrum raise SpectralError {
  finite(scale, "intensity scale")
  finite(offset, "intensity offset")
  let y = Array::make(input.length(), 0.0)
  if offset == 0.0 || scale == 0.0 {
    for i in 0..<input.length() {
      y[i] = checked_result(
        input.values[i] * scale + offset,
        "intensity calibration",
      )
    }
  } else {
    // Preserve the low product bits when a large dark offset is removed.
    let xe = grid_exponent(input.values)
    let se = grid_exponent([scale])
    let oe = grid_exponent([offset])
    let e = if xe + se < oe { xe + se } else { oe }
    let multiplier = grid_integer(scale, se) << (xe + se - e)
    let shift = grid_integer(offset, e)
    for i in 0..<input.length() {
      y[i] = grid_value(
        grid_integer(input.values[i], xe) * multiplier + shift,
        1N,
        e,
      )
    }
  }
  spectrum(input.axis, y)
}

///|
/// Standard normal variate using sample standard deviation (n-1).
pub fn snv(input : Spectrum) -> Spectrum raise SpectralError {
  let center = mean(input.values)
  // Work in scaled residual coordinates. The mean need not be exactly
  // representable, and the unscaled sample deviation could be subnormal.
  let y = input.values.map(fn(v) { v - center })
  let scale = max_abs(y)
  if scale == 0.0 {
    raise Numerical("SNV requires nonconstant intensities")
  }
  for i in 0..<y.length() {
    y[i] = y[i] / scale
  }
  let offset = mean(y)
  let deviation = sample_deviation(y)
  if deviation <= 1.0e-14 * (scaled_rms(input.values) / scale) {
    raise Numerical("SNV requires nonconstant intensities")
  }
  for i in 0..<y.length() {
    y[i] = (y[i] - offset) / deviation
  }
  spectrum(input.axis, y)
}

///|
/// Normalize the full vector to unit Euclidean norm, retaining sign.
pub fn unit_vector(input : Spectrum) -> Spectrum raise SpectralError {
  // Normalize in scaled coordinates; never round the full norm back into
  // the subnormal range before dividing by it.
  let scale = max_abs(input.values)
  if scale == 0.0 {
    raise Numerical("cannot normalize a zero spectrum")
  }
  let y = input.values.map(fn(v) { v / scale })
  let mut squares = 0.0
  for v in y {
    squares = squares + v * v
  }
  let norm = squares.sqrt()
  for i in 0..<y.length() {
    y[i] = y[i] / norm
  }
  spectrum(input.axis, y)
}

///|
/// Map min/max onto [0,1]. A constant spectrum is rejected explicitly.
pub fn range_normalize(input : Spectrum) -> Spectrum raise SpectralError {
  let mut low = input.values[0]
  let mut high = low
  for v in input.values {
    if v < low {
      low = v
    }
    if v > high {
      high = v
    }
  }
  let span = high - low
  if span == 0.0 {
    raise Numerical("constant spectrum has no range")
  }
  spectrum(input.axis, input.values.map(fn(v) { (v - low) / span }))
}

///|
/// Convert transmittance to absorbance. Values must lie in (0,1] (fraction)
/// or (0,100] (percent). Zero is rejected instead of being silently clipped.
pub fn absorbance(
  input : Spectrum,
  percent~ : Bool = false,
) -> Spectrum raise SpectralError {
  let denominator = if percent { 100.0 } else { 1.0 }
  let y = Array::make(input.length(), 0.0)
  for i in 0..<input.length() {
    let t = input.values[i]
    if t <= 0.0 || t > denominator {
      raise Invalid("transmittance outside physical interval")
    }
    // Do not round a tiny percent to zero. Near 100%, avoid cancellation
    // by using the exact deficit before dividing by 100.
    y[i] = if percent && t < 1.0 {
      2.0 - @math.log10(t)
    } else if percent && t >= 50.0 {
      -@math.ln_1p((t - 100.0) / 100.0) / @math.ln(10.0)
    } else {
      -@math.log10(t / denominator)
    }
  }
  spectrum(input.axis, y)
}

///|
/// Convert absorbance to fractional or percent transmittance.
pub fn transmittance(
  input : Spectrum,
  percent~ : Bool = false,
) -> Spectrum raise SpectralError {
  let scale = if percent { 100.0 } else { 1.0 }
  let y = Array::make(input.length(), 0.0)
  for i in 0..<input.length() {
    if input.values[i] < 0.0 {
      raise Invalid("physical absorbance must be nonnegative")
    }
    y[i] = checked_result(
      if percent && input.values[i] >= 2.0 {
        @math.pow(10.0, 2.0 - input.values[i])
      } else if percent && input.values[i] < 0.25 {
        100.0 + 100.0 * @math.expm1(-input.values[i] * @math.ln(10.0))
      } else {
        @math.pow(10.0, -input.values[i]) * scale
      },
      "transmittance",
    )
    if y[i] == 0.0 {
      raise Numerical("transmittance underflow")
    }
  }
  spectrum(input.axis, y)
}
