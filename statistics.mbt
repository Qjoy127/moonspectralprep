///|
/// Sum the binary samples before rounding; opposite large values may cancel
/// at more than one scale, beyond what a single compensation term can hold.
pub fn stable_sum(values : Array[Double]) -> Double raise SpectralError {
  validate_values(values, 1)
  grid_average(values, 1)
}

///|
fn grid_average(
  values : Array[Double],
  divisor : Int32,
) -> Double raise SpectralError {
  let e = grid_exponent(values)
  let mut sum = 0N
  for v in values {
    sum = sum + grid_integer(v, e)
  }
  grid_value(sum, BigInt::from_int(divisor), e)
}

///|
// Shared by the QA metric and the independent Whittaker objective.
fn second_difference(
  a : Double,
  b : Double,
  c : Double,
) -> Double raise SpectralError {
  grid_average([a, -2.0 * b, c], 1)
}

///|
fn checked_result(x : Double, label : String) -> Double raise SpectralError {
  if x.is_nan() || x.is_inf() {
    raise Numerical(label + " overflow or nonfinite result")
  }
  x
}

///|
pub fn mean(values : Array[Double]) -> Double raise SpectralError {
  validate_values(values, 1)
  // Even a correctly rounded sum divided by n can be one ulp off.
  let first = values[0]
  for v in values {
    if v != first {
      return grid_average(values, values.length())
    }
  }
  first
}

///|
/// Sample deviation. Normalize before the second centering step: the
/// residual mean need not be representable in the original units.
pub fn sample_deviation(values : Array[Double]) -> Double raise SpectralError {
  validate_values(values, 2)
  let center = mean(values)
  let residuals = values.map(fn(v) { v - center })
  let scale = max_abs(residuals)
  if scale == 0.0 {
    return 0.0
  }
  for i in 0..<residuals.length() {
    residuals[i] = residuals[i] / scale
  }
  let offset = mean(residuals)
  let mut squares = 0.0
  for v in residuals {
    let d = v - offset
    squares = squares + d * d
  }
  checked_result(
    scale * (squares / (values.length() - 1).to_double()).sqrt(),
    "deviation",
  )
}

///|
pub fn root_mean_square(values : Array[Double]) -> Double raise SpectralError {
  validate_values(values, 1)
  scaled_rms(values)
}

///|
fn max_abs(values : Array[Double]) -> Double {
  let mut scale = 0.0
  for v in values {
    if v.abs() > scale {
      scale = v.abs()
    }
  }
  scale
}

///|
fn scaled_rms(values : Array[Double]) -> Double raise SpectralError {
  let scale = max_abs(values)
  if scale == 0.0 {
    return 0.0
  }
  let mut squares = 0.0
  for v in values {
    let r = v / scale
    squares = squares + r * r
  }
  checked_result(scale * (squares / values.length().to_double()).sqrt(), "rms")
}

///|
/// Linear interpolation quantile at p*(n-1), on an owned sorted copy.
pub fn quantile(
  values : Array[Double],
  probability : Double,
) -> Double raise SpectralError {
  validate_values(values, 1)
  finite(probability, "probability")
  if probability < 0.0 || probability > 1.0 {
    raise Invalid("probability outside [0,1]")
  }
  interpolated_quantile(values, probability)
}

///|
fn interpolated_quantile(
  values : Array[Double],
  probability : Double,
) -> Double raise SpectralError {
  let sorted = values.copy()
  sorted.sort()
  let position = probability * (sorted.length() - 1).to_double()
  let lower = position.to_int()
  if lower == sorted.length() - 1 {
    return sorted[lower]
  }
  let fraction = position - lower.to_double()
  let a = sorted[lower]
  let b = sorted[lower + 1]
  if fraction == 0.0 || a == b {
    return a
  }
  let e = grid_exponent([a, b])
  let f = grid_exponent([fraction])
  let denominator = 1N << -f
  let weight = grid_integer(fraction, f)
  grid_value(
    (denominator - weight) * grid_integer(a, e) + weight * grid_integer(b, e),
    denominator,
    e,
  )
}

///|
/// Median absolute deviation; no Gaussian scale factor is applied.
pub fn median_absolute_deviation(
  values : Array[Double],
) -> Double raise SpectralError {
  validate_values(values, 1)
  let e = grid_exponent(values)
  grid_mad(values.map(fn(v) { grid_integer(v, e) }), e)
}

///|
// The array is scratch storage, not caller-owned samples. Sort before
// rounding even when the samples themselves are first differences.
fn grid_mad(data : Array[BigInt], e : Int32) -> Double raise SpectralError {
  data.sort()
  let hi = data.length() / 2
  let lo = (data.length() - 1) / 2
  let center = data[hi] + data[lo]
  for i in 0..<data.length() {
    data[i] = (2N * data[i] - center).abs()
  }
  data.sort()
  grid_value(data[lo] + data[hi], 4N, e)
}

///|
fn relative_difference(
  next : Array[Double],
  previous : Array[Double],
) -> Double raise SpectralError {
  let delta = Array::makei(next.length(), fn(i) { next[i] - previous[i] })
  let scale = max_abs(previous)
  if scale == 0.0 {
    return scaled_rms(delta)
  }
  // The sample counts cancel. Rescale both arrays together before taking
  // norms, including the case where either absolute RMS rounds to zero.
  // Even the smallest nonzero Double becomes normal, and the sample
  // bound (1e100) leaves ample headroom for the largest difference.
  if scale < 1.0e-150 || max_abs(delta) < 1.0e-150 {
    let denominator = scaled_rms(previous.map(fn(v) { v * 1.0e150 }))
    for i in 0..<delta.length() {
      delta[i] = delta[i] * 1.0e150
    }
    return checked_result(scaled_rms(delta) / denominator, "relative change")
  }
  checked_result(scaled_rms(delta) / scaled_rms(previous), "relative change")
}

///|
/// Relative RMS difference, with absolute RMS fallback for a zero reference.
pub fn relative_rms(
  next : Array[Double],
  previous : Array[Double],
) -> Double raise SpectralError {
  validate_values(next, 1)
  validate_values(previous, 1)
  if next.length() != previous.length() {
    raise Invalid("relative RMS lengths differ")
  }
  relative_difference(next, previous)
}
