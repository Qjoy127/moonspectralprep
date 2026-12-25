///|
/// Compensated sum reduces cancellation without changing sample order.
pub fn stable_sum(values : Array[Double]) -> Double raise SpectralError {
  validate_values(values, 1)
  compensated_sum(values)
}

///|
fn compensated_sum(values : Array[Double]) -> Double raise SpectralError {
  let mut sum = 0.0
  let mut correction = 0.0
  for value in values {
    let next = sum + value
    let lost = if sum.abs() >= value.abs() {
      sum - next + value
    } else {
      value - next + sum
    }
    correction = correction + lost
    sum = next
  }
  checked_result(sum + correction, "sum")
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
      return compensated_sum(values) / values.length().to_double()
    }
  }
  first
}

///|
// Keep the residual mean separate: adding it to a large center can round
// straight back to that center and manufacture a nonzero covariance.
fn centering_error(
  values : Array[Double],
  center : Double,
) -> Double raise SpectralError {
  compensated_sum(values.map(fn(v) { v - center })) /
  values.length().to_double()
}

///|
/// Sample standard deviation, using a second pass and scaled differences.
pub fn sample_deviation(values : Array[Double]) -> Double raise SpectralError {
  validate_values(values, 2)
  let center = mean(values)
  let residuals = values.map(fn(value) { value - center })
  let offset = compensated_sum(residuals) / values.length().to_double()
  let mut scale = 0.0
  let mut squares = 1.0
  for value in residuals {
    let d = (value - offset).abs()
    if d > 0.0 {
      if scale < d {
        let ratio = scale / d
        squares = 1.0 + squares * ratio * ratio
        scale = d
      } else {
        let ratio = d / scale
        squares = squares + ratio * ratio
      }
    }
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
// Measure from the nearer endpoint, preserving constants and both endpoints.
// The input magnitude bound leaves ample headroom for the difference.
fn linear_value(a : Double, b : Double, fraction : Double) -> Double {
  if fraction <= 0.5 {
    a + fraction * (b - a)
  } else {
    b + (1.0 - fraction) * (a - b)
  }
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
) -> Double {
  let sorted = values.copy()
  sorted.sort()
  let position = probability * (sorted.length() - 1).to_double()
  let lower = position.to_int()
  if lower == sorted.length() - 1 {
    return sorted[lower]
  }
  let fraction = position - lower.to_double()
  linear_value(sorted[lower], sorted[lower + 1], fraction)
}

///|
/// Median absolute deviation; no Gaussian scale factor is applied.
pub fn median_absolute_deviation(
  values : Array[Double],
) -> Double raise SpectralError {
  validate_values(values, 1)
  difference_mad(values)
}

///|
fn difference_mad(values : Array[Double]) -> Double {
  let median = interpolated_quantile(values, 0.5)
  interpolated_quantile(values.map(fn(v) { (v - median).abs() }), 0.5)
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
