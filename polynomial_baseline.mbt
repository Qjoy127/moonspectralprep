///|
// A polynomial in the model space has zero projection residual. A rounded
// QR evaluation can still leave a few ulps for SNV to amplify. Try an
// independent Newton representation on spaced knots, but only accept it
// if it reproduces *every* selected observation exactly. No threshold is
// applied to the measured residuals, including peaks outside the mask.
fn verified_background(
  input : Spectrum,
  selected : Array[Bool],
  axis : Array[Double],
  values : Array[Double],
  degree : Int32,
  qr : Array[Double],
) -> Array[Double] {
  let last = axis.length() - 1
  // Work in units of the finest selected spacing. This keeps integer
  // channel coordinates exact even when the physical step is 3 or 7,
  // whose reciprocals cannot be represented by a binary float.
  let mut unit = axis[1] - axis[0]
  for j in 2..<axis.length() {
    if axis[j] - axis[j - 1] < unit {
      unit = axis[j] - axis[j - 1]
    }
  }
  let knots = Array::makei(degree + 1, fn(j) {
    (axis[j * last / degree] - axis[0]) / unit
  })
  let diff = Array::makei(degree + 1, fn(j) { values[j * last / degree] })
  for order in 1..<(degree + 1) {
    for k in 0..<(degree + 1 - order) {
      let j = degree - k
      diff[j] = (diff[j] - diff[j - 1]) / (knots[j] - knots[j - order])
    }
  }
  let magnitude = max_abs(values)
  let candidate = Array::make(input.length(), 0.0)
  for i in 0..<input.length() {
    let x = (input.axis[i] - axis[0]) / unit
    let mut v = diff[degree]
    for k in 0..<degree {
      let j = degree - k - 1
      v = diff[j] + (x - knots[j]) * v
    }
    // Reject ill-conditioned interpolation or extrapolation, even if all
    // the knots match. The checked least-squares fit is always available.
    if v.is_nan() ||
      v.is_inf() ||
      (selected[i] && v != input.values[i]) ||
      (v - qr[i]).abs() > 1.0e-10 * (magnitude + qr[i].abs()) {
      return qr
    }
    candidate[i] = v
  }
  candidate
}

///|
/// Fit only user-selected background samples, then evaluate across all peaks.
/// True means include. No implicit automatic peak exclusion is performed.
pub fn masked_polynomial_baseline(
  input : Spectrum,
  selected : Array[Bool],
  degree~ : Int32 = 2,
) -> BaselineResult raise SpectralError {
  if selected.length() != input.length() {
    raise Invalid("background mask length differs")
  }
  let axis : Array[Double] = []
  let values : Array[Double] = []
  for i in 0..<input.length() {
    if selected[i] {
      axis.push(input.axis[i])
      values.push(input.values[i])
    }
  }
  // Validate original measurements and retain the usual rank check.
  let fit = fit_polynomial(axis, values, degree)
  let qr = Array::make(input.length(), 0.0)
  for i in 0..<input.length() {
    qr[i] = fit.evaluate(input.axis[i])
  }
  let baseline = if degree == 0 {
    qr
  } else {
    verified_background(input, selected, axis, values, degree, qr)
  }
  let weights = selected.map(fn(v) { if v { 1.0 } else { 0.0 } })
  baseline_result(input.values, baseline, weights, 1, true, 0.0)
}

///|
/// Build a mask by including closed physical-coordinate intervals.
/// The union is evaluated once; overlapping intervals never duplicate points.
pub fn interval_mask(
  input : Spectrum,
  intervals : Array[(Double, Double)],
) -> Array[Bool] raise SpectralError {
  if intervals.length() == 0 || intervals.length() > 256 {
    raise Budget("need 1..256 mask intervals")
  }
  let mask = Array::make(input.length(), false)
  for interval in intervals {
    let (left, right) = interval
    finite(left, "mask left")
    finite(right, "mask right")
    if left > right {
      raise Invalid("mask interval is reversed")
    }
    for i in 0..<input.length() {
      if input.axis[i] >= left && input.axis[i] <= right {
        mask[i] = true
      }
    }
  }
  mask
}
