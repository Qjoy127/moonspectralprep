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
  let fit = fit_polynomial(axis, values, degree)
  let baseline = Array::make(input.length(), 0.0)
  for i in 0..<input.length() {
    baseline[i] = fit.evaluate(input.axis[i])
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
