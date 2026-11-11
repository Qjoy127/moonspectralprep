///|
/// Statistics-sensitive nonlinear iterative peak clipping. Uses synchronous
/// neighbors, leaves unavailable edge pairs unchanged, and optionally applies
/// the log(log(sqrt(y+1)+1)+1) count transform. Transformed input must be >= 0.
pub fn snip(
  input : Spectrum,
  half_window~ : Int32 = 20,
  decreasing~ : Bool = true,
  count_transform~ : Bool = false,
) -> BaselineResult raise SpectralError {
  let n = input.length()
  if half_window < 1 || half_window > 2048 || 2 * half_window >= n {
    raise Invalid(
      "SNIP half window must be 1..2048 and smaller than half the signal",
    )
  }
  let mut baseline = input.values.copy()
  if count_transform {
    for i in 0..<n {
      if baseline[i] < 0.0 {
        raise Invalid("SNIP count transform requires nonnegative samples")
      }
      baseline[i] = @math.ln(@math.ln((baseline[i] + 1.0).sqrt() + 1.0) + 1.0)
    }
  }
  for iteration in 0..<half_window {
    let radius = if decreasing {
      half_window - iteration
    } else {
      iteration + 1
    }
    let previous = baseline
    let next = previous.copy()
    for i in radius..<(n - radius) {
      let average = previous[i - radius] * 0.5 + previous[i + radius] * 0.5
      if average < previous[i] {
        next[i] = average
      }
    }
    baseline = next
  }
  if count_transform {
    for i in 0..<n {
      let inverse = @math.exp(@math.exp(baseline[i]) - 1.0) - 1.0
      baseline[i] = checked_result(
        inverse * inverse - 1.0,
        "inverse SNIP transform",
      )
    }
  }
  baseline_result(
    input.values,
    baseline,
    Array::make(n, 1.0),
    half_window,
    true,
    0.0,
  )
}
