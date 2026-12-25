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
  // Subtract the transform of zero before clipping (a common shift
  // commutes with averaging). log1p/expm1 retain weak positive counts.
  let base = 1.0 + @math.ln(2.0)
  let transformed = count_transform && max_abs(input.values) > 1.0e-16
  if count_transform {
    for i in 0..<n {
      if baseline[i] < 0.0 {
        raise Invalid("SNIP count transform requires nonnegative samples")
      }
      // Below machine precision the transform is linear to working accuracy.
      if transformed {
        let delta = baseline[i] / ((baseline[i] + 1.0).sqrt() + 1.0)
        baseline[i] = @math.ln_1p(@math.ln_1p(delta / 2.0) / base)
      }
    }
  }
  let original = baseline
  for iteration in 0..<half_window {
    let radius = if decreasing {
      half_window - iteration
    } else {
      iteration + 1
    }
    let previous = baseline
    let next = previous.copy()
    for i in radius..<(n - radius) {
      let average = (previous[i - radius] + previous[i + radius]) * 0.5
      if average < previous[i] {
        next[i] = average
      }
    }
    baseline = next
  }
  if transformed {
    for i in 0..<n {
      if baseline[i] == original[i] {
        baseline[i] = input.values[i]
      } else {
        let delta = 2.0 * @math.expm1(base * @math.expm1(baseline[i]))
        let inverse = checked_result(
          delta * (delta + 2.0),
          "inverse SNIP transform",
        )
        baseline[i] = if inverse < input.values[i] {
          inverse
        } else {
          input.values[i]
        }
      }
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
