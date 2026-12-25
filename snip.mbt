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
  // Scale the shifted transform by an exact power of two so weak counts
  // next to normal counts survive division by the slope at zero.
  let unit = 1.3407807929942597e154 // 2^512
  let transformed = count_transform && max_abs(input.values) > 1.0e-16
  if count_transform {
    for i in 0..<n {
      if baseline[i] < 0.0 {
        raise Invalid("SNIP count transform requires nonnegative samples")
      }
      // Below machine precision the transform is linear to working accuracy.
      if transformed {
        baseline[i] = if baseline[i] < 1.0e-16 {
          baseline[i] * unit / (4.0 * base)
        } else {
          let delta = baseline[i] / ((baseline[i] + 1.0).sqrt() + 1.0)
          @math.ln_1p(@math.ln_1p(delta / 2.0) / base) * unit
        }
      }
    }
  }
  // The transform is monotone, but adjacent counts may map to the same
  // Double. Carry known physical levels through flat neighbor pairs and
  // unchanged positions. A negative sentinel means an inverse is needed.
  let mut levels = if transformed { input.values } else { [] }
  for iteration in 0..<half_window {
    let radius = if decreasing {
      half_window - iteration
    } else {
      iteration + 1
    }
    let previous = baseline
    let next = previous.copy()
    let next_levels = levels.copy()
    for i in radius..<(n - radius) {
      let average = (previous[i - radius] + previous[i + radius]) * 0.5
      if transformed &&
        levels[i - radius] >= 0.0 &&
        levels[i - radius] == levels[i + radius] {
        let level = levels[i - radius]
        if (levels[i] >= 0.0 && level < levels[i]) ||
          (levels[i] < 0.0 && average < previous[i]) {
          next[i] = average
          next_levels[i] = level
        }
      } else if average < previous[i] {
        next[i] = average
        if transformed {
          next_levels[i] = -1.0
        }
      }
    }
    baseline = next
    levels = next_levels
  }
  if transformed {
    for i in 0..<n {
      if levels[i] >= 0.0 {
        baseline[i] = levels[i]
      } else if baseline[i] < 1.0e-17 * unit {
        baseline[i] = baseline[i] * (4.0 * base) / unit
      } else {
        let delta = 2.0 * @math.expm1(base * @math.expm1(baseline[i] / unit))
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
