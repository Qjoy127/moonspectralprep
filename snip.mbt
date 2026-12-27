///|
// Error-free addition for finite levels: the second component is the part
// that would otherwise disappear when a midpoint is stored as a Double.
fn snip_sum(a : Double, b : Double) -> (Double, Double) {
  let sum = a + b
  let part = sum - a
  (sum, a - (sum - part) + (b - part))
}

///|
// The count transform is F(y) = log(H(y)), H(y) = 1 + log(1 + sqrt(1+y)).
// Compute F^-1((F(a)+F(b))/2) in physical units without ever subtracting
// two nearly equal transformed values. Inputs and outputs use the same
// power-of-two scale throughout clipping, including their low parts.
fn snip_midpoint(
  a : Double,
  a_low : Double,
  b : Double,
  b_low : Double,
  unit : Double,
) -> (Double, Double) {
  let (sum, error) = snip_sum(a, b)
  let tail = (error + (a_low + b_low)) * 0.5
  if a == b {
    return snip_sum(sum * 0.5, tail)
  }
  let lo = (if a < b { a } else { b }) / unit
  let hi = (if a < b { b } else { a }) / unit
  let r = (1.0 + lo).sqrt()
  let s = (1.0 + hi).sqrt()
  let dr = (hi - lo) / (s + r)
  let h = 1.0 + @math.ln_1p(r)
  let dh = @math.ln_1p(dr / (1.0 + r))
  if hi - lo > 1.0 + lo {
    // For widely separated counts compute the increase from the lower
    // endpoint. H(mid) is the geometric mean of H(lo) and H(hi).
    let delta = dh / ((1.0 + dh / h).sqrt() + 1.0)
    let rise = (1.0 + r) * @math.expm1(delta)
    return snip_sum(lo * unit, rise * (2.0 * r + rise) * unit)
  }
  // Near an arithmetic midpoint, retain the much smaller curvature term.
  // AM(u,v) - GM(u,v) = ((v-u)/(sqrt(u)+sqrt(v)))^2 / 2.
  // Apply it first to H, then to 1+sqrt(1+y), then undo the square.
  let dh_root = dh / (h.sqrt() + (h + dh).sqrt())
  let ds_root = dr / ((1.0 + r).sqrt() + (1.0 + s).sqrt())
  let drop = ds_root * ds_root * 0.5 -
    ((1.0 + r) * (1.0 + s)).sqrt() * @math.expm1(-0.5 * dh_root * dh_root)
  let curvature = dr * dr * 0.25 + drop * (r + s - drop)
  snip_sum(sum * 0.5, tail - curvature * unit)
}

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
  let (fit, _) = snip_fit(input, half_window, decreasing, count_transform)
  fit
}

///|
fn snip_fit(
  input : Spectrum,
  half_window : Int32,
  decreasing : Bool,
  count_transform : Bool,
) -> (BaselineResult, SampleGrid?) raise SpectralError {
  let n = input.length()
  if half_window < 1 || half_window > 2048 || 2 * half_window >= n {
    raise Invalid(
      "SNIP half window must be 1..2048 and smaller than half the signal",
    )
  }
  if count_transform && input.values.any(fn(y) { y < 0.0 }) {
    raise Invalid("SNIP count transform requires nonnegative samples")
  }
  if !count_transform && input.straight_in_index() {
    let fit = baseline_result(
      input.values,
      input.values.copy(),
      Array::make(n, 1.0),
      half_window,
      true,
      0.0,
    )
    return (fit, None)
  }
  let grid = input.sample_grid()
  if !count_transform {
    // Raw inputs need this too: subtracting a single background can
    // round equal peak spacings differently. One bit per synchronous
    // pass makes every midpoint exact, including for negative levels.
    let original = grid.values.map(fn(v) { v << half_window })
    let mut current = original
    for pass in 0..<half_window {
      let radius = if decreasing { half_window - pass } else { pass + 1 }
      let next = current.copy()
      for i in radius..<(n - radius) {
        let midpoint = (current[i - radius] + current[i + radius]) >> 1
        if midpoint < current[i] {
          next[i] = midpoint
        }
      }
      current = next
    }
    let baseline = Array::make(n, 0.0)
    let residual = Array::make(n, 0.0)
    let e = grid.exponent - half_window
    for i in 0..<n {
      baseline[i] = grid_value(current[i], grid.divisor, e)
      original[i] = original[i] - current[i]
      residual[i] = grid_value(original[i], grid.divisor, e)
    }
    let fit = baseline_result(
      input.values,
      baseline,
      Array::make(n, 1.0),
      half_window,
      true,
      0.0,
      residual~,
    )
    return (fit, Some({ ..grid, values: original, exponent: e, }))
  }
  // Leave room below the smallest subnormal for fractional clipping levels.
  // The input magnitude limit (1e100) also leaves ample headroom above.
  let unit = 1.3407807929942597e154 // 2^512
  let mut levels = input.values.map(fn(y) { y * unit })
  let mut low = Array::make(n, 0.0)
  // Start from the retained input rather than losing a calibration's
  // low part. Equal endpoint counts pass through the nonlinear midpoint
  // unchanged; keep the corresponding original index in that case.
  let mut source = Array::makei(n, fn(i) { i })
  if input.precise is Some(_) || input.projection is Some(_) {
    let exp = grid_exponent(input.values)
    let e = if exp < grid.exponent { exp } else { grid.exponent }
    for i in 0..<n {
      let err = (grid.values[i] << (grid.exponent - e)) -
        grid_integer(input.values[i], e) * grid.divisor
      low[i] = grid_value(err, grid.divisor, e + 512)
    }
  }
  for iteration in 0..<half_window {
    let radius = if decreasing {
      half_window - iteration
    } else {
      iteration + 1
    }
    let next = levels.copy()
    let next_low = low.copy()
    let next_source = source.copy()
    for i in radius..<(n - radius) {
      let left = i - radius
      let right = i + radius
      if levels[i] < levels[left] && levels[i] < levels[right] {
        continue
      }
      let (mid, tail) = snip_midpoint(
        levels[left],
        low[left],
        levels[right],
        low[right],
        unit,
      )
      if mid < levels[i] || (mid == levels[i] && tail < low[i]) {
        next[i] = mid
        next_low[i] = tail
        let a = source[left]
        let b = source[right]
        next_source[i] = if a >= 0 && b >= 0 && grid.values[a] == grid.values[b] {
          a
        } else {
          -1
        }
      }
    }
    levels = next
    low = next_low
    source = next_source
  }
  // The nonlinear midpoint is approximate. Preserve its two computed
  // parts through subtraction, not a rounded difference of Doubles.
  let hi_exp = grid_exponent(levels) - 512
  let lo_exp = grid_exponent(low) - 512
  let exp = if hi_exp < lo_exp { hi_exp } else { lo_exp }
  let e = if exp < grid.exponent { exp } else { grid.exponent }
  let shift = grid.exponent - e
  let values = Array::make(n, 0N)
  let baseline = input.values.copy()
  let residual = Array::make(n, 0.0)
  for i in 0..<n {
    if source[i] == i {
      continue
    }
    let clip = if source[i] >= 0 {
      grid.values[source[i]] << shift
    } else {
      (grid_integer(levels[i], e + 512) + grid_integer(low[i], e + 512)) *
      grid.divisor
    }
    let delta = (grid.values[i] << shift) - clip
    if delta > 0N {
      values[i] = delta
      baseline[i] = grid_value(clip, grid.divisor, e)
      residual[i] = grid_value(delta, grid.divisor, e)
    }
  }
  let fit = baseline_result(
    input.values,
    baseline,
    Array::make(n, 1.0),
    half_window,
    true,
    0.0,
    residual~,
  )
  (fit, Some({ ..grid, values, exponent: e, }))
}
