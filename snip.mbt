///|
// F(y) = log(H(y)), H(y) = 1 + log(1 + sqrt(1+y)).
// Keep the arithmetic midpoint and endpoint separation on the input
// grid. Distinct calibrated counts can round to the same Double; even
// for raw counts an earlier pass can leave a fractional clipping level.
fn count_midpoint(
  a : BigInt,
  b : BigInt,
  divisor : BigInt,
  exponent : Int32,
) -> BigInt raise SpectralError {
  if a == b {
    return a
  }
  let (left, right) = if a < b { (a, b) } else { (b, a) }
  let gap = grid_value(right - left, divisor, exponent)
  let lo = grid_value(left, divisor, exponent)
  let r = (1.0 + lo).sqrt()
  let s = (1.0 + lo + gap).sqrt()
  let dr = gap / (s + r)
  let h = 1.0 + @math.ln_1p(r)
  let dh = @math.ln_1p(dr / (1.0 + r))
  if gap > 1.0 + lo {
    // For widely separated counts H(mid) is the geometric mean. Work
    // up from the lower endpoint rather than subtracting large levels.
    let delta = dh / ((1.0 + dh / h).sqrt() + 1.0)
    let rise = (1.0 + r) * @math.expm1(delta)
    return left + grid_integer(rise * (2.0 * r + rise), exponent) * divisor
  }
  // AM(u,v) - GM(u,v) = ((v-u)/(sqrt(u)+sqrt(v)))^2 / 2.
  // Apply it first to H, then to 1+sqrt(1+y), then undo the square.
  let dh_root = dh / (h.sqrt() + (h + dh).sqrt())
  let ds_root = dr / ((1.0 + r).sqrt() + (1.0 + s).sqrt())
  // Scale tiny squared differences before multiplication. In this
  // branch expm1(z) and z agree to much better than Double precision.
  let tiny = dr < 1.0e-120
  let scale = if tiny { 1.3407807929942597e154 } else { 1.0 }
  let loss = if tiny {
    dh_root * scale * dh_root * 0.5
  } else {
    -@math.expm1(-0.5 * dh_root * dh_root)
  }
  let drop = ds_root * scale * ds_root * 0.5 +
    ((1.0 + r) * (1.0 + s)).sqrt() * loss
  let curvature = dr * scale * dr * 0.25 + drop * (r + s - drop / scale)
  let shift = if tiny { 512 } else { 0 }
  ((left + right) >> 1) - grid_integer(curvature, exponent + shift) * divisor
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
  // Reserve one bit per pass for exact bisection. For the count
  // transform also reserve space for a binary64 nonlinear correction,
  // including scaled subnormals. Only the correction itself is rounded.
  let base = if count_transform && grid.exponent > -1586 {
    -1586
  } else {
    grid.exponent
  }
  let e = base - half_window
  let original = grid.values.map(fn(v) { v << (grid.exponent - e) })
  let mut current = original
  for pass in 0..<half_window {
    let radius = if decreasing { half_window - pass } else { pass + 1 }
    let next = current.copy()
    for i in radius..<(n - radius) {
      let a = current[i - radius]
      let b = current[i + radius]
      if current[i] <= a && current[i] <= b {
        continue
      }
      let midpoint = if count_transform {
        count_midpoint(a, b, grid.divisor, e)
      } else {
        (a + b) >> 1
      }
      if midpoint < current[i] {
        next[i] = midpoint
      }
    }
    current = next
  }
  let baseline = Array::make(n, 0.0)
  let residual = Array::make(n, 0.0)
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
  (fit, Some({ ..grid, values: original, exponent: e, }))
}
