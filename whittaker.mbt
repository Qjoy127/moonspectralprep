///|
fn validate_weight(weight : Double) -> Unit raise SpectralError {
  finite(weight, "weight")
  if weight < 1.0e-8 || weight > 1.0e8 {
    raise Invalid("weights must lie in [1e-8,1e8]")
  }
}

///|
/// Solve (W + lambda D2' D2) z = W y using a banded factorization.
/// The penalty is in sample-index coordinates; use a common uniform axis for
/// physically comparable fits. Positive weights keep the system definite.
pub fn whittaker(
  values : Array[Double],
  weights : Array[Double],
  lambda : Double,
) -> Array[Double] raise SpectralError {
  validate_iteration_options(iteration_options(lambda~))
  let data = penalty_data(values)
  let (baseline, residual) = data.solve(weights, lambda)
  if data.scale > 0.0 {
    data.refine_residual(weights, lambda, baseline, residual)
  }
  baseline.map(fn(v) { v / data.multiplier })
}

///|
priv struct PenaltyData {
  // Only belongs to the current set of solved weights.
  mut signs : Array[Int32]
  mut resolved : SampleGrid?
  mut scaled_update : Array[Double]?
  nonlinear : Bool
  samples : SampleGrid
  observed : Array[Double]
  trend : Array[Double]
  departure : Array[Double]
  scale : Double
  multiplier : Double
}

///|
fn residual_sign(v : BigInt) -> Int32 {
  if v.is_zero() {
    0
  } else if v < 0N {
    -1
  } else {
    1
  }
}

///|
// An underflowed observation has zero magnitude for the logistic update,
// but it still contributes one member to the negative population.
fn PenaltyData::negative_samples(
  self : PenaltyData,
  residual : Array[Double],
) -> Array[Double] {
  let out : Array[Double] = []
  for i in 0..<residual.length() {
    if residual[i] < 0.0 ||
      (residual[i] == 0.0 && !self.signs.is_empty() && self.signs[i] < 0) {
      out.push(residual[i])
    }
  }
  out
}

///|
// D2 kills linear drift. Compute the departure without first rounding
// either the slope or the trend; reuse it for every reweighting step.
fn penalty_data(
  values : Array[Double],
  precise? : SampleGrid,
) -> PenaltyData raise SpectralError {
  validate_values(values, 3)
  let n = values.length()
  let peak = max_abs(values)
  // Power-of-two changes of units preserve the shape of subnormal signals
  // and leave headroom for statistics on large residuals.
  let multiplier = if peak < 1.0e-100 {
    (1623UL << 52).reinterpret_as_double()
  } else if peak > 1.0e80 {
    (923UL << 52).reinterpret_as_double()
  } else {
    1.0
  }
  let observed = values.map(fn(y) { y * multiplier })
  let trend = observed.copy()
  let departure = Array::make(n, 0.0)
  // A calibrated observation may be much larger than its signal. Remove
  // the linear trend before rounding, including for interpolated data.
  let samples : SampleGrid = match precise {
    Some(g) => { ..g, exponent: g.exponent + grid_exponent([multiplier]), }
    None => {
      let e = grid_exponent(observed)
      {
        values: observed.map(fn(y) { grid_integer(y, e) }),
        divisor: 1N,
        exponent: e,
      }
    }
  }
  let span = BigInt::from_int(n - 1)
  let divisor = span * samples.divisor
  let first = samples.values[0]
  let delta = samples.values[n - 1] - first
  let mut line = first * span
  let mut nonlinear = false
  for i in 1..<(n - 1) {
    line = line + delta
    let residual = samples.values[i] * span - line
    if !residual.is_zero() {
      nonlinear = true
    }
    trend[i] = grid_value(line, divisor, samples.exponent)
    departure[i] = grid_value(residual, divisor, samples.exponent)
  }
  {
    signs: [],
    resolved: None,
    scaled_update: None,
    nonlinear,
    samples,
    observed,
    trend,
    departure,
    scale: max_abs(departure),
    multiplier,
  }
}

///|
// Reversing both axes leaves D2' D2 unchanged. If both the driving
// signal and weights are mirrored, uniqueness forces a mirrored solution.
// Restore it before residual statistics can amplify factorization noise.
fn restore_symmetry(
  signal : Array[Double],
  weights : Array[Double],
  solution : Array[Double],
) -> Unit {
  let n = signal.length()
  for i in 0..<(n / 2) {
    let j = n - 1 - i
    if signal[i] != signal[j] || weights[i] != weights[j] {
      return
    }
  }
  for i in 0..<(n / 2) {
    let j = n - 1 - i
    let value = (solution[i] + solution[j]) / 2.0
    solution[i] = value
    solution[j] = value
  }
}

///|
fn PenaltyData::solve(
  self : PenaltyData,
  weights : Array[Double],
  lambda : Double,
) -> (Array[Double], Array[Double]) raise SpectralError {
  self.signs = []
  self.resolved = None
  let n = self.observed.length()
  if weights.length() != n {
    raise Invalid("weights length differs")
  }
  let mut min_weight = weights[0]
  for w in weights {
    validate_weight(w)
    if w < min_weight {
      min_weight = w
    }
  }
  if self.scale == 0.0 {
    return (self.observed.copy(), Array::make(n, 0.0))
  }
  if lambda <= 0.01 * min_weight {
    // When z is nearly y, solve for (y-z)/lambda directly instead of
    // subtracting two nearly equal values. The same band matrix applies.
    let rhs = Array::make(n, 0.0)
    for i in 0..<(n - 2) {
      let y = self.samples.values
      let d = grid_value(
        y[i] - 2N * y[i + 1] + y[i + 2],
        self.samples.divisor,
        self.samples.exponent,
      )
      rhs[i] = rhs[i] + d
      rhs[i + 1] = rhs[i + 1] - 2.0 * d
      rhs[i + 2] = rhs[i + 2] + d
    }
    let residual = whittaker_cholesky(rhs, weights, lambda, weighted=true)
    restore_symmetry(rhs, weights, residual)
    let baseline = self.observed.copy()
    for i in 0..<n {
      residual[i] = residual[i] * lambda
      baseline[i] = baseline[i] - residual[i]
    }
    return (baseline, residual)
  }
  let rhs = self.departure.map(fn(d) { d / self.scale })
  let result = if lambda > 1.0e6 * min_weight {
    whittaker_qr(rhs, weights, lambda)
  } else {
    whittaker_cholesky(rhs, weights, lambda)
  }
  restore_symmetry(self.departure, weights, result)
  for i in 0..<n {
    let fit = self.scale * result[i]
    rhs[i] = checked_result(self.departure[i] - fit, "baseline residual")
    result[i] = checked_result(
      if rhs[i].abs() < fit.abs() {
        self.observed[i] - rhs[i]
      } else {
        self.trend[i] + fit
      },
      "restored baseline",
    )
  }
  (result, rhs)
}

///|
// A contact is an equality, not a small arbitrary number. For an ambiguous
// solve with bounded determinant size, eliminate the two bands using
// integer leading minors. There is no dense matrix. Each division by the
// previous minor is exact (fraction-free symmetric elimination).
fn PenaltyData::exact_fit(
  self : PenaltyData,
  weights : Array[Double],
  lambda : Double,
  baseline : Array[Double],
  residual : Array[Double],
) -> Bool raise SpectralError {
  let n = weights.length()
  if n > 512 {
    return false
  }
  let we = grid_exponent(weights)
  let le = grid_exponent([lambda])
  let unit = if le < we { le } else { we }
  let penalty = grid_integer(lambda, unit)
  let w = weights.map(fn(v) { grid_integer(v, unit) })
  for v in w {
    if (v + 16N * penalty).bit_length() * n > 8192 {
      return false
    }
  }
  // After elimination, row i consists of the leading minor, one upper
  // band, and penalty times the preceding minor on the second upper band.
  let minor = Array::make(n, 1N)
  let upper = Array::make(n, 0N)
  let rhs = Array::make(n, 0N)
  let y = self.samples.values
  for i in 0..<n {
    let prev = if i > 0 { minor[i - 1] } else { 1N }
    let before = if i > 1 { minor[i - 2] } else { 1N }
    let cross = if i > 0 { upper[i - 1] } else { 0N }
    let mut diag = w[i]
    if i >= 2 {
      diag = diag + penalty
    }
    if i + 2 < n {
      diag = diag + penalty
    }
    if i > 0 && i + 1 < n {
      diag = diag + 4N * penalty
    }
    let first = if i == 0 || i + 2 == n { -2N * penalty } else { -4N * penalty }
    let mut d = diag * before
    let mut b = w[i] * y[i] * before
    if i >= 2 {
      let earlier = if i >= 3 { minor[i - 3] } else { 1N }
      d = d - penalty * penalty * earlier
      b = b - penalty * rhs[i - 2]
    }
    minor[i] = (d * prev - cross * cross) / before
    upper[i] = first * prev - penalty * cross
    if i > 0 {
      b = (b * prev - cross * rhs[i - 1]) / before
    }
    rhs[i] = b
  }
  let det = minor[n - 1]
  let divisor = det * self.samples.divisor
  for j in 0..<n {
    let i = n - 1 - j
    let mut b = rhs[i] * det
    if i + 1 < n {
      b = b - upper[i] * rhs[i + 1]
    }
    if i + 2 < n {
      let prev = if i > 0 { minor[i - 1] } else { 1N }
      b = b - penalty * prev * rhs[i + 2]
    }
    rhs[i] = b / minor[i]
    baseline[i] = grid_value(rhs[i], divisor, self.samples.exponent)
    residual[i] = grid_value(
      y[i] * det - rhs[i],
      divisor,
      self.samples.exponent,
    )
  }
  for i in 0..<n {
    rhs[i] = y[i] * det - rhs[i]
  }
  self.signs = rhs.map(residual_sign)
  self.resolved = Some({
    values: rhs,
    divisor,
    exponent: self.samples.exponent - grid_exponent([self.multiplier]),
  })
  true
}

///|
// Compute D2' D2 without ever restoring a large common baseline.
fn penalty_product(y : Array[BigInt]) -> Array[BigInt] {
  let out = Array::make(y.length(), 0N)
  for i in 0..<(y.length() - 2) {
    let d = y[i] - 2N * y[i + 1] + y[i + 2]
    out[i] = out[i] + d
    out[i + 1] = out[i + 1] - 2N * d
    out[i + 2] = out[i + 2] + d
  }
  out
}

///|
// Weight updates depend on the sign of each contact, not on the average
// accuracy of a preliminary fit. Solve once per iteration, before deciding
// on the next weights. The result constructor never changes that solution.
fn PenaltyData::iteration_fit(
  self : PenaltyData,
  weights : Array[Double],
  lambda : Double,
) -> (Array[Double], Array[Double]) raise SpectralError {
  self.signs = []
  self.resolved = None
  for weight in weights {
    validate_weight(weight)
  }
  let baseline = self.observed.copy()
  let residual = Array::make(baseline.length(), 0.0)
  self.scaled_update = None
  if self.nonlinear {
    self.refine_residual(weights, lambda, baseline, residual)
    if self.resolved is Some(grid) {
      self.keep_update_scale(grid.values, grid.divisor, residual)
    }
  }
  (baseline, residual)
}

///|
// The arPLS logistic update is invariant under a common positive scale.
// Leave room for the RMS, the relative deviation cutoff and rounding.
// Recover the scale from the numerators *before* binary64 conversion;
// multiplying a vector already rounded to zero cannot recover its spread.
fn PenaltyData::keep_update_scale(
  self : PenaltyData,
  numerators : Array[BigInt],
  divisor : BigInt,
  residual : Array[Double],
) -> Unit raise SpectralError {
  if max_abs(residual) >= 1.0e-280 {
    return
  }
  let mut width = 0
  for v in numerators {
    let bits = v.abs().bit_length()
    if bits > width {
      width = bits
    }
  }
  if width == 0 {
    return
  }
  let scale = divisor.bit_length() - width
  let update = Array::make(residual.length(), 0.0)
  for i in 0..<residual.length() {
    if self.signs[i] != 0 {
      update[i] = grid_value(numerators[i], divisor, scale)
    }
  }
  self.scaled_update = Some(update)
}

///|
// A single binary64 defect correction can still leave a one-ulp step
// across a long plateau. Solve A r = lambda D2' D2 y directly instead.
// For long spectra use fixed guard bits, not minors growing with n. Each
// Schur update touches just two rows. No dense factor or inverse is formed.
fn PenaltyData::refine_residual(
  self : PenaltyData,
  weights : Array[Double],
  lambda : Double,
  baseline : Array[Double],
  residual : Array[Double],
) -> Unit raise SpectralError {
  if self.exact_fit(weights, lambda, baseline, residual) {
    return
  }
  let center = odd_contact(self.samples.values, weights)
  let previous = Array::make(weights.length(), (0, 0))
  let mut bits = 160
  while bits > 0 {
    bits = self.guarded_residual(
      weights, lambda, baseline, residual, bits, center, previous,
    )
  }
}

///|
// Reflection commutes with the penalty. With symmetric weights and a
// constant sum of mirrored observations the residual is odd. Check the
// original grid exactly: a one-ulp perturbation must break this certificate.
fn odd_contact(y : Array[BigInt], weights : Array[Double]) -> Int32 {
  let n = y.length()
  if n % 2 == 0 {
    return -1
  }
  let sum = 2N * y[n / 2]
  for i in 0..<(n / 2) {
    let j = n - i - 1
    if weights[i] != weights[j] || y[i] + y[j] != sum {
      return -1
    }
  }
  n / 2
}

///|
// A very long unforced tail can cross the subnormal range many times
// over. Store a row as v * 2^(-shift); add local fractional bits before
// division instead of growing the entire matrix with the tail length.
fn band_quotient(
  v : BigInt,
  shift : Int32,
  divisor : BigInt,
  precision : Int32,
) -> (BigInt, Int32) {
  if v.is_zero() {
    return (0N, 0)
  }
  let add = precision + divisor.bit_length() - v.abs().bit_length()
  if add > 0 {
    ((v << add) / divisor, shift + add)
  } else if shift == 0 || add == 0 {
    (v / divisor, shift)
  } else {
    let drop = if -add < shift { -add } else { shift }
    (v / (divisor << drop), shift - drop)
  }
}

///|
// Subtract scaled rows without allocating a shift proportional to the
// distance between two isolated peaks. Omit only a term that lies below
// the retained precision of the larger one and cannot cancel it.
fn band_subtract(
  a : (BigInt, Int32),
  b : (BigInt, Int32),
  precision : Int32,
) -> (BigInt, Int32) {
  let (x, i) = a
  let (y, j) = b
  if y.is_zero() {
    return a
  }
  if x.is_zero() {
    return (-y, j)
  }
  if i == j {
    return (x - y, i)
  }
  if i > j {
    if i - j > x.abs().bit_length() + precision {
      return (-y, j)
    }
    (x - (y << (i - j)), i)
  } else {
    if j - i > y.abs().bit_length() + precision {
      return a
    }
    ((x << (j - i)) - y, j)
  }
}

///|
// Propose a small common denominator from the continued fractions of
// the fractional parts. At each row only the missing factor is needed.
// The 40-bit budget bounds work on general data. The 42-bit proximity
// is only a search heuristic: it never establishes equality or a sign.
fn rational_multiplier(rhs : Array[BigInt], shift : Int32) -> BigInt? {
  let unit = 1N << shift
  let tolerance = unit >> 42
  let mut common = 1N
  for v in rhs {
    let mut b = v.abs() * common % unit
    if unit - b < b {
      b = unit - b
    }
    if b <= tolerance {
      continue
    }
    let mut a = unit
    let mut prev = 0N
    let mut q = 1N
    while b > tolerance {
      let t = a / b
      let next = prev + t * q
      if (next * common).bit_length() > 40 {
        return None
      }
      prev = q
      q = next
      let rest = a - t * b
      a = b
      b = rest
    }
    common = common * q
  }
  Some(common)
}

///|
// Verify the entire rational candidate in the original equations with
// integers, including the free ends. Positive weights imply uniqueness.
fn PenaltyData::certify_grid(
  self : PenaltyData,
  rhs : Array[BigInt],
  w : Array[BigInt],
  penalty : BigInt,
  bits : Int32,
  drop : Int32,
  factor : BigInt,
  baseline : Array[Double],
  residual : Array[Double],
) -> Bool raise SpectralError {
  let n = rhs.length()
  let half = 1N << (drop - 1)
  let r = rhs.map(fn(v) {
    let a = (v.abs() * factor + half) >> drop
    if v < 0N {
      -a
    } else {
      a
    }
  })
  let z = Array::makei(n, fn(i) {
    ((self.samples.values[i] * factor) << (bits - drop)) - r[i]
  })
  let d = penalty_product(z)
  for i in 0..<n {
    if d[i] * penalty != r[i] * w[i] {
      return false
    }
  }
  let unit = self.samples.exponent + drop - bits
  let divisor = self.samples.divisor * factor
  self.resolved = Some({
    values: r,
    divisor,
    exponent: unit - grid_exponent([self.multiplier]),
  })
  self.signs = r.map(residual_sign)
  for i in 0..<n {
    residual[i] = grid_value(r[i], divisor, unit)
    baseline[i] = grid_value(z[i], divisor, unit)
  }
  true
}

///|
// Return zero when finished, otherwise the precision for a fresh solve.
// Releasing each set of bands before the next keeps storage linear.
fn PenaltyData::guarded_residual(
  self : PenaltyData,
  weights : Array[Double],
  lambda : Double,
  baseline : Array[Double],
  residual : Array[Double],
  guard_bits : Int32,
  center : Int32,
  previous : Array[(Int32, Int32)],
) -> Int32 raise SpectralError {
  let n = weights.length()
  let we = grid_exponent(weights)
  let le = grid_exponent([lambda])
  let unit = if le < we { le } else { we }
  let penalty = grid_integer(lambda, unit)
  let w = weights.map(fn(v) { grid_integer(v, unit) })
  // When lambda is tiny relative to the weights, allocate additional
  // fractional bits for the residual, which can be much smaller than y.
  let mut extra = 0
  for weight in w {
    let gap = weight.bit_length() - penalty.bit_length()
    if gap > extra {
      extra = gap
    }
  }
  let bits = guard_bits + extra
  let q = penalty << guard_bits
  let diag = w.map(fn(v) { v << guard_bits })
  let upper = Array::make(n, 0N)
  let y = self.samples.values
  let rows = penalty_product(y).map(fn(v) { ((v * q) << bits, 0) })
  let update = fn(i : Int32, j : Int32, factor : BigInt, pivot : BigInt) {
    let (v, shift) = rows[i]
    let term = band_quotient(v * factor, shift, pivot, guard_bits)
    rows[j] = band_subtract(rows[j], term, guard_bits)
  }
  for i in 0..<(n - 2) {
    diag[i] = diag[i] + q
    diag[i + 1] = diag[i + 1] + 4N * q
    diag[i + 2] = diag[i + 2] + q
    upper[i] = upper[i] - 2N * q
    upper[i + 1] = upper[i + 1] - 2N * q
  }
  for i in 0..<n {
    let pivot = diag[i]
    if pivot <= 0N {
      raise Numerical("nonpositive band pivot during residual refinement")
    }
    let u = upper[i]
    if i + 1 < n {
      diag[i + 1] = diag[i + 1] - u * u / pivot
      update(i, i + 1, u, pivot)
    }
    if i + 2 < n {
      diag[i + 2] = diag[i + 2] - q * q / pivot
      upper[i + 1] = upper[i + 1] - q * u / pivot
      update(i, i + 2, q, pivot)
    }
  }
  let mut peak = 0
  let rhs = Array::make(n, 0N)
  let signs = Array::make(n, 0)
  for j in 0..<n {
    let i = n - j - 1
    if i + 1 < n {
      update(i + 1, i, upper[i], 1N)
    }
    if i + 2 < n {
      update(i + 2, i, q, 1N)
    }
    let (v, shift) = rows[i]
    let (value, scale) = band_quotient(v, shift, diag[i], guard_bits)
    rows[i] = (value, scale)
    signs[i] = residual_sign(value)
    rhs[i] = if scale == 0 {
      value
    } else if scale >= value.abs().bit_length() {
      0N
    } else {
      value / (1N << scale)
    }
    let width = rhs[i].abs().bit_length()
    if width > peak {
      peak = width
    }
  }
  if center >= 0 {
    signs[center] = 0
    rhs[center] = 0N
  }
  // Try a dyadic grid first, then allow a shared odd denominator.
  // A failed certificate must not affect the general floating-point solve.
  let drop = peak - 104
  let exponent = self.samples.exponent - bits
  if drop > 0 &&
    drop <= bits &&
    self.certify_grid(rhs, w, penalty, bits, drop, 1N, baseline, residual) {
    return 0
  }
  let shift = if peak - 48 < bits { peak - 48 } else { bits }
  if shift > 42 &&
    rational_multiplier(rhs, shift) is Some(factor) &&
    self.certify_grid(rhs, w, penalty, bits, shift, factor, baseline, residual) {
    return 0
  }
  // A small but genuine tail changes both sign weights and the size of
  // the negative population. Refine *before* rounding instead of applying
  // a signal-relative zero cutoff. Budget 96 bits for conditioning and
  // accumulated roundoff; do not refine beyond binary64's half subnormal.
  let spare = 96
  let order = peak + exponent - self.samples.divisor.bit_length()
  // When all magnitudes risk underflow, refine in the same relative
  // units used for the statistical update, not in already lost units.
  let limit = (if order < -930 { 0 } else { order }) + 1077 + spare
  let mut retry = false
  for i in 0..<n {
    if i != center &&
      (
        rhs[i].is_zero() ||
        rhs[i].abs().bit_length() + guard_bits <= peak + spare
      ) {
      retry = true
      break
    }
  }
  if retry && guard_bits < limit {
    for i in 0..<n {
      let (v, scale) = rows[i]
      previous[i] = (signs[i], v.abs().bit_length() - scale - bits)
    }
    let doubled = 2 * guard_bits
    return if doubled < limit { doubled } else { limit }
  }
  self.signs = signs
  for i in 0..<n {
    residual[i] = grid_value(rhs[i], self.samples.divisor, exponent)
    // Underflow by itself proves neither a contact nor a tail. A real
    // unforced tail retains its sign and binary order across precisions;
    // cancellation noise retreats with each additional guard bit. Never
    // use this test to discard a representable residual or an exact sign.
    if residual[i] == 0.0 && signs[i] != 0 && guard_bits > 160 {
      let (old_sign, order) = previous[i]
      let (v, scale) = rows[i]
      let change = v.abs().bit_length() - scale - bits - order
      if signs[i] != old_sign || change < -1 || change > 1 {
        signs[i] = 0
      }
    }
    baseline[i] = grid_value(
      (y[i] << bits) - rhs[i],
      self.samples.divisor,
      exponent,
    )
  }
  self.keep_update_scale(rhs, self.samples.divisor, residual)
  0
}

///|
fn PenaltyData::result(
  self : PenaltyData,
  baseline : Array[Double],
  residual : Array[Double],
  weights : Array[Double],
  iterations : Int32,
  converged : Bool,
  relative_change : Double,
) -> (BaselineResult, SampleGrid?) raise SpectralError {
  if self.multiplier != 1.0 {
    for i in 0..<baseline.length() {
      baseline[i] = baseline[i] / self.multiplier
      residual[i] = residual[i] / self.multiplier
    }
  }
  let result = baseline_result(
    self.observed,
    baseline,
    weights,
    iterations,
    converged,
    relative_change,
    residual~,
  )
  (result, self.resolved)
}

///|
fn whittaker_cholesky(
  rhs : Array[Double],
  weights : Array[Double],
  lambda : Double,
  weighted~ : Bool = false,
) -> Array[Double] raise SpectralError {
  let n = rhs.length()
  let diagonal = Array::make(n, 0.0)
  let first = Array::make(n - 1, 0.0)
  let second = Array::make(n - 2, 0.0)
  for i in 0..<n {
    diagonal[i] = weights[i]
    if !weighted {
      rhs[i] = rhs[i] * weights[i]
    }
  }
  // Assemble each [1,-2,1] outer product, including short-array boundaries.
  for i in 0..<(n - 2) {
    diagonal[i] = diagonal[i] + lambda
    diagonal[i + 1] = diagonal[i + 1] + 4.0 * lambda
    diagonal[i + 2] = diagonal[i + 2] + lambda
    first[i] = first[i] - 2.0 * lambda
    first[i + 1] = first[i + 1] - 2.0 * lambda
    second[i] = second[i] + lambda
  }
  let pivot = Array::make(n, 0.0)
  let lower_one = Array::make(n, 0.0)
  let lower_two = Array::make(n, 0.0)
  for i in 0..<n {
    if i >= 2 {
      lower_two[i] = second[i - 2] / pivot[i - 2]
    }
    if i >= 1 {
      lower_one[i] = (first[i - 1] - lower_two[i] * lower_one[i - 1]) /
        pivot[i - 1]
    }
    let d = diagonal[i] -
      lower_one[i] * lower_one[i] -
      lower_two[i] * lower_two[i]
    if d <= 0.0 || d.is_nan() || d.is_inf() {
      raise Numerical(
        "Whittaker factorization lost positive definiteness; reduce lambda or weight contrast",
      )
    }
    pivot[i] = d.sqrt()
  }
  let forward = Array::make(n, 0.0)
  for i in 0..<n {
    let mut value = rhs[i]
    if i >= 1 {
      value = value - lower_one[i] * forward[i - 1]
    }
    if i >= 2 {
      value = value - lower_two[i] * forward[i - 2]
    }
    forward[i] = checked_result(value / pivot[i], "forward substitution")
  }
  let result = Array::make(n, 0.0)
  for k in 0..<n {
    let i = n - k - 1
    let mut value = forward[i]
    if i + 1 < n {
      value = value - lower_one[i + 1] * result[i + 1]
    }
    if i + 2 < n {
      value = value - lower_two[i + 2] * result[i + 2]
    }
    result[i] = checked_result(value / pivot[i], "back substitution")
  }
  result
}

///|
// Factor [sqrt(W); sqrt(lambda)*D2] using three Givens rotations per
// added row. Earlier rows end at i+1, so no fill occurs outside this band.
fn whittaker_qr(
  rhs : Array[Double],
  weights : Array[Double],
  lambda : Double,
) -> Array[Double] raise SpectralError {
  let n = rhs.length()
  let diagonal = weights.map(fn(w) { w.sqrt() })
  let first = Array::make(n - 1, 0.0)
  let second = Array::make(n - 2, 0.0)
  let penalty = lambda.sqrt()
  for i in 0..<n {
    rhs[i] = rhs[i] * diagonal[i]
  }
  let row = Array::make(3, 0.0)
  for i in 0..<(n - 2) {
    row[0] = penalty
    row[1] = -2.0 * penalty
    row[2] = penalty
    let mut target = 0.0
    for k in 0..<3 {
      let j = i + k
      let norm = (diagonal[j] * diagonal[j] + row[k] * row[k]).sqrt()
      let c = diagonal[j] / norm
      let s = row[k] / norm
      diagonal[j] = norm
      if k < 2 {
        let old = first[j]
        first[j] = c * old + s * row[k + 1]
        row[k + 1] = c * row[k + 1] - s * old
      }
      if k == 0 {
        second[j] = s * row[2]
        row[2] = c * row[2]
      }
      let old = rhs[j]
      rhs[j] = c * old + s * target
      target = c * target - s * old
    }
  }
  let result = Array::make(n, 0.0)
  for k in 0..<n {
    let i = n - 1 - k
    let mut value = rhs[i]
    if i + 1 < n {
      value = value - first[i] * result[i + 1]
    }
    if i + 2 < n {
      value = value - second[i] * result[i + 2]
    }
    result[i] = checked_result(value / diagonal[i], "Whittaker QR substitution")
  }
  result
}

///|
/// Evaluate the objective independently from the matrix factorization.
pub fn whittaker_objective(
  values : Array[Double],
  baseline : Array[Double],
  weights : Array[Double],
  lambda : Double,
) -> Double raise SpectralError {
  validate_values(values, 3)
  validate_values(baseline, 3)
  validate_iteration_options(iteration_options(lambda~))
  if baseline.length() != values.length() || weights.length() != values.length() {
    raise Invalid("objective lengths differ")
  }
  let mut objective = 0.0
  for i in 0..<values.length() {
    validate_weight(weights[i])
    let residual = values[i] - baseline[i]
    objective = objective + weights[i] * residual * residual
    if i >= 2 {
      let curvature = second_difference(
        baseline[i],
        baseline[i - 1],
        baseline[i - 2],
      )
      objective = objective + lambda * curvature * curvature
    }
  }
  checked_result(objective, "objective")
}
